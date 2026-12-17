"""Stop a commit or push that would publish case identifiers together with germline variants.

Controlled-access data (dbGaP phs000178) and every per-case table derived from it must stay on the approved machine.
This script reads the files that git tracks (or the staged index blobs with --staged, used by .githooks/pre-commit) and fails when it
finds

1. a TCGA barcode (patient, sample or aliquot level) that is not a documented synthetic test fixture, written with '-', '_' or '.'
   between its parts (or with white space, in upper case), after Unicode normalisation (NFKD, format characters and combining marks
   dropped, every dash mapped to '-', digits and the common Cyrillic and Greek look-alikes of Latin letters mapped to ASCII),
2. an exact match with any identifier of the cohort, when the cohort list is present on this machine (patient and sample identifiers in
   the short XX-XXXX form; '_' counts as a boundary, a plus sign does not, because HGVS intronic offsets such as c.0001+99_0001+105del
   hold strings of the same shape),
3. a table (.tsv, .csv, .txt, .tab, .psv, .dat, .maf, .xlsx, .parquet, gz or not) whose header has a per-case identifier column
   (BOM, comment and title lines before the header, tab, comma, semicolon and pipe delimiters, 'Patient ID' as well as patient_id),
4. a file or archive member NAME that holds one of the identifiers of (1) or (2).

Nothing is skipped by suffix.
Containers are recognised by their magic bytes, not their names: zip (and so .xlsx, .docx, .pptx, .odt, .jar), tar, gzip, bzip2 and
xz, nested in any order (a zip in a zip, a tar in a gzip) up to MAX_DEPTH levels.
Every member is scanned, with its own name.
Documents are read as text: tag-stripped XML, PDF text and metadata, parquet columns (categorical ones too) and the schema.
Everything else is scanned as bytes (UTF-8, UTF-16 and UTF-32 with a byte order mark, UTF-16 without one, single-byte encodings), so that
a file whose name or content type lies is still read.
Images are scanned as bytes for the long barcode form only (their pixels cannot be read), and their names like every other name.

The guard fails closed: whatever it cannot open or read (corrupt or encrypted containers, formats it does not support such as 7z and
zstd, nesting beyond MAX_DEPTH, more than MAX_MEMBERS files or MAX_UNPACKED_BYTES of data in one file, a PDF without pypdf installed)
is reported as a problem and makes the run fail.
It is a safeguard against accidents, not against someone who encodes an identifier on purpose.

It prints file names (with identifiers masked as [id]) and counts only, never an identifier.
The short-id layer (2) needs the cohort list, which is controlled-access and exists only on the approved machine.
When it is missing the run prints "short-id layer inactive" and goes on without it; pass --no-cohort-list to say that this is expected
(CI), and scripts/zenodo_release.py refuses to build, upload or publish a release without the layer unless it is told the same.

Run it from anywhere: `.venv/bin/python -I scripts/check_no_case_identifiers.py`.
`.githooks/pre-commit` passes `--staged` so staged index blobs are scanned even if the working tree differs.
"""
from __future__ import annotations

import argparse
import bz2
import codecs
import csv
import gzip
import html
import io
import lzma
import os
import re
import subprocess
import sys
import tarfile
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Sequence
from pathlib import Path
from typing import BinaryIO, NamedTuple

ROOT = Path(__file__).resolve().parent.parent
COHORT_LIST = ROOT / "data" / "controlled_derived" / "samples.txt"

CHUNK = 8 * 1024 * 1024  # bytes read at a time from a stream
HEAD = 4096  # bytes that decide what kind of file a stream is
HEADER_CHARS = 64 * 1024  # characters of a table that are searched for its header


class Limits(NamedTuple):
    """What one top-level file may expand to before the guard gives up (and refuses)."""

    depth: int = 6  # nested containers (a zip in a tar in a gzip is 3)
    members: int = 50_000  # files inside containers, at every level
    unpacked: int = 4 * 1024**3  # bytes read from the file and everything inside it
    memory: int = 256 * 1024**2  # largest piece that is opened in memory (nested zip, PDF, parquet, XML part)


DEFAULT_LIMITS = Limits()


def error_name(exc: BaseException) -> str:
    """The class of an error (never its message, which can hold a file name): zipfile.BadZipFile, zlib.error, OSError."""
    cls = type(exc)
    return cls.__name__ if cls.__module__ == "builtins" else f"{cls.__module__}.{cls.__name__}"


class Unscannable(Exception):
    """Something that the guard cannot read; the message is safe to print (it never holds file content)."""


class CohortListError(RuntimeError):
    """The cohort list is not usable; the message never holds an identifier."""


# ---------------------------------------------------------------------------------------------------------------------------------
# what counts as an identifier
# ---------------------------------------------------------------------------------------------------------------------------------
# Tight form: one '-', '_' or '.' between the parts, any case. Loose form: up to three separators or white space, upper case only, because
# prose such as "TCGA is also" has the same shape in lower case. The tight form comes first, so one barcode is counted once.
BARCODE = re.compile(
    r"(?i:TCGA[-_.][A-Z0-9]{2}[-_.][A-Z0-9]{4})"
    r"|TCGA[-_.\s]{1,3}[A-Z0-9]{2}[-_.\s]{1,3}[A-Z0-9]{4}(?![A-Za-z0-9])"
)
# A plus sign or a hyphen next to the token excludes it: HGVS intronic offsets such as c.0001+99_0001+105del or c.1234-12_1234-5del hold
# strings of the same shape as a numeric short identifier (99_0001, here with a participant number that does not exist), and an identifier
# is never written next to a plus sign. A '_' may touch it (ZZ-9999_01A, BRCA_ZZ-9999).
SHORT = re.compile(r"(?<![A-Za-z0-9\-+])([A-Z0-9]{2}[-_][A-Z0-9]{4})(?![A-Za-z0-9\-+])", re.IGNORECASE)
# Participant numbers 0000 to 0009 of tissue source AA do not exist in TCGA: the unit tests use them as fixtures.
# load_cohort() refuses a cohort list that holds such an identifier, because the exemption would hide it.
FIXTURE = re.compile(r"TCGA[-_]AA[-_]000[0-9]", re.IGNORECASE)  # matched with fullmatch

_ENTITY = r"(?:bcr_)?(?:patient|case|sample|aliquot|participant|donor|subject|individual)"
CASE_COLUMN = re.compile(
    rf"{_ENTITY}(?:_?(?:id|ids|barcode|uuid|submitter_id|name|identifier))?"
    r"|(?:portion|slide)_(?:id|barcode|uuid)"
    r"|(?:[a-z0-9]+_)*barcode"
    r"|(?:[a-z0-9]+_)*submitter_id"
    r"|(?:tumou?r|normal|matched_norm|matched_normal)_(?:sample|aliquot|portion)_(?:id|uuid)"
    r"|tcga_id"
)

TABLE_SUFFIXES = (".tsv", ".csv", ".txt", ".tab", ".psv", ".dat", ".maf")  # after compression suffixes are dropped
EXPLICIT_TABLE_SUFFIXES = (".tsv", ".csv", ".tab", ".psv")  # tables by name; .txt and .dat are tables only when they look like one
JSON_SUFFIXES = (".json", ".jsonl", ".ndjson")
_JSON_KEY = re.compile(r'"([^"\\\x00-\x1f]{1,128})"\s*:')
MARKUP_SUFFIXES = (".xml", ".rels", ".html", ".htm", ".xhtml", ".svg", ".xsl", ".xslt", ".rdf", ".fodt", ".fods")
DOCUMENT_SUFFIXES = (".xlsx", ".xlsm", ".xltx", ".xltm", ".docx", ".docm", ".dotx", ".pptx", ".ppsx", ".potx", ".odt", ".ods", ".odp")
SPREADSHEET_SUFFIXES = (".xlsx", ".xlsm", ".xltx", ".xltm")
XML_TAG = re.compile(r"<[^>]+>")


def _canon(token: str) -> str:
    """A barcode match written with any separators, in upper case with single hyphens between its parts."""
    return re.sub(r"[-_.\s]+", "-", token.upper())


def column_key(cell: object) -> str:
    """A header cell as a lower-case key: 'Patient ID', '"patient_id"' and 'patient.id' all become patient_id."""
    text = normalise(str(cell)).strip().strip("\"'").lstrip("#").strip()
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def is_case_column(cell: object) -> bool:
    return bool(CASE_COLUMN.fullmatch(column_key(cell)))


# ---------------------------------------------------------------------------------------------------------------------------------
# Unicode normalisation
# ---------------------------------------------------------------------------------------------------------------------------------
# Look-alikes of Latin capital and small letters that NFKD does not map: Cyrillic and Greek letters that read as the same glyph.
_HOMOGLYPHS = {
    **{ord(c): ch for c, ch in zip("\u0410\u0412\u0415\u041a\u041c\u041d\u041e\u0420\u0421\u0422\u0425\u0406\u0408\u0405", "ABEKMHOPCTXIJS")},
    **{ord(c): ch for c, ch in zip("\u0430\u0435\u043e\u0440\u0441\u0443\u0445\u0456\u0458\u0455\u0501\u051b\u051d\u04bb", "aeopcyxijsdqwh")},
    **{ord(c): ch for c, ch in zip("\u0391\u0392\u0395\u0396\u0397\u0399\u039a\u039c\u039d\u039f\u03a1\u03a4\u03a5\u03a7", "ABEZHIKMNOPTYX")},
    **{ord(c): ch for c, ch in zip("\u03bf\u03bd\u03b9\u03ba\u03c1\u03c5\u03c7", "ovikpux")},
}
_NONASCII = re.compile(r"[^\x00-\x7f]+")
_FOLD: dict[int, str | None] | None = None


def _fold_table() -> dict[int, str | None]:
    """Characters that are dropped (format characters, combining marks) or mapped (dashes, connectors, digits, look-alikes), built once."""
    global _FOLD
    if _FOLD is None:
        table: dict[int, str | None] = {}
        for cp in (*range(0x80, 0x40000), *range(0xE0000, 0xE1000)):
            ch = chr(cp)
            cat = unicodedata.category(ch)
            if cat in ("Cf", "Mn", "Me"):
                table[cp] = None  # zero-width space and joiners, soft hyphen, bidi marks, BOM, variation selectors, accents
            elif cat == "Pd" or cp == 0x2212:
                table[cp] = "-"  # every Unicode dash and the minus sign
            elif cat == "Pc":
                table[cp] = "_"
            elif cat == "Nd":
                table[cp] = str(unicodedata.digit(ch))  # Arabic-Indic, Devanagari and other decimal digits
        table.update(_HOMOGLYPHS)
        _FOLD = table
    return _FOLD


def normalise(text: str) -> str:
    """The text with Unicode disguises of ASCII identifiers undone; ASCII text is returned as it is."""
    if text.isascii():
        return text
    table = _fold_table()
    return _NONASCII.sub(lambda m: unicodedata.normalize("NFKD", m.group()).translate(table), text)


# ---------------------------------------------------------------------------------------------------------------------------------
# counting identifiers in text
# ---------------------------------------------------------------------------------------------------------------------------------
def count_identifiers(text: str, short: Iterable[str] | frozenset = frozenset(), start: int = 0) -> tuple[int, int]:
    """(barcodes, short identifiers of the cohort) in a normalised text; matches that end at or before `start` are not counted."""
    barcodes = 0
    if "tcga" in text.lower():
        for m in BARCODE.finditer(text):
            if m.end() > start and not FIXTURE.fullmatch(_canon(m.group())):
                barcodes += 1
    shorts = 0
    if short:
        for m in SHORT.finditer(text):
            if m.end() > start and m.group(1).upper().replace("_", "-") in short:
                shorts += 1
    return barcodes, shorts


class Window:
    """Counts identifiers in a text that arrives in pieces; the tail of one piece is carried over so that no match is cut in two."""

    TAIL = 64

    def __init__(self, short):
        self.short, self.tail, self.barcodes, self.shorts = short, "", 0, 0

    def feed(self, piece: str) -> None:
        text = self.tail + normalise(piece)
        b, k = count_identifiers(text, self.short, len(self.tail))
        self.barcodes += b
        self.shorts += k
        self.tail = text[-self.TAIL:]


def mask(shown: str, short) -> str:
    """The name with every identifier replaced by [id], so that a report never repeats one; names without an identifier are unchanged."""
    text, hits = normalise(shown), 0

    def barcode(m):
        nonlocal hits
        if FIXTURE.fullmatch(_canon(m.group())):
            return m.group()
        hits += 1
        return "[id]"

    def shortid(m):
        nonlocal hits
        if m.group(1).upper().replace("_", "-") in short:
            hits += 1
            return "[id]"
        return m.group()

    text = BARCODE.sub(barcode, text)
    if short:
        text = SHORT.sub(shortid, text)
    return text if hits else shown


# ---------------------------------------------------------------------------------------------------------------------------------
# decoding bytes as text
# ---------------------------------------------------------------------------------------------------------------------------------
_LEGACY = bytes.maketrans(b"\x96\x97\xa0", b"-- ")  # cp1252 en and em dash and the no-break space, the separators of old Windows files


def text_mode(head: bytes) -> str:
    """How the bytes of a file are decoded: with a byte order mark's codec, as UTF-8 when the head is valid UTF-8, else as 'legacy'.

    Legacy is a single-byte encoding or binary data: bytes above 127 are dropped, so that the ASCII text around them stays intact.
    """
    if head.startswith(codecs.BOM_UTF8):
        return "utf-8-sig"
    if head.startswith((codecs.BOM_UTF32_LE, codecs.BOM_UTF32_BE)):
        return "utf-32"
    if head.startswith((codecs.BOM_UTF16_LE, codecs.BOM_UTF16_BE)):
        return "utf-16"
    try:
        codecs.getincrementaldecoder("utf-8")().decode(head, final=False)
    except UnicodeDecodeError:
        return "legacy"
    return "utf-8"


class Decoder:
    def __init__(self, mode: str):
        self.mode = mode
        self.inc = None if mode == "legacy" else codecs.getincrementaldecoder(mode)(errors="replace")

    def decode(self, chunk: bytes, final: bool = False) -> str:
        if self.inc is None:
            return chunk.translate(_LEGACY, delete=b"\xad").decode("ascii", "ignore")
        return self.inc.decode(chunk, final)


def text_views(chunks: Iterable[bytes], mode: str, *, alt: bool = False) -> Iterator[tuple[str, str | None]]:
    """(text, nul-free text) of every chunk. The second view is only made for chunks that hold NUL bytes (UTF-16 or UTF-32 text without a
    byte order mark is ASCII with NULs between the letters): removing them restores the ASCII text."""
    main = Decoder(mode)
    other = Decoder("legacy" if mode == "legacy" else "utf-8")
    for chunk in chunks:
        yield main.decode(chunk), (other.decode(chunk.replace(b"\x00", b"")) if alt and mode in ("utf-8", "legacy") and b"\x00" in chunk else None)
    tail = main.decode(b"", True)
    if tail:
        yield tail, None


def type_name(name: str) -> str:
    """The lower-case name without compression suffixes: x.tsv.gz -> x.tsv."""
    low = name.lower()
    while low.endswith((".gz", ".bz2", ".xz")):
        low = low.rsplit(".", 1)[0]
    return low


# ---------------------------------------------------------------------------------------------------------------------------------
# table headers
# ---------------------------------------------------------------------------------------------------------------------------------
class Layout(NamedTuple):
    delimiter: str  # tab, comma, semicolon, pipe, "ws" (runs of white space) or "" (a single column)
    header_index: int  # noqa: V107 - index of the header among the lines given; scripts/zenodo_release.py skips that many lines when it reads the table
    header: list[str]
    lead: list[list[str]]  # the rows before the header: titles and comment lines
    width: int
    coverage: float  # share of the rows from the header on that have the width of the header
    rows: int  # number of rows from the header on, the header included


_DELIMITERS = ("\t", ",", ";", "|", "ws")
_LINE_END = re.compile(r"\r\n|\n|\r")


def split_lines(text: str) -> list[str]:
    return _LINE_END.split(text)


def _split(line: str, delimiter: str) -> list[str]:
    if delimiter == "ws":
        return line.split()
    if '"' in line:
        try:
            return next(csv.reader([line], delimiter=delimiter))
        except (csv.Error, StopIteration):
            pass
    return line.split(delimiter)


def table_layout(lines: Sequence[str]) -> Layout | None:
    """Delimiter and header of a delimited text table whose first lines may be comments or titles; None when the lines hold no text.

    The header is the first line with the most common number of fields (two or more); comment lines start with '#'. A text without a
    consistent delimiter is read as a single column.
    """
    lines = list(lines)
    if lines and lines[0].startswith("\ufeff"):
        lines[0] = lines[0][1:]
    body = [(i, ln) for i, ln in enumerate(lines) if ln.strip() and not ln.lstrip().startswith("#")]
    if not body:
        return None
    best = None
    for delimiter in _DELIMITERS:
        rows = [_split(ln, delimiter) for _, ln in body]
        counts = Counter(len(r) for r in rows if len(r) >= 2)
        if not counts:
            continue
        width, n = max(counts.items(), key=lambda kv: (kv[1], kv[0]))
        if delimiter == "ws" and (width < 3 or n < 3 or n < 0.9 * len(rows)):
            continue  # runs of white space make a table only when almost every line has the same number of words
        if best is None or n > best[1]:
            best = (delimiter, n, width, rows)
    if best is None:
        delimiter, width, rows, pos = "", 1, [[ln.strip()] for _, ln in body], 0
    else:
        delimiter, _, width, rows = best
        pos = next(k for k, r in enumerate(rows) if len(r) == width)
    index = body[pos][0]
    lead = []
    for ln in lines[:index]:
        text = ln.lstrip("# \t")
        if text.strip():
            lead.append(_split(text, delimiter) if delimiter else [text.strip()])
    tail = rows[pos:]
    coverage = sum(1 for r in tail if len(r) == width) / len(tail)
    return Layout(delimiter, index, [c.strip() for c in rows[pos]], lead, width, coverage, len(tail))


def header_row_index(rows: Sequence[Sequence[str]]) -> int | None:
    """Index, among `rows`, of the header of a sheet: the first row with the most common number (two or more) of non-empty cells; the first
    non-empty row when no row has two cells; None for an empty sheet."""
    cleaned = [[c for c in row if c] for row in rows]
    counts = Counter(len(r) for r in cleaned if len(r) >= 2)
    if not counts:
        return next((k for k, r in enumerate(cleaned) if r), None)
    width = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
    return next(k for k, r in enumerate(cleaned) if len(r) == width)


def header_rows(rows: Sequence[Sequence[str]]) -> list[list[str]]:
    """The non-empty rows of a sheet up to and including its header, without their empty cells."""
    index = header_row_index(rows)
    if index is None:
        return []
    return [r for r in ([c for c in row if c] for row in rows[: index + 1]) if r]


def case_columns_in(rows: Iterable[Iterable[str]]) -> int:
    return sum(1 for row in rows for cell in row if is_case_column(cell))


def text_header_rows(low_name: str, text: str, truncated: bool) -> list[list[str]]:
    """The rows of a text table that can hold its column names: its title and comment lines and its header."""
    lines = split_lines(text)
    if truncated and len(lines) > 1:
        lines = lines[:-1]  # the last line was cut off
    layout = table_layout(lines)
    if layout is None:
        return []
    if layout.delimiter and layout.coverage < 0.5 and not low_name.endswith(EXPLICIT_TABLE_SUFFIXES):
        # a .txt or .dat whose lines have no common structure is prose, not a table: its first line is all that can be a column name
        return [[layout.header[0] if layout.header else ""]]
    return [*layout.lead, layout.header]


# ---------------------------------------------------------------------------------------------------------------------------------
# containers
# ---------------------------------------------------------------------------------------------------------------------------------
_UNSUPPORTED = (
    (b"7z\xbc\xaf\x27\x1c", "7z"), (b"Rar!\x1a\x07", "rar"), (b"\x28\xb5\x2f\xfd", "zstd"), (b"\x04\x22\x4d\x18", "lz4"),
    (b"\x1f\x9d", "compress"), (b"MSCF\x00\x00\x00\x00", "cab"), (b"!<arch>\n", "ar"), (b"\x89HDF\r\n\x1a\n", "HDF5"),
    (b"Obj\x01", "Avro"), (b"ARROW1\x00\x00", "Arrow IPC"),
)
_COMPRESSORS: dict[str, Callable[[BinaryIO], BinaryIO]] = {
    "gzip": lambda f: gzip.GzipFile(fileobj=f, mode="rb"),
    "bzip2": lambda f: bz2.BZ2File(f, "rb"),
    "xz": lambda f: lzma.LZMAFile(f, "rb"),
}


def _tar_header(block: bytes) -> bool:
    """True when the 512 bytes are a tar header (ustar magic, or a header whose checksum is right: the old V7 format has no magic)."""
    if len(block) < 512:
        return False
    if block[257:262] == b"ustar":
        return True
    field = block[148:156].split(b"\0")[0].strip()
    if not field or any(c not in b"01234567" for c in field):
        return False
    return int(field, 8) == sum(block[:148]) + 8 * 32 + sum(block[156:512])


def sniff(head: bytes) -> str:
    """'gzip', 'bzip2', 'xz', 'zip', 'tar', 'unsupported:<format>' or 'file', from the first bytes."""
    if head[:2] == b"\x1f\x8b":
        return "gzip"
    if head[:3] == b"BZh" and head[3:4].isdigit() and head[4:10] in (b"\x31\x41\x59\x26\x53\x59", b"\x17\x72\x45\x38\x50\x90"):
        return "bzip2"
    if head[:6] == b"\xfd7zXZ\x00":
        return "xz"
    if head[:4] in (b"PK\x03\x04", b"PK\x05\x06", b"PK\x07\x08"):
        return "zip"
    if _tar_header(head[:512]):
        return "tar"
    for magic, label in _UNSUPPORTED:
        if head.startswith(magic):
            return f"unsupported:{label}"
    return "file"


def is_image(head: bytes) -> bool:
    return (head.startswith((b"\x89PNG\r\n\x1a\n", b"\xff\xd8\xff", b"GIF87a", b"GIF89a", b"\x00\x00\x01\x00", b"II*\x00", b"MM\x00*"))
            or (head[:2] == b"BM" and head[6:10] == b"\x00\x00\x00\x00") or (head[:4] == b"RIFF" and head[8:12] == b"WEBP"))


class Stream(io.RawIOBase):
    """The bytes already read from a file (`head`) followed by the rest of it, so that the whole file can be read again from its start."""

    def __init__(self, head: bytes, rest: BinaryIO):
        super().__init__()
        self._head = memoryview(head)
        self._rest = rest

    def readable(self) -> bool:  # noqa: V105 - called by io.BufferedReader
        return True

    def readinto(self, b) -> int:  # noqa: V105 - called by io.BufferedReader
        if len(self._head):
            n = min(len(b), len(self._head))
            b[:n] = self._head[:n]
            self._head = self._head[n:]
            return n
        data = self._rest.read(len(b))
        n = len(data)
        b[:n] = data
        return n


class Walker:
    """Walks a file and everything inside it and calls `leaf` for every file that is not a container.

    Containers are found by their magic bytes (see sniff()). Names of files and members are collected in `names` as (shown path, name),
    and whatever cannot be opened in `failures` as (shown path, reason); both are for the caller to report, so that nothing is skipped.
    The members of a document (.xlsx, .docx, ...) are shown under the path of the document.
    Subclasses override `leaf(shown, name, head, stream)`: `stream` starts at the first byte of the file, is read once, and must be read
    through self.chunks() or self.read_all() (or self.counted()) so that the limits apply.
    """

    def __init__(self, limits: Limits = DEFAULT_LIMITS):
        self.limits = limits
        self.members = 0
        self.unpacked = 0
        self.depth = 0
        self.names: list[tuple[str, str]] = []
        self.failures: list[tuple[str, str]] = []

    # --- hooks -----------------------------------------------------------------------------------------------------------------
    def leaf(self, shown: str, name: str, head: bytes, stream: BinaryIO) -> None:
        """Called for every file that is not a container."""

    def workbook(self, shown: str, zf: zipfile.ZipFile) -> None:
        """Called for every spreadsheet (.xlsx and its relatives) before its members are visited."""

    # --- reading, with the limits ---------------------------------------------------------------------------------------------
    def charge(self, n: int) -> None:
        self.unpacked += n
        if self.unpacked > self.limits.unpacked:
            raise Unscannable(f"unpacks to more than {self.limits.unpacked} bytes")

    def read(self, stream: BinaryIO, n: int) -> bytes:
        data = stream.read(n)
        self.charge(len(data))
        return data

    def chunks(self, stream: BinaryIO) -> Iterator[bytes]:
        while True:
            data = self.read(stream, CHUNK)
            if not data:
                return
            yield data

    def read_all(self, stream: BinaryIO, limit: int | None = None) -> bytes:
        limit = self.limits.memory if limit is None else limit
        parts, size = [], 0
        for data in self.chunks(stream):
            size += len(data)
            if size > limit:
                raise Unscannable(f"too large to open in memory (more than {limit} bytes)")
            parts.append(data)
        return b"".join(parts)

    # --- walking ---------------------------------------------------------------------------------------------------------------
    def run(self, name: str, source: bytes | BinaryIO, shown: str | None = None) -> Walker:
        """Walk `source` (bytes or a binary file object at its start) that is called `name`."""
        shown = name if shown is None else shown
        fobj = io.BytesIO(source) if isinstance(source, (bytes, bytearray, memoryview)) else source
        self.names.append((shown, name))
        self._enter(shown, name, fobj, 0)
        return self

    def descend(self, shown: str, name: str, source: bytes | BinaryIO) -> None:
        """Walk something found inside a file (a PDF attachment) as a member of it."""
        fobj = io.BytesIO(source) if isinstance(source, (bytes, bytearray, memoryview)) else source
        self.names.append((shown, name))
        self._enter(shown, name, fobj, self.depth + 1)

    def _enter(self, shown: str, name: str, fobj: BinaryIO, depth: int) -> None:
        try:
            self._descend(shown, name, fobj, depth)
        except Unscannable as exc:
            self.failures.append((shown, str(exc)))
        except Exception as exc:  # noqa: BLE001 - whatever cannot be read must make the guard refuse, never skip
            self.failures.append((shown, f"cannot be read ({error_name(exc)})"))

    def _count_members(self, n: int) -> None:
        self.members += n
        if self.members > self.limits.members:
            raise Unscannable(f"holds more than {self.limits.members} files")

    def _descend(self, shown: str, name: str, fobj: BinaryIO, depth: int) -> None:
        if depth > self.limits.depth:
            raise Unscannable(f"nested more than {self.limits.depth} levels deep")
        head = self.read(fobj, HEAD)
        kind = sniff(head)
        if kind in _COMPRESSORS:
            with _COMPRESSORS[kind](Stream(head, fobj)) as inner:
                self._descend(shown, name, inner, depth + 1)
        elif kind == "zip":
            with zipfile.ZipFile(self._seekable(head, fobj)) as zf:
                self._zip(shown, name, zf, depth)
        elif kind == "tar":
            with tarfile.open(fileobj=Stream(head, fobj), mode="r|") as tf:
                self._tar(shown, tf, depth)
        elif kind.startswith("unsupported:"):
            raise Unscannable(f"container format not supported by the guard ({kind.split(':', 1)[1]})")
        else:
            self.depth = depth
            self.leaf(shown, name, head, Stream(head, fobj))

    def _seekable(self, head: bytes, fobj: BinaryIO) -> BinaryIO:
        """The file itself when it is a plain seekable file, else its bytes in memory (zipfile needs to seek)."""
        if isinstance(fobj, (io.BytesIO, io.BufferedReader)) and fobj.seekable():
            fobj.seek(0)
            return fobj
        return io.BytesIO(head + self.read_all(fobj, self.limits.memory - len(head)))

    def _member(self, shown: str, name: str, open_member: Callable[[], BinaryIO | None], depth: int) -> None:
        try:
            with open_member() as member:
                self._descend(shown, name, member, depth + 1)
        except Unscannable as exc:
            self.failures.append((shown, str(exc)))
        except Exception as exc:  # noqa: BLE001
            self.failures.append((shown, f"cannot be read ({error_name(exc)})"))

    def _zip(self, shown: str, name: str, zf: zipfile.ZipFile, depth: int) -> None:
        infos = zf.infolist()
        self._count_members(len(infos))
        if sum(i.file_size for i in infos) > self.limits.unpacked:
            raise Unscannable(f"unpacks to more than {self.limits.unpacked} bytes")
        document = name.lower().endswith(DOCUMENT_SUFFIXES)
        if zf.comment:
            self.names.append((shown, zf.comment.decode("utf-8", "replace")))
        if name.lower().endswith(SPREADSHEET_SUFFIXES):
            try:
                self.workbook(shown, zf)
            except Unscannable as exc:
                self.failures.append((shown, str(exc)))
            except Exception as exc:  # noqa: BLE001
                self.failures.append((shown, f"cannot be read ({error_name(exc)})"))
        for info in infos:
            child = shown if document else f"{shown}:{info.filename}"
            self.names.append((child, info.filename))
            if info.comment:
                self.names.append((child, info.comment.decode("utf-8", "replace")))
            if info.is_dir():
                continue
            if info.flag_bits & 0x1:
                self.failures.append((child, "encrypted member"))
                continue
            self._member(child, info.filename, lambda info=info: zf.open(info), depth)

    def _tar(self, shown: str, tf: tarfile.TarFile, depth: int) -> None:
        for m in tf:
            self._count_members(1)
            child = f"{shown}:{m.name}"
            self.names.append((child, m.name))
            if m.linkname:
                self.names.append((child, m.linkname))
            self.names.extend((child, f"{k}={v}") for k, v in m.pax_headers.items())
            if m.isfile():
                self._member(child, m.name, lambda m=m: tf.extractfile(m), depth)


# ---------------------------------------------------------------------------------------------------------------------------------
# document readers
# ---------------------------------------------------------------------------------------------------------------------------------
_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def _column_index(ref: str) -> int:
    """Zero-based column of a cell reference such as 'AB12'."""
    n = 0
    for ch in ref:
        if not ch.isalpha():
            break
        n = n * 26 + (ord(ch.upper()) - 64)
    return max(n - 1, 0)


def sheet_rows(zf: zipfile.ZipFile, max_rows: int | None = 60) -> list[list[list[str]]]:
    """The first rows of every sheet of a workbook (all of them with max_rows=None) as lists of cell texts, empty cells included, so that
    cells stay in their columns (stdlib only: shared strings, inline strings and values)."""
    sheets, wanted = [], set()
    for part in sorted(n for n in zf.namelist() if re.fullmatch(r"xl/worksheets/[^/]+\.xml", n)):
        rows: list[list[tuple[int, str, object]]] = []
        with zf.open(part) as fh:
            for _, el in ET.iterparse(fh, events=("end",)):
                if el.tag != _NS + "row":
                    continue
                cells: list[tuple[int, str, object]] = []
                for k, c in enumerate(el.findall(_NS + "c")):
                    col = _column_index(c.get("r") or "") if c.get("r") else k
                    v = c.find(_NS + "v")
                    if c.get("t") == "inlineStr":
                        cells.append((col, "v", "".join(t.text or "" for t in c.iter(_NS + "t"))))
                    elif v is not None and v.text is not None:
                        if c.get("t") == "s":
                            wanted.add(int(v.text))
                            cells.append((col, "s", int(v.text)))
                        elif c.get("t") == "b":
                            cells.append((col, "v", "TRUE" if v.text.strip().lower() in ("1", "true") else "FALSE"))
                        else:
                            cells.append((col, "v", v.text))
                rows.append(cells)
                el.clear()
                if max_rows is not None and len(rows) >= max_rows:
                    break
        sheets.append(rows)
    strings: dict[int, str] = {}
    if wanted and "xl/sharedStrings.xml" in zf.namelist():
        with zf.open("xl/sharedStrings.xml") as fh:
            index = 0
            for _, el in ET.iterparse(fh, events=("end",)):
                if el.tag == _NS + "si":
                    if index in wanted:
                        strings[index] = "".join(t.text or "" for t in el.iter(_NS + "t"))
                    index += 1
                    el.clear()
                    if index > max(wanted):
                        break
    out = []
    for rows in sheets:
        table = []
        for cells in rows:
            width = max((col for col, _, _ in cells), default=-1) + 1
            row = [""] * width
            for col, kind, v in cells:
                row[col] = strings.get(v, "") if kind == "s" else str(v)
            table.append(row)
        out.append(table)
    return out


def parquet_content(data: bytes) -> tuple[list[str], Iterator[str]]:
    """(column names, texts) of a parquet file: every string-like column including categorical ones, nested values, the schema metadata."""
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError:
        raise Unscannable("pyarrow is required to scan parquet files") from None
    pf = pq.ParquetFile(io.BytesIO(data))
    schema = pf.schema_arrow
    texts = [v.decode("utf-8", "replace") for v in (schema.metadata or {}).values()]

    def column_text(col) -> str:
        t = col.type
        if pa.types.is_dictionary(t):
            col, t = col.dictionary_decode(), col.dictionary_decode().type
        if pa.types.is_string(t) or pa.types.is_large_string(t):
            return "\n".join(v for v in col.to_pylist() if v)
        if pa.types.is_binary(t) or pa.types.is_large_binary(t):
            return "\n".join(v.decode("utf-8", "replace") for v in col.to_pylist() if v)
        if pa.types.is_nested(t):
            return str(col.to_pylist())
        return ""  # numbers, booleans, dates: cannot hold a barcode

    def generate() -> Iterator[str]:
        yield from texts
        for batch in pf.iter_batches(batch_size=50_000):
            for col in batch.columns:
                yield column_text(col)

    return list(schema.names), generate()


# ---------------------------------------------------------------------------------------------------------------------------------
# the scanner
# ---------------------------------------------------------------------------------------------------------------------------------
class _Scanner(Walker):
    def __init__(self, short, limits: Limits = DEFAULT_LIMITS):
        super().__init__(limits)
        self.short = short
        self.hits: dict[tuple[str, str], int] = {}

    def add(self, shown: str, what: str, n: int = 1) -> None:
        if n:
            self.hits[(shown, what)] = self.hits.get((shown, what), 0) + n

    def _report(self, shown: str, *windows: Window) -> None:
        self.add(shown, "TCGA barcode", sum(w.barcodes for w in windows))
        self.add(shown, "cohort identifier (short form)", sum(w.shorts for w in windows))

    def _headers(self, shown: str, rows) -> None:
        n = case_columns_in(rows)
        if n:
            self.add(shown, f"per-case identifier column ({n})", n)

    # --- leaves ----------------------------------------------------------------------------------------------------------------
    def leaf(self, shown: str, name: str, head: bytes, stream: BinaryIO) -> None:
        low = type_name(name)
        if is_image(head):
            win = Window(frozenset())  # pixels cannot be read; text chunks, comments and metadata of the image can
            for chunk in self.chunks(stream):
                win.feed(chunk.decode("ascii", "ignore"))
            self._report(shown, win)
        elif head.startswith(b"%PDF-"):
            self._pdf(shown, stream)
        elif head.startswith(b"PAR1"):
            self._parquet(shown, low, stream)
        elif low.endswith(MARKUP_SUFFIXES):
            self._markup(shown, stream)
        else:
            self._text(shown, low, self.chunks(stream), head, table=low.endswith(TABLE_SUFFIXES))

    def _text(self, shown: str, low: str, chunks: Iterable[bytes], head: bytes, table: bool = False) -> None:
        main, alt, first = Window(self.short), Window(self.short), True
        is_json = low.endswith(JSON_SUFFIXES)
        json_case_keys: set[str] = set()
        for view, other in text_views(chunks, text_mode(head), alt=True):
            if first and table:
                self._headers(shown, text_header_rows(low, view[:HEADER_CHARS], truncated=len(view) > HEADER_CHARS))
            if is_json:
                for m in _JSON_KEY.finditer(view):
                    if is_case_column(m.group(1)):
                        json_case_keys.add(column_key(m.group(1)))
            first = False
            main.feed(view)
            if other is not None:
                alt.feed(other)
        if json_case_keys:
            self.add(shown, f"per-case identifier column ({len(json_case_keys)})", len(json_case_keys))
        self._report(shown, main, alt)

    def _text_of_bytes(self, shown: str, low: str, data: bytes) -> None:
        self._text(shown, low, [data[i:i + CHUNK] for i in range(0, len(data), CHUNK)] or [b""], data[:HEAD], table=low.endswith(TABLE_SUFFIXES))

    def _markup(self, shown: str, stream: BinaryIO) -> None:
        data = self.read_all(stream)
        text = "".join(t for t, _ in text_views([data], text_mode(data[:HEAD])))
        win = Window(self.short)
        # two views: the markup as it is, and the text without its tags (a barcode split across runs of a document is joined again)
        win.feed(text)
        stripped = Window(self.short)
        stripped.feed(html.unescape(XML_TAG.sub("", text)))
        self._report(shown, win, stripped)

    def _pdf(self, shown: str, stream: BinaryIO) -> None:
        data = self.read_all(stream)
        self._text_of_bytes(shown, "", data)  # metadata and uncompressed strings
        try:
            import pypdf
        except ImportError:
            raise Unscannable("pypdf is required to scan PDF files") from None
        reader = pypdf.PdfReader(io.BytesIO(data))
        if reader.is_encrypted and not reader.decrypt(""):
            raise Unscannable("encrypted PDF")
        parts = [(page.extract_text() or "") for page in reader.pages]
        parts += [str(v) for v in (reader.metadata or {}).values()]
        win = Window(self.short)
        win.feed("\n".join(parts))
        self._report(shown, win)
        for fname, blobs in (reader.attachments or {}).items():
            for blob in blobs:
                self.descend(f"{shown}:{fname}", fname, blob)

    def _parquet(self, shown: str, low: str, stream: BinaryIO) -> None:
        data = self.read_all(stream)
        if data[-4:] != b"PAR1":  # text that merely begins with PAR1
            self._text_of_bytes(shown, low, data)
            return
        self._text_of_bytes(shown, "", data)  # the footer holds the schema and the pandas metadata as plain text
        names, texts = parquet_content(data)
        self._headers(shown, [names])
        win = Window(self.short)
        for text in texts:
            win.feed(text + "\n")
        self._report(shown, win)

    def workbook(self, shown: str, zf: zipfile.ZipFile) -> None:
        self._headers(shown, [r for rows in sheet_rows(zf) for r in header_rows(rows)])

    # --- results ---------------------------------------------------------------------------------------------------------------
    def finish(self) -> list[tuple[str, str, int]]:
        out = [(mask(shown, self.short), what, n) for (shown, what), n in self.hits.items()]
        by_name: dict[tuple[str, str], int] = {}
        for shown, component in self.names:
            b, k = count_identifiers(normalise(component), self.short)
            for what, n in (("TCGA barcode in a file name", b), ("cohort identifier (short form) in a file name", k)):
                if n:
                    by_name[(shown, what)] = by_name.get((shown, what), 0) + n
        out += [(mask(shown, self.short), what, n) for (shown, what), n in by_name.items()]
        seen = set()
        for shown, reason in self.failures:
            if (shown, reason) not in seen:
                seen.add((shown, reason))
                out.append((mask(shown, self.short), f"cannot be scanned: {reason}", 1))
        return out


# ---------------------------------------------------------------------------------------------------------------------------------
# the cohort list
# ---------------------------------------------------------------------------------------------------------------------------------
def load_cohort(path) -> set[str]:
    """Short-form (XX-XXXX) patient identifiers of the cohort, or an empty set when the list is not on this machine.

    Raises CohortListError (without naming the identifier) when the list holds an identifier of the test-fixture pattern: the fixture
    exemption of this guard would let that participant through.
    """
    path = Path(path)
    if not path.is_file():
        return set()
    short: set[str] = set()
    for token in path.read_text(encoding="utf-8-sig", errors="replace").split():
        text = normalise(token)
        m = BARCODE.search(text)
        if m:
            canon = _canon(m.group())
            if FIXTURE.fullmatch(canon):
                raise CohortListError(f"{path.name} holds an identifier of the test-fixture pattern; the guard would exempt it, so it refuses the list")
            short.add(canon[5:12])
        elif re.fullmatch(r"[A-Za-z0-9]{2}[-_][A-Za-z0-9]{4}", text):
            short.add(text.upper().replace("_", "-"))
    return short


def layer_message(path, short: set[str] | frozenset, accepted: bool = False) -> str:
    """The line that says whether the short-id layer is active; the inactive form always contains 'short-id layer inactive'."""
    where = _display(path)
    if short:
        return f"short-id layer active: {len(short):,} cohort identifiers from {where}"
    reason = f"the cohort list {where} is not on this machine" if not Path(path).is_file() else f"the cohort list {where} holds no identifier"
    tail = "accepted with --no-cohort-list" if accepted else "pass --no-cohort-list to accept this"
    return (f"NOTICE: short-id layer inactive: {reason}, so short XX-XXXX identifiers of the cohort are not checked "
            f"(barcodes, per-case columns and file names still are); {tail}")


def _display(path) -> str:
    path = Path(path)
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


# ---------------------------------------------------------------------------------------------------------------------------------
# scanning files
# ---------------------------------------------------------------------------------------------------------------------------------
def tracked_files(root) -> list[str]:
    out = subprocess.run(["git", "-C", str(root), "ls-files", "-z"], capture_output=True, check=True).stdout
    return [f for f in out.decode().split("\0") if f]


def scan_blob(name: str, raw: bytes | BinaryIO, short=frozenset(), *, limits: Limits = DEFAULT_LIMITS) -> list[tuple[str, str, int]]:
    """Problems of one file as (shown path, what, count); `raw` is its bytes or a binary file object at its start."""
    return _Scanner(short, limits).run(name, raw).finish()


def scan(root, cohort_list=None, staged: bool = False, *, limits: Limits = DEFAULT_LIMITS) -> list[tuple[str, str, int]]:
    """Return a list of (file, problem, count) for the files that git tracks (or their staged blobs). Never returns the identifiers."""
    short = load_cohort(COHORT_LIST if cohort_list is None else cohort_list)
    problems: list[tuple[str, str, int]] = []
    for name in tracked_files(root):
        if staged:
            res = subprocess.run(["git", "-C", str(root), "show", f":{name}"], capture_output=True)
            if res.returncode != 0:
                problems.append((mask(name, short), "cannot be scanned: its staged content cannot be read", 1))
                continue
            problems += scan_blob(name, res.stdout, short, limits=limits)
        else:
            path = Path(root) / name
            if path.is_symlink():
                try:
                    problems += scan_blob(name, os.fsencode(os.readlink(path)), short, limits=limits)
                except OSError as exc:
                    problems.append((mask(name, short), f"cannot be scanned: cannot be read ({error_name(exc)})", 1))
                    continue
                if not path.is_file():
                    continue
            elif not path.is_file():
                continue  # deleted in the working tree, or a submodule: nothing of it would be published from here
            try:
                with open(path, "rb") as fh:
                    problems += scan_blob(name, fh, short, limits=limits)
            except OSError as exc:
                problems.append((mask(name, short), f"cannot be scanned: cannot be read ({error_name(exc)})", 1))
    return problems


def scan_paths(paths, cohort_list=None, *, limits: Limits = DEFAULT_LIMITS) -> list[tuple[str, str, int]]:
    """Like scan(), for files on disk that git does not track (a release directory); archives are opened and every member is scanned.

    Names are shown (and scanned) without their directories: a release is uploaded as a flat set of files.
    """
    short = load_cohort(COHORT_LIST if cohort_list is None else cohort_list)
    problems: list[tuple[str, str, int]] = []
    for p in map(Path, paths):
        try:
            with open(p, "rb") as fh:
                problems += scan_blob(p.name, fh, short, limits=limits)
        except OSError as exc:
            problems.append((mask(p.name, short), f"cannot be scanned: cannot be read ({error_name(exc)})", 1))
    return problems


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--staged", action="store_true", help="Scan blobs staged in the git index rather than the working tree")
    ap.add_argument("--files", nargs="+", type=Path, metavar="PATH",
                    help="Scan these files (archives are opened) instead of the files that git tracks, for example a release directory")
    ap.add_argument("--cohort-list", type=Path, default=None, help=f"File with the cohort barcodes (default {_display(COHORT_LIST)})")
    ap.add_argument("--no-cohort-list", action="store_true",
                    help="Say that the cohort list is not available on this machine (CI): the short-id layer stays inactive and the run states "
                         "it; a list that exists is still used")
    args = ap.parse_args(argv)
    cohort_path = COHORT_LIST if args.cohort_list is None else args.cohort_list
    try:
        short = load_cohort(cohort_path)
    except CohortListError as exc:
        print(f"Refusing: {exc}")
        return 2
    print(layer_message(cohort_path, short, accepted=args.no_cohort_list))
    if args.files:
        problems = scan_paths(args.files, cohort_list=cohort_path)
        if problems:
            print("Refusing: these files hold case identifiers or per-case columns, or cannot be scanned.")
            for name, what, n in problems:
                print(f"  {name}: {what} x{n}")
            return 1
        print(f"No case identifiers in {len(args.files)} file(s).")
        return 0
    problems = scan(args.root, cohort_list=cohort_path, staged=args.staged)
    if problems:
        print("Refusing: files that git tracks hold case identifiers or per-case columns, or cannot be scanned.")
        for name, what, n in problems:
            print(f"  {name}: {what} x{n}")
        print("Add them to .gitignore and run `git rm --cached <file>`; see results/README.md for the controlled-access tables.")
        return 1
    print("No case identifiers in tracked files.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
