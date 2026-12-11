"""The guard that keeps case identifiers out of the published repository."""
import bz2
import gzip
import io
import lzma
import re
import subprocess
import sys
import tarfile
import zipfile
import zlib

import check_no_case_identifiers as guard
import pytest

# Synthetic identifiers assembled at run time, so that this file itself never contains a barcode the guard would flag.
PARTS = ("TCGA", "ZZ", "9999")
PATIENT = "-".join(PARTS)
SHORT = "ZZ-9999"
OTHER_SHORT = "ZZ-9998"


def _repo(tmp_path, files):
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    for name, content in files.items():
        p = tmp_path / name
        p.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(content, bytes):
            p.write_bytes(content)
        else:
            p.write_text(content)
    subprocess.run(["git", "-C", str(tmp_path), "add", "-A"], check=True)
    return tmp_path


def test_clean_repo_passes(tmp_path):
    repo = _repo(tmp_path, {"a.tsv": "gene\tcarriers\nBRCA1\t14\n", "tests/t.py": 'x = "TCGA-AA-0001"\n'})
    assert guard.scan(repo, cohort_list=tmp_path / "none.txt") == []


def test_barcode_in_a_table_is_flagged(tmp_path):
    repo = _repo(tmp_path, {"r/b.tsv": "gene\tx\nBRCA1\t" + PATIENT + "-10A-01W-0000-00\n"})
    problems = guard.scan(repo, cohort_list=tmp_path / "none.txt")
    assert [(f, w) for f, w, _ in problems] == [("r/b.tsv", "TCGA barcode")]


def test_per_case_column_is_flagged(tmp_path):
    repo = _repo(tmp_path, {"r/c.tsv": "patient\tgene\nsomeone\tBRCA1\n", "r/d.csv": "case_id,gene\nx,BRCA1\n"})
    names = {f for f, _, _ in guard.scan(repo, cohort_list=tmp_path / "none.txt")}
    assert names == {"r/c.tsv", "r/d.csv"}


def test_aggregate_columns_are_not_flagged(tmp_path):
    repo = _repo(tmp_path, {"r/e.tsv": "gene\tn_cases\tbiallelic_cases\tcases\nBRCA1\t5\t0\t7\n"})
    assert guard.scan(repo, cohort_list=tmp_path / "none.txt") == []


def test_barcode_inside_xlsx_is_flagged(tmp_path):
    x = tmp_path / "build" / "t.xlsx"
    x.parent.mkdir()
    with zipfile.ZipFile(x, "w") as z:
        z.writestr("xl/sharedStrings.xml", "<si><t>" + PATIENT + "</t></si>")
    repo = _repo(tmp_path, {})
    assert [(f, w) for f, w, _ in guard.scan(repo, cohort_list=tmp_path / "none.txt")] == [("build/t.xlsx", "TCGA barcode")]


def test_short_form_of_a_cohort_member_is_flagged(tmp_path):
    cohort = tmp_path / "samples.txt"
    cohort.write_text(PATIENT + "-10A-01W-0000-00\n")
    repo = _repo(tmp_path / "r", {"n.txt": "case " + SHORT + " carries it\n" + OTHER_SHORT + " does not\n"})
    problems = guard.scan(repo, cohort_list=cohort)
    assert [(f, w, n) for f, w, n in problems] == [("n.txt", "cohort identifier (short form)", 1)]


def test_staged_mode_scans_index_blob_not_working_tree(tmp_path):
    repo = _repo(tmp_path, {"r/leak.tsv": "gene\tx\nBRCA1\t" + PATIENT + "\n"})
    # Clean the working tree without re-staging: --staged must STILL catch the staged leak
    (repo / "r/leak.tsv").write_text("gene\tx\nBRCA1\tclean\n")
    assert guard.scan(repo, cohort_list=tmp_path / "none.txt", staged=False) == []
    problems = guard.scan(repo, cohort_list=tmp_path / "none.txt", staged=True)
    assert [(f, w) for f, w, _ in problems] == [("r/leak.tsv", "TCGA barcode")]


def test_xlsx_per_case_column_and_gz_and_lowercase_and_split_xml_are_flagged(tmp_path):
    import gzip
    import pandas as pd

    # Real titled xlsx with per-case column header on row 3 (same layout as Supplemental_Tables_S1-S8.xlsx)
    x_cols = tmp_path / "build" / "cols.xlsx"
    x_cols.parent.mkdir()
    with pd.ExcelWriter(x_cols, engine="openpyxl") as xl:
        pd.DataFrame([["Table X. Title"]]).to_excel(xl, sheet_name="S1", index=False, header=False)
        pd.DataFrame({"patient": ["someone"], "gene": ["BRCA1"]}).to_excel(xl, sheet_name="S1", index=False, startrow=2)
    # Split XML runs hiding a barcode across adjacent <t> tags
    x_split = tmp_path / "build" / "split.xlsx"
    with zipfile.ZipFile(x_split, "w") as z:
        z.writestr("xl/sharedStrings.xml", "<sst><si><t>TCGA-</t><t>ZZ-9999</t></si></sst>")
    gz = tmp_path / "r" / "data.tsv.gz"
    gz.parent.mkdir()
    with gzip.open(gz, "wt") as fh:
        fh.write("gene\tval\nBRCA1\t" + PATIENT.lower() + "\n")
    repo = _repo(tmp_path, {})
    problems = guard.scan(repo, cohort_list=tmp_path / "none.txt")
    found = {(f, w) for f, w, _ in problems}
    assert ("build/split.xlsx", "TCGA barcode") in found
    assert any(f == "build/cols.xlsx" and "per-case identifier column" in w for f, w in found)
    assert ("r/data.tsv.gz", "TCGA barcode") in found


def test_scan_paths_opens_zip_and_tar_members_and_names_the_member(tmp_path):
    import io
    import tarfile

    z = tmp_path / "source.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("pkg/ok.tsv", "gene\tn\nBRCA1\t3\n")
        zf.writestr("pkg/results/leak.tsv", "gene\tx\nBRCA1\t" + PATIENT + "-10A-01W-0000-00\n")
    t = tmp_path / "bundle.tar.gz"
    with tarfile.open(t, "w:gz") as tf:
        data = b"patient\tgene\nsomeone\tBRCA1\n"
        info = tarfile.TarInfo("pkg/cases.tsv")
        info.size = len(data)
        tf.addfile(info, io.BytesIO(data))
    problems = guard.scan_paths([z, t], cohort_list=tmp_path / "none.txt")
    found = {(f, w.split(" (")[0]) for f, w, _ in problems}
    assert found == {("source.zip:pkg/results/leak.tsv", "TCGA barcode"), ("bundle.tar.gz:pkg/cases.tsv", "per-case identifier column")}


def test_scan_paths_passes_clean_files_and_checks_the_short_form(tmp_path):
    clean = tmp_path / "a.tsv"
    clean.write_text("gene\tcarriers_bin\nBRCA1\t5+\n")
    cohort = tmp_path / "samples.txt"
    cohort.write_text(PATIENT + "-10A-01W-0000-00\n")
    assert guard.scan_paths([clean], cohort_list=cohort) == []
    dirty = tmp_path / "n.txt"
    dirty.write_text("case " + SHORT + " carries it\n")
    assert [(f, w) for f, w, _ in guard.scan_paths([dirty], cohort_list=cohort)] == [("n.txt", "cohort identifier (short form)")]


def test_files_option_exit_codes(tmp_path):
    import sys

    script = guard.ROOT / "scripts" / "check_no_case_identifiers.py"
    ok = tmp_path / "ok.tsv"
    ok.write_text("gene\tn\nBRCA1\t3\n")
    bad = tmp_path / "bad.tsv"
    bad.write_text("gene\tx\nBRCA1\t" + PATIENT + "\n")
    run = lambda *p: subprocess.run([sys.executable, "-I", str(script), "--files", *map(str, p)], capture_output=True, text=True)  # noqa: E731
    assert run(ok).returncode == 0
    r = run(ok, bad)
    assert r.returncode == 1 and "bad.tsv: TCGA barcode" in r.stdout and PATIENT not in r.stdout  # names the file, never the identifier


def test_hgvs_intronic_offsets_are_not_mistaken_for_short_identifiers_but_delimited_ones_still_are(tmp_path):
    # numeric short identifiers exist (TSS code 02 and participant 1234 give 02-1234); an HGVS offset can have the same shape
    patient = "-".join(["TCGA", "99", "0001"])           # participant numbers below 0010 do not exist in TCGA
    cohort = tmp_path / "samples.txt"
    cohort.write_text(patient + "-10A-01W-0000-00\n")
    hgvs = tmp_path / "gnomad.tsv"
    hgvs.write_text("gene\thgvsc\nX\tENST00000369452.9:c.0001+99_0001+105del\nX\tENST00000369452.9:c.0001+99_0001+98insA\n")
    assert guard.scan_paths([hgvs], cohort_list=cohort) == []
    for text in ("case 99-0001 carries it", "case 99_0001, noted", '"99-0001"', "(99-0001)", "99-0001\tBRCA1"):
        f = tmp_path / "t.txt"
        f.write_text(text + "\n")
        assert [w for _, w, _ in guard.scan_paths([f], cohort_list=cohort)] == ["cohort identifier (short form)"], text


# ---------------------------------------------------------------------------------------------------------------------------------
# helpers for the synthetic files of the tests below
# ---------------------------------------------------------------------------------------------------------------------------------
NO_COHORT = frozenset()
LEAK = ("gene\tx\nBRCA1\t" + PATIENT + "-10A-01W-0000-00\n").encode()
PNG = b"\x89PNG\r\n\x1a\n" + b"\x00" * 32


def zip_bytes(members, encrypted=False):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for name, data in members.items():
            zf.writestr(name, data)
    data = buf.getvalue()
    if encrypted:  # set the encryption flag of the first member in the central directory
        i = data.index(b"PK\x01\x02")
        data = data[:i + 8] + bytes([data[i + 8] | 0x01]) + data[i + 9:]
    return data


def tar_bytes(members, links=None):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tf:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
        for name, target in (links or {}).items():
            info = tarfile.TarInfo(name)
            info.type, info.linkname = tarfile.SYMTYPE, target
            tf.addfile(info)
    return buf.getvalue()


def pdf_bytes(text, flate=False):
    content = f"BT /F1 12 Tf 72 720 Td ({text}) Tj ET".encode()
    filt = b""
    if flate:
        content, filt = zlib.compress(content), b" /Filter /FlateDecode"
    objs = [b"<< /Type /Catalog /Pages 2 0 R >>", b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
            b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Contents 4 0 R /Resources << /Font << /F1 5 0 R >> >> >>",
            b"<< /Length %d%s >>\nstream\n" % (len(content), filt) + content + b"\nendstream",
            b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>"]
    out, offsets = b"%PDF-1.4\n", []
    for i, o in enumerate(objs, 1):
        offsets.append(len(out))
        out += b"%d 0 obj\n" % i + o + b"\nendobj\n"
    xref = len(out)
    out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objs) + 1) + b"".join(b"%010d 00000 n \n" % o for o in offsets)
    return out + b"trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (len(objs) + 1, xref)


def found(name, data, short=NO_COHORT, **kw):
    """(shown name, problem) of a file given as bytes; the number of columns that a problem names is left out."""
    return [(shown, re.sub(r" \(\d+\)$", "", what)) for shown, what, _ in guard.scan_blob(name, data, short, **kw)]


NONE = "TCGA barcode"


# ---------------------------------------------------------------------------------------------------------------------------------
# containers are recognised by their content, and whatever cannot be opened is refused
# ---------------------------------------------------------------------------------------------------------------------------------
CONTAINERS = {
    "zip": ("a.zip", lambda: zip_bytes({"pkg/leak.tsv": LEAK}), "a.zip:pkg/leak.tsv"),
    "zip in zip": ("a.zip", lambda: zip_bytes({"inner.zip": zip_bytes({"leak.tsv": LEAK})}), "a.zip:inner.zip:leak.tsv"),
    "tar": ("a.tar", lambda: tar_bytes({"leak.tsv": LEAK}), "a.tar:leak.tsv"),
    "tar.gz": ("a.tgz", lambda: gzip.compress(tar_bytes({"leak.tsv": LEAK})), "a.tgz:leak.tsv"),
    "tar.bz2": ("a.tar.bz2", lambda: bz2.compress(tar_bytes({"leak.tsv": LEAK})), "a.tar.bz2:leak.tsv"),
    "tar.xz": ("a.tar.xz", lambda: lzma.compress(tar_bytes({"leak.tsv": LEAK})), "a.tar.xz:leak.tsv"),
    "tar in gz in zip": ("a.zip", lambda: zip_bytes({"b.tar.gz": gzip.compress(tar_bytes({"x/leak.tsv": LEAK}))}), "a.zip:b.tar.gz:x/leak.tsv"),
    "bz2 file": ("a.tsv.bz2", lambda: bz2.compress(LEAK), "a.tsv.bz2"),
    "xz file": ("a.tsv.xz", lambda: lzma.compress(LEAK), "a.tsv.xz"),
    "gzip twice": ("a.tsv.gz", lambda: gzip.compress(gzip.compress(LEAK)), "a.tsv.gz"),
    "text that is named gz": ("a.tsv.gz", lambda: LEAK, "a.tsv.gz"),
    "zip that is named png": ("plot.png", lambda: zip_bytes({"leak.tsv": LEAK}), "plot.png:leak.tsv"),
    "tar that is named txt": ("notes.txt", lambda: tar_bytes({"leak.tsv": LEAK}), "notes.txt:leak.tsv"),
}


@pytest.mark.parametrize("name,make,shown", CONTAINERS.values(), ids=CONTAINERS.keys())
def test_containers_are_opened_by_their_content_whatever_they_are_called(name, make, shown):
    assert found(name, make()) == [(shown, NONE)]


def test_staged_blobs_are_opened_like_working_tree_files(tmp_path):
    repo = _repo(tmp_path, {"b.tar.bz2": bz2.compress(tar_bytes({"leak.tsv": LEAK})), "c.zip": zip_bytes({"d/leak.tsv": LEAK})})
    for staged in (False, True):
        problems = guard.scan(repo, cohort_list=tmp_path / "none.txt", staged=staged)
        assert {(f, w) for f, w, _ in problems} == {("b.tar.bz2:leak.tsv", NONE), ("c.zip:d/leak.tsv", NONE)}


def test_what_cannot_be_opened_is_refused_not_skipped():
    cases = {
        "corrupt gzip": ("a.gz", b"\x1f\x8b\x08\x00" + b"junk" * 10),
        "truncated zip": ("a.zip", zip_bytes({"a.tsv": LEAK})[:40]),
        "7z": ("a.7z", b"7z\xbc\xaf\x27\x1c" + b"\x00" * 64),
        "zstd": ("a.zst", b"\x28\xb5\x2f\xfd" + b"\x00" * 64),
        "encrypted member": ("a.zip", zip_bytes({"a.tsv": b"x"}, encrypted=True)),
        "corrupt pdf": ("a.pdf", b"%PDF-1.4\n garbage"),
    }
    for label, (name, data) in cases.items():
        problems = guard.scan_blob(name, data, NO_COHORT)
        assert len(problems) == 1 and problems[0][1].startswith("cannot be scanned"), label


def test_an_unreadable_file_is_a_problem_and_the_message_holds_no_file_content(tmp_path):
    missing = tmp_path / "nothing.tsv"
    problems = guard.scan_paths([missing], cohort_list=tmp_path / "none.txt")
    assert [(n, w.split(":")[0]) for n, w, _ in problems] == [("nothing.tsv", "cannot be scanned")]
    messy = tmp_path / "messy.gz"
    messy.write_bytes(b"\x1f\x8b\x08\x00" + (PATIENT + "x").encode() * 8)
    assert PATIENT not in "".join(w for _, w, _ in guard.scan_paths([messy], cohort_list=tmp_path / "none.txt"))


def test_depth_member_and_size_limits_end_in_a_refusal():
    deep = LEAK
    for level in range(4):
        deep = zip_bytes({f"level{level}.zip": deep})
    assert found("a.zip", deep) == [("a.zip:level3.zip:level2.zip:level1.zip:level0.zip", NONE)]
    over = guard.scan_blob("a.zip", deep, NO_COHORT, limits=guard.Limits(depth=2))
    assert over and all(w.startswith("cannot be scanned: nested more than 2 levels") for _, w, _ in over)
    many = zip_bytes({f"f{i}.txt": b"x" for i in range(6)})
    assert [w for _, w, _ in guard.scan_blob("a.zip", many, NO_COHORT, limits=guard.Limits(members=3))] == ["cannot be scanned: holds more than 3 files"]
    bomb = gzip.compress(b"A" * 100_000)
    assert [w for _, w, _ in guard.scan_blob("a.txt.gz", bomb, NO_COHORT, limits=guard.Limits(unpacked=10_000))] == ["cannot be scanned: unpacks to more than 10000 bytes"]
    big = zip_bytes({"a.txt": b"A" * 100_000})
    assert [w for _, w, _ in guard.scan_blob("a.zip", big, NO_COHORT, limits=guard.Limits(unpacked=10_000))] == ["cannot be scanned: unpacks to more than 10000 bytes"]


# ---------------------------------------------------------------------------------------------------------------------------------
# the many ways to write an identifier
# ---------------------------------------------------------------------------------------------------------------------------------
SEPARATORS = {"dot": ".", "underscore": "_", "space": " ", "two spaces": "  ", "dot and dash": ".-", "unicode hyphen": "\u2011", "en dash": "\u2013",
              "minus sign": "\u2212", "em dash": "\u2014", "figure dash": "\u2012", "tab": "\t"}


@pytest.mark.parametrize("sep", SEPARATORS.values(), ids=SEPARATORS.keys())
def test_identifiers_written_with_other_separators_are_flagged(sep):
    assert found("a.txt", f"seen in {sep.join(PARTS)} here\n".encode()) == [("a.txt", NONE)]


DISGUISES = {
    "lower case": PATIENT.lower(),
    "cyrillic A": PATIENT.replace("A", "\u0410"),
    "greek tau": PATIENT.replace("T", "\u03a4"),
    "fullwidth": "".join(chr(ord(c) + 0xFEE0) if c.isalnum() else c for c in PATIENT),
    "zero width space": "\u200b".join(PATIENT),
    "zero width joiner and word joiner": PATIENT[:3] + "\u200d" + PATIENT[3:6] + "\u2060" + PATIENT[6:],
    "soft hyphen": PATIENT[:5] + "\u00ad" + PATIENT[5:],
    "arabic-indic digits": PATIENT.replace("9", "\u0669"),
    "combining accent": "T\u0301" + PATIENT[1:],
    "byte order mark inside": PATIENT[:4] + "\ufeff" + PATIENT[4:],
    "bidi mark": "\u202e" + PATIENT,
}


@pytest.mark.parametrize("text", DISGUISES.values(), ids=DISGUISES.keys())
def test_disguised_identifiers_are_flagged(text):
    assert found("a.txt", f"x {text} y\n".encode("utf-8")) == [("a.txt", NONE)]


def test_prose_that_mentions_the_consortium_is_not_flagged():
    for text in ("TCGA is also a consortium", "TCGA of 5000 cases", "the tcga is also open", "TCGA-based analyses", "TCGA 2018 and 2026"):
        assert found("a.txt", (text + "\n").encode()) == [], text
    assert found("a.txt", b"TCGA-AA-0001 and TCGA.AA.0002 and TCGA_AA_0003\n") == []  # the documented fixtures


@pytest.mark.parametrize("encoding", ["utf-16", "utf-16-le", "utf-16-be", "utf-32", "utf-32-le", "utf-8-sig", "latin-1"])
def test_identifiers_are_found_in_any_text_encoding(encoding):
    assert found("a.txt", ("note \u00e9 " + PATIENT + " end\n").encode(encoding)) == [("a.txt", NONE)]


def test_identifiers_are_found_in_binary_data_and_after_windows_dashes():
    assert found("a.bin", b"\x00\xff\xfe" * 50 + PATIENT.encode() + b"\x00\x01" * 50) == [("a.bin", NONE)]
    assert found("a.txt", ("TCGA\x96ZZ\x969999\n").encode("latin-1")) == [("a.txt", NONE)]  # cp1252 en dash


def test_an_identifier_cut_by_the_end_of_a_read_is_still_found(monkeypatch):
    monkeypatch.setattr(guard, "CHUNK", 16)
    assert found("a.txt", ("x" * 11 + PATIENT + " y\n").encode()) == [("a.txt", NONE)]
    assert found("a.txt", ("y" * 5 + PATIENT).encode("utf-16")) == [("a.txt", NONE)]   # a read that ends inside a two-byte unit
    assert found("a.txt", ("z" * 7 + "\u00e9" + PATIENT).encode("utf-8")) == [("a.txt", NONE)]


def test_identifiers_split_over_the_runs_of_a_document_are_found():
    docx = zip_bytes({"word/document.xml": "<w:p><w:r><w:t>TCGA-</w:t></w:r><w:r><w:t>ZZ-9999</w:t></w:r></w:p>"})
    assert found("report.docx", docx) == [("report.docx", NONE)]
    assert found("report.docx", zip_bytes({"word/document.xml": "<w:p><w:r><w:t>nothing here</w:t></w:r></w:p>"})) == []


# ---------------------------------------------------------------------------------------------------------------------------------
# names, images and the short form
# ---------------------------------------------------------------------------------------------------------------------------------
def test_file_and_member_names_are_scanned_and_shown_without_the_identifier():
    cohort = frozenset({SHORT})
    # the suffix of an image must not exempt its name
    assert found(PATIENT + "_plot.png", PNG) == [("[id]_plot.png", "TCGA barcode in a file name")]
    assert found("a.zip", zip_bytes({PATIENT + ".dat": b"ok"})) == [("a.zip:[id].dat", "TCGA barcode in a file name")]
    assert found("a.tar", tar_bytes({"x/" + PATIENT.replace("-", "_") + ".dat": b"ok"})) == [("a.tar:x/[id].dat", "TCGA barcode in a file name")]
    assert found("a.tar", tar_bytes({"ok.txt": b"ok"}, links={"link": PATIENT + ".dat"})) == [("a.tar:link", "TCGA barcode in a file name")]
    assert found(SHORT + "_report.txt", b"fine\n", cohort) == [("[id]_report.txt", "cohort identifier (short form) in a file name")]
    assert found("report.txt", b"fine\n", cohort) == []
    for shown, what, _ in guard.scan_blob(PATIENT + "_plot.png", PNG, NO_COHORT):
        assert PATIENT not in shown + what


def test_images_are_read_for_identifiers_in_their_text_and_by_content_not_suffix():
    assert found("plot.png", PNG + b"tEXt" + PATIENT.encode() + b"\x00") == [("plot.png", NONE)]
    assert found("plot.png", LEAK) == [("plot.png", NONE)]               # text that only claims to be an image
    assert found("plot.png", PNG + b"\x00pixels\xff\xfe" * 100) == []


def test_underscore_neighbours_count_as_boundaries_of_a_short_identifier_but_a_plus_sign_does_not():
    cohort = frozenset({SHORT})
    for text in (SHORT + "_01A", "BRCA_" + SHORT, "id_" + SHORT + "_x", SHORT.replace("-", "_"), "(" + SHORT + ")", SHORT + ","):
        assert found("a.txt", (text + "\n").encode(), cohort) == [("a.txt", "cohort identifier (short form)")], text
    for text in ("c.1+" + SHORT, SHORT + "+5del", "1234-" + SHORT, SHORT + "x", "x" + SHORT):
        assert found("a.txt", (text + "\n").encode(), cohort) == [], text


def test_the_short_id_layer_says_when_it_is_inactive(tmp_path, capsys):
    none = tmp_path / "samples.txt"
    assert "short-id layer inactive" in guard.layer_message(none, set())
    assert "pass --no-cohort-list" in guard.layer_message(none, set()) and "accepted with --no-cohort-list" in guard.layer_message(none, set(), accepted=True)
    assert guard.layer_message(none, {SHORT}).startswith("short-id layer active: 1 ")
    script = guard.ROOT / "scripts" / "check_no_case_identifiers.py"
    ok = tmp_path / "ok.tsv"
    ok.write_text("gene\tn\nBRCA1\t3\n")
    run = lambda *a: subprocess.run([sys.executable, "-I", str(script), "--cohort-list", str(none), "--files", str(ok), *a], capture_output=True, text=True)  # noqa: E731
    r = run()
    assert r.returncode == 0 and "short-id layer inactive" in r.stdout and "pass --no-cohort-list" in r.stdout
    r = run("--no-cohort-list")
    assert r.returncode == 0 and "short-id layer inactive" in r.stdout and "accepted with --no-cohort-list" in r.stdout
    none.write_text(PATIENT + "-10A-01W-0000-00\n")
    assert "short-id layer active" in run().stdout


def test_a_cohort_list_with_a_fixture_identifier_is_refused_without_naming_it(tmp_path):
    fixture = "-".join(["TCGA", "AA", "0001"])
    cohort = tmp_path / "samples.txt"
    cohort.write_text(PATIENT + "-10A-01W-0000-00\n" + fixture + "-10A-01W-0000-00\n")
    with pytest.raises(guard.CohortListError) as exc:
        guard.load_cohort(cohort)
    assert fixture not in str(exc.value) and "AA-0001" not in str(exc.value)
    script = guard.ROOT / "scripts" / "check_no_case_identifiers.py"
    r = subprocess.run([sys.executable, "-I", str(script), "--cohort-list", str(cohort), "--files", str(cohort)], capture_output=True, text=True)
    assert r.returncode == 2 and "Refusing" in r.stdout and "AA-0001" not in r.stdout and fixture not in r.stdout
    cohort.write_text(PATIENT + "-10A-01W-0000-00\n" + PATIENT.replace("9999", "9998") + "\n")
    assert guard.load_cohort(cohort) == {SHORT, OTHER_SHORT}


# ---------------------------------------------------------------------------------------------------------------------------------
# per-case columns, in every shape that a table can have
# ---------------------------------------------------------------------------------------------------------------------------------
HEADERS = {
    "byte order mark": "\ufeffpatient\tgene\nA\tB\n",
    "semicolon": "case_id;gene\nx;y\n",
    "comment line first": "# made by a script\npatient_id\tgene\nA\tB\n",
    "title line first": "Table S1. A title\npatient\tgene\nA\tB\n",
    "title and blank line": "Table S1. A title\n\npatient\tgene\nA\tB\n",
    "tumor sample barcode": "Hugo_Symbol\tTumor_Sample_Barcode\nA\tB\n",
    "case submitter id": "case_submitter_id,gene\nA,B\n",
    "participant id": "participant_id\tgene\nA\tB\n",
    "patient id with a space": "Patient ID,gene\nA,B\n",
    "bcr patient barcode": "bcr_patient_barcode\tgene\nA\tB\n",
    "quoted": '"patient_id","gene"\n"A","B"\n',
    "pipe": "patient|gene\nA|B\n",
    "dotted": "patient.id\tgene\nA\tB\n",
    "aliquot": "gene\taliquot_barcode\nA\tB\n",
}


@pytest.mark.parametrize("suffix", [".tsv", ".csv", ".txt", ".tab", ".psv", ".dat"])
@pytest.mark.parametrize("text", HEADERS.values(), ids=HEADERS.keys())
def test_per_case_columns_are_flagged_in_every_table_shape(text, suffix):
    problems = guard.scan_blob("t" + suffix, text.encode("utf-8"), NO_COHORT)
    assert [w.split(" (")[0] for _, w, _ in problems] == ["per-case identifier column"]


@pytest.mark.parametrize("compress", [gzip.compress, bz2.compress, lzma.compress], ids=["gz", "bz2", "xz"])
def test_per_case_columns_are_flagged_in_compressed_tables_too(compress):
    for text in ("\ufeffpatient\tgene\nA\tB\n", "# c\ncase_id\tx\nA\tB\n"):
        assert [w.split(" (")[0] for _, w, _ in guard.scan_blob("t.tsv.gz", compress(text.encode("utf-8")), NO_COHORT)] == ["per-case identifier column"]


def test_the_layout_of_a_table_counts_its_rows():
    assert guard.table_layout(["id\tgene", "1\tBRCA1", "2\tBRCA2"]).rows == 3
    assert guard.table_layout(["# a comment", "Table 1", "id\tgene", "1\tBRCA1"]).rows == 2
    assert guard.table_layout(['{"a":1,"b":2,"c":3}']).rows == 1                    # one line of JSON: a header and nothing below it


def test_aggregate_tables_and_prose_have_no_per_case_columns():
    for name, text in (("a.tsv", "gene\tn_cases\tbiallelic_cases\tcases\tcarriers_bin\nBRCA1\t5\t0\t7\t5+\n"), ("a.csv", "gene,patients_n,samples_n\nBRCA1,3,4\n"),
                       ("a.txt", "This note says that the patient selection followed the 2018 paper.\nThe cases are not listed here.\n"),
                       ("a.tsv", "# the sample sheet is not part of this file\ngene\tcancer\nBRCA1\tBRCA\n")):
        assert guard.scan_blob(name, text.encode(), NO_COHORT) == [], (name, text)


def test_columns_of_spreadsheets_and_parquet_files_are_read_wherever_they_are(tmp_path):
    pd = pytest.importorskip("pandas")
    pytest.importorskip("openpyxl")
    pytest.importorskip("pyarrow")
    for header_row, column in ((0, "patient"), (6, "Patient ID"), (12, "case_submitter_id")):
        x = tmp_path / f"s{header_row}.xlsx"
        with pd.ExcelWriter(x, engine="openpyxl") as xl:
            pd.DataFrame([[f"Title line {i}"] for i in range(header_row)] or [[""]]).to_excel(xl, sheet_name="S", index=False, header=False)
            pd.DataFrame({column: ["x"], "gene": ["BRCA1"]}).to_excel(xl, sheet_name="S", index=False, startrow=header_row)
        assert [w.split(" (")[0] for _, w, _ in guard.scan_blob("s.xlsx", x.read_bytes(), NO_COHORT)] == ["per-case identifier column"], (header_row, column)
    clean = tmp_path / "clean.xlsx"
    pd.DataFrame({"gene": ["BRCA1"], "n": [3]}).to_excel(clean, index=False)
    assert guard.scan_blob("clean.xlsx", clean.read_bytes(), NO_COHORT) == []

    def parquet(frame):
        buf = io.BytesIO()
        frame.to_parquet(buf)
        return buf.getvalue()

    assert found("a.parquet", parquet(pd.DataFrame({"gene": ["A"], "who": pd.Categorical([PATIENT])}))) == [("a.parquet", NONE)]
    assert [w.split(" (")[0] for _, w, _ in guard.scan_blob("a.parquet", parquet(pd.DataFrame({"gene": ["A"], "Patient ID": ["x"]})), NO_COHORT)] == ["per-case identifier column"]
    index_named = pd.DataFrame({"gene": ["A"]}, index=pd.Index(["x"], name="patient"))
    assert "per-case identifier column" in found("a.parquet", parquet(index_named))[0][1]
    assert guard.scan_blob("a.parquet", parquet(pd.DataFrame({"gene": ["A"], "n": [3]})), NO_COHORT) == []
    assert guard.scan_blob("a.parquet", b"PAR1 only text that claims to be a table\n", NO_COHORT) == []


def test_pdfs_are_read_as_text_and_a_pdf_that_cannot_be_read_is_refused():
    pytest.importorskip("pypdf")
    assert found("r.pdf", pdf_bytes("note " + PATIENT)) == [("r.pdf", NONE)]
    assert found("r.pdf", pdf_bytes("note " + PATIENT, flate=True)) == [("r.pdf", NONE)]            # compressed text streams
    assert found("r.pdf", pdf_bytes("nothing here", flate=True)) == []
    assert [w.split(" (")[0] for _, w, _ in guard.scan_blob("r.pdf", pdf_bytes("x")[:60], NO_COHORT)] == ["cannot be scanned: cannot be read"]


def test_the_fixture_exemption_covers_the_whole_identifier_and_nothing_longer():
    fixture = "-".join(["TCGA", "AA", "0001"])
    assert guard.FIXTURE.fullmatch(fixture) and guard.FIXTURE.fullmatch(fixture.lower().replace("-", "_"))
    for other in (fixture + "\n", fixture + "0", fixture[:-1] + "a", "x" + fixture, "-".join(["TCGA", "AB", "0001"])):
        assert not guard.FIXTURE.fullmatch(other), other


def test_the_guard_passes_on_the_files_of_the_release_tooling_themselves(tmp_path):
    # the tests assemble every flagged form at run time, so none of these files may hold one
    names = ["scripts/check_no_case_identifiers.py", "scripts/zenodo_release.py", "analysis/A22_export_comprehensive_reclassification.py",
             "tests/test_case_identifier_guard.py", "tests/test_zenodo_release.py", "tests/test_public_release.py", "tests/test_release_hooks.py", ".zenodo.json",
             ".githooks/pre-commit", ".githooks/install.sh", ".github/workflows/privacy-guard.yml"]
    paths = [guard.ROOT / n for n in names if (guard.ROOT / n).is_file()]
    assert len(paths) >= 6
    assert guard.scan_paths(paths, cohort_list=tmp_path / "none.txt") == []
