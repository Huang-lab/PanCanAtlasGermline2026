#!/usr/bin/env python3
"""Download the open-access PanCanAtlas files from the GDC, in parallel byte ranges.

These files are open access: no token is sent.
The GDC /data endpoint caps each connection at roughly 0.25 MB/s, so every file is split into ranges
that are fetched concurrently and written at their final offset in a preallocated .part file.
The GDC publishes no MD5 for these files, so completeness is checked against the size the server reports,
and a SHA-256 of each finished file is written to SHA256SUMS for provenance.

The 29 files form two sets, each with its own directory and its own SHA256SUMS, because the pipeline reads them from two directories:
  main       9 files in data/public/pancanatlas             the tumor tables (MC3, ABSOLUTE, TCGA-CDR, RNA-seq, RPPA, SNP6 segments, clinical)
  ancillary  20 files in data/public/pancanatlas_ancillary  ancestry (CCG-AIM-2020), DNA damage repair, immune, aneuploidy, HRD and purity resources
04a_build_sample_table.py and tumor_sample.py (which 06_prepare_tumor_tables.py imports as well) read both directories.

Usage:
    python3 scripts/download_open_pancanatlas.py [SET_OR_NAME ...]

With no argument both sets are downloaded. A set name (main, ancillary) selects the whole set and a file name selects that one file,
which goes to the directory of its own set. Re-running skips finished files and resumes unfinished ones at chunk granularity.
"""
from __future__ import annotations

import hashlib
import os
import sys
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

API = "https://api.gdc.cancer.gov/data"
CHUNK = 16 * 1024 * 1024
WORKERS = int(os.environ.get("GDC_CONNECTIONS", "16"))
RETRIES = 8
ROOT = Path(__file__).resolve().parent.parent

# Names and IDs from https://gdc.cancer.gov/about-data/publications/pancanatlas (Supplemental Data).
MAIN_FILES = {
    "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv": "3586c0da-64d0-4b74-a449-5ff4d9136611",
    "TCGA-RPPA-pancan-clean.txt": "fcbb373e-28d4-4818-92f3-601ede3da5e1",
    "TCGA_mastercalls.abs_segtabs.fixed.txt": "0f4f5701-7b61-41ae-bda9-2805d1ca9781",
    "TCGA_mastercalls.abs_tables_JSedit.fixed.txt": "4f277128-f793-4354-a13d-30cc7fe9f6b5",
    "mc3.v0.2.8.PUBLIC.maf.gz": "1c8cfe5f-e52d-41ba-94da-f15ea1337efc",
    "TCGA-CDR-SupplementalTableS1.xlsx": "1b5f413e-a8d1-4d10-92eb-7c4ae739ed81",
    "clinical_PANCAN_patient_with_followup.tsv": "0fc78496-818b-4896-bd83-52db1f533c5c",
    "merged_sample_quality_annotations.tsv": "1a7d7be8-675d-4e60-a105-19d4121bdebf",
    "broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.seg": "00a32f7a-c85f-4f86-850d-be53973cbc4d",
}
ANCILLARY_FILES = {
    # Genetic ancestry, CCG-AIM-2020 (Carrot-Zhang et al., Cancer Cell 2020)
    "CCG-AIM-2020_READ_ME.txt": "1d88a3f4-f8b0-4b96-8325-9bbd7d196247",
    "Admixture_by_sample.txt": "1300fae0-278d-4c73-8218-c140eee4f7fc",
    "Broad_ancestry_PCA.txt": "1fee3458-14ee-4b4b-964c-a05164b68066",
    "WashU_PCA_ethnicity_assigned.tsv": "549b67ce-991d-4356-82fa-d09f9d9a23c8",
    "UCSF_Ancestry_Calls.csv": "fdfa536a-c3c8-405d-99d9-bc9375b5084c",
    "WES_ethnicity_calls_Trento_Cornell_20170526.txt": "a12addd7-b7f4-49df-b822-673e8a531a64",
    # DNA damage repair, PanCan-DDR-2018 (Knijnenburg et al., Cell Reports 2018)
    "TCGA_DDR_Data_Resources.xlsx": "5dd5a767-8f9f-4579-abee-b1306a4d0ad2",
    "TCGA_DDR_Data_Resources_README.pdf": "1350f59c-2b4c-4bde-b03b-7f81e6cdbd3c",
    # Immune landscape and genome instability, panimmune (Thorsson et al., Immunity 2018) and pancan-aneuploidy
    "TCGASubtype.20170308.tsv": "0f31b768-7f67-4fc4-abc3-06ac5bd90bf0",
    "mutation-load_updated.txt": "ff3f962c-3573-44ae-a8f4-e5ac0aea64b6",
    "TCGA.HRD_withSampleID.txt": "66dd07d7-6366-4774-83c3-5ad1e22b177e",
    "ABSOLUTE_scores.tsv": "0e8831f4-dd7e-4673-8624-b4519c2e0d65",
    "seg_based_scores.tsv": "cbfe6a9d-c3be-4982-86c7-c476dc17ca10",
    "Scores_160_Signatures.tsv.gz": "80a82092-161d-4615-9d96-e858f113618d",
    "TCGA_all_leuk_estimate.masked.20170107.tsv": "6f75c9d7-5134-4ed1-b8f3-72856c98a4e8",
    "PanCanAtlasTumors_color_coded_by_organ_system_20170302.tsv": "3e64fa16-137d-4704-9102-afcb1bf34011",
    "PANCAN_ArmCallsAndAneuploidyScore_092817.txt": "4c35f34f-b0f3-4891-8794-4840dd748aad",
    "ISAR_GISTIC.all_thresholded.by_genes.txt": "a9dae2ab-9462-4f9a-9730-5bad520ab2d7",
    "ISAR_GISTIC.all_data_by_genes.txt.gz": "ef1bc0fd-a48a-4551-8b9f-5042812df2e0",
    "Purity_Ploidy_All_Samples_9_28_16.tsv": "b0893e29-dfa8-4802-9108-fb0aa66f6126",
}
# set name -> (directory, {file name: GDC file ID})
SETS = {
    "main": (ROOT / "data/public/pancanatlas", MAIN_FILES),
    "ancillary": (ROOT / "data/public/pancanatlas_ancillary", ANCILLARY_FILES),
}

_lock = threading.Lock()


def remote_size(uuid: str) -> int:
    req = urllib.request.Request(f"{API}/{uuid}", headers={"Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        rng = r.headers.get("Content-Range", "")
        return int(rng.rsplit("/", 1)[1])


def fetch_range(uuid: str, start: int, end: int) -> bytes:
    last: Exception | None = None
    for attempt in range(1, RETRIES + 1):
        try:
            req = urllib.request.Request(f"{API}/{uuid}", headers={"Range": f"bytes={start}-{end}"})
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            if len(data) == end - start + 1:
                return data
            last = IOError(f"short read {len(data)} of {end - start + 1}")
        except Exception as exc:  # noqa: BLE001 - retry on any transport error
            last = exc
        time.sleep(attempt * 3)
    raise RuntimeError(f"range {start}-{end} of {uuid} failed: {last}")


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download(out_dir: Path, name: str, uuid: str) -> None:
    final = out_dir / name
    size = remote_size(uuid)
    if final.exists() and final.stat().st_size == size:
        print(f"OK, already complete: {name} ({size:,} bytes)", flush=True)
        return

    part = out_dir / f"{name}.part"
    marks = out_dir / f".{name}.chunks"
    marks.mkdir(exist_ok=True)
    if not part.exists() or part.stat().st_size != size:
        for m in marks.glob("done.*"):
            m.unlink()
        with part.open("wb") as fh:
            fh.truncate(size)

    n = (size + CHUNK - 1) // CHUNK
    todo = [i for i in range(n) if not (marks / f"done.{i}").exists()]
    print(f"Downloading {name}: {size:,} bytes, {n} chunks, {len(todo)} to fetch", flush=True)
    done = n - len(todo)
    t0 = time.time()

    def work(i: int) -> int:
        start = i * CHUNK
        end = min(start + CHUNK, size) - 1
        data = fetch_range(uuid, start, end)
        with _lock, part.open("r+b") as fh:
            fh.seek(start)
            fh.write(data)
        (marks / f"done.{i}").touch()
        return i

    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futures = [pool.submit(work, i) for i in todo]
        for k, fut in enumerate(as_completed(futures), 1):
            fut.result()
            if k % 10 == 0 or k == len(futures):
                rate = k * CHUNK / max(time.time() - t0, 1e-9) / 1e6
                print(f"  {name}: {done + k}/{n} chunks, {rate:.2f} MB/s", flush=True)

    if part.stat().st_size != size:
        raise RuntimeError(f"size mismatch for {name}")
    part.rename(final)
    for m in marks.glob("*"):
        m.unlink()
    marks.rmdir()
    print(f"OK: {name}", flush=True)


def select(args: list[str]) -> dict[str, list[str]]:
    """Map the command-line arguments to {set name: file names}: none selects both sets, a set name its files, a file name that file."""
    owner = {name: key for key, (_, files) in SETS.items() for name in files}
    unknown = [a for a in args if a not in SETS and a not in owner]
    if unknown:
        raise ValueError(f"unknown set or file name(s) {unknown}; the sets are {list(SETS)}")
    chosen: dict[str, list[str]] = {key: [] for key in SETS}
    for arg in args or list(SETS):
        if arg in SETS:
            chosen[arg] = list(SETS[arg][1])
        elif arg not in chosen[owner[arg]]:
            chosen[owner[arg]].append(arg)
    return {key: names for key, names in chosen.items() if names}


def write_sums(out_dir: Path, files: dict[str, str]) -> None:
    """SHA256SUMS of the files of one set that are present in its directory."""
    sums = out_dir / "SHA256SUMS"
    lines = [f"{sha256_of(out_dir / n)}  {n}" for n in sorted(files) if (out_dir / n).exists()]
    sums.write_text("\n".join(lines) + "\n")
    print(f"Wrote {sums}", flush=True)


def main() -> int:
    try:
        chosen = select(sys.argv[1:])
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 2
    for key, names in chosen.items():
        out_dir, files = SETS[key]
        out_dir.mkdir(parents=True, exist_ok=True)
        # Smallest first, so a broken connection shows up before the multi-GB files.
        for name in sorted(names, key=lambda n: remote_size(files[n])):
            download(out_dir, name, files[name])
        write_sums(out_dir, files)
    return 0


if __name__ == "__main__":
    sys.exit(main())
