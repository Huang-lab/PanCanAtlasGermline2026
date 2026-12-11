import importlib.util
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location("lift", Path(__file__).resolve().parent.parent / "scripts/02_liftover_sites.py")
lift = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lift)

CHAIN = """chain 1000 1 1000 + 0 1000 1 2000 + 100 1100 1
500 100 0
400

chain 900 1 1000 + 2000 3000 5 5000 - 0 1000 2
1000
"""


def blocks(tmp_path):
    p = tmp_path / "t.chain"
    p.write_text(CHAIN)
    return lift.load_chain(str(p))


def test_chain_parse_keeps_forward_blocks_only(tmp_path):
    b = blocks(tmp_path)
    t_start, q_start, size, q_name = b["1"]
    assert list(t_start) == [0, 600]
    assert list(q_start) == [100, 600]
    assert list(size) == [500, 400]


def test_positions_inside_a_block_shift_by_the_offset(tmp_path):
    b = blocks(tmp_path)
    ok, new, chrom = lift.lift_positions(b, "1", np.array([10, 650]), np.array([10, 650]))
    assert list(ok) == [True, True]
    assert list(new) == [110, 650]


def test_span_across_a_gap_is_not_lifted(tmp_path):
    b = blocks(tmp_path)
    ok, _, _ = lift.lift_positions(b, "1", np.array([495]), np.array([605]))
    assert not ok[0]


def test_position_in_a_deleted_stretch_is_not_lifted(tmp_path):
    b = blocks(tmp_path)
    ok, _, _ = lift.lift_positions(b, "1", np.array([550]), np.array([550]))
    assert not ok[0]


UCSC_CHAIN = """chain 5000000000 chr1 1000 + 0 1000 chr1 2000 + 100 1100 1
1000

chain 4000000000 chr1 1000 + 500 900 chr1 2000 + 900 1300 2
400

chain 3000000000 chr2 1000 + 0 1000 chr2 1000 - 0 1000 3
1000
"""


def test_fallback_chain_is_deoverlapped_and_bare_named(tmp_path):
    p = tmp_path / "u.chain"
    p.write_text(UCSC_CHAIN)
    b = lift.load_chain(str(p), strip_chr=True, deoverlap=True)
    t_start, q_start, size, q_name = b["1"]
    # the second chain starts inside the first block and is dropped; the minus-strand chain of chr2 is not used
    assert list(t_start) == [0] and list(q_start) == [100] and list(size) == [1000] and list(q_name) == ["1"]
    assert len(b["2"][0]) == 0


def test_fallback_lifts_only_what_the_first_chain_cannot(tmp_path, monkeypatch):
    primary = tmp_path / "p.chain"
    primary.write_text(CHAIN)
    fallback = tmp_path / "f.chain"
    fallback.write_text(UCSC_CHAIN)
    sites = tmp_path / "s.tsv"
    # CHROM POS REF ALT AC NS AC_Het AC_Hom SF QUAL; pos 11 is in a primary block (offset +100), pos 551 is in the primary gap
    # (the deleted stretch 500-600) but inside the fallback block (offset +100 as well)
    sites.write_text("1\t11\tA\tG\t1\t1\t1\t0\t1\t.\n1\t551\tA\tG\t1\t1\t1\t0\t1\t.\n")
    out, bad = tmp_path / "o.vcf", tmp_path / "b.tsv"
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("1\t2000\t0\t60\t61\n")
    monkeypatch.setenv("GRCH38_FASTA", str(tmp_path / "ref.fa"))  # the script reads ref.fa.fai
    monkeypatch.setattr(lift, "FALLBACK_REGIONS", {"1": [(500, 700)]})  # pos 551 is inside, pos 11 is not (and the primary chain lifts it)
    import sys as _sys

    argv = _sys.argv
    _sys.argv = ["x", str(primary), str(sites), str(out), str(bad), str(fallback)]
    try:
        lift.main()
    finally:
        _sys.argv = argv
    rows = [ln.split("\t") for ln in out.read_text().splitlines() if not ln.startswith("#")]
    assert [(r[0], r[1]) for r in rows] == [("1", "111"), ("1", "651")]
    assert rows[0][7].endswith("SF=1") and rows[1][7].endswith(";LIFTFB")  # only the fallback lift is flagged
    assert bad.read_text() == ""


def test_fallback_is_not_used_outside_its_regions(tmp_path, monkeypatch):
    primary, fallback, sites = tmp_path / "p.chain", tmp_path / "f.chain", tmp_path / "s.tsv"
    primary.write_text(CHAIN)
    fallback.write_text(UCSC_CHAIN)
    sites.write_text("1\t551\tA\tG\t1\t1\t1\t0\t1\t.\n")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("1\t2000\t0\t60\t61\n")
    monkeypatch.setenv("GRCH38_FASTA", str(tmp_path / "ref.fa"))  # the script reads ref.fa.fai
    monkeypatch.setattr(lift, "FALLBACK_REGIONS", {"1": [(10, 20)]})  # the site is in the primary gap but outside the fallback region
    out, bad = tmp_path / "o.vcf", tmp_path / "b.tsv"
    import sys as _sys

    argv = _sys.argv
    _sys.argv = ["x", str(primary), str(sites), str(out), str(bad), str(fallback)]
    try:
        lift.main()
    finally:
        _sys.argv = argv
    assert not [ln for ln in out.read_text().splitlines() if not ln.startswith("#")]
    assert bad.read_text().startswith("1\t551")


def test_fallback_ignores_low_score_chains(tmp_path):
    p = tmp_path / "low.chain"
    p.write_text("chain 5000 chr1 1000 + 0 1000 chr1 2000 + 100 1100 1\n1000\n")
    b = lift.load_chain(str(p), strip_chr=True, deoverlap=True, min_score=lift.FALLBACK_MIN_SCORE)
    assert len(b["1"][0]) == 0
