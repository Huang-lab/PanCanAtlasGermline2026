"""Regression tests for PR 1: privacy-guard hardening, Zenodo gnomAD mechanism tier symmetry, and aggregate re-identification safeguards."""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "analysis"))

import check_no_case_identifiers as guard  # noqa: E402
import zenodo_release as zr  # noqa: E402


def _load_analysis(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "analysis" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


a22 = _load_analysis("A22_export_comprehensive_reclassification")
a5b = _load_analysis("A5b_expr_gene_variant")
a4c = _load_analysis("A4c_loh_gene_variant")
a20b = _load_analysis("A20b_subancestry_founders_chip")

# Runtime-assembled synthetic probes so the test source itself never holds literal barcodes or machine/cloud paths
PATIENT = "-".join(("TCGA", "ZZ", "9999"))
SHORT_ID = "-".join(("ZZ", "9999"))


def test_a22_gnomad_export_applies_off_mechanism_tier_rule(tmp_path):
    gn_cols = ["id", "gene", "consequence", "hgvsc", "hgvsp", "acmg", "acmg_criteria",
               "clinvar_sig", "clinvar_review", "tier", "tier_basis", "AC", "AN"]
    gnomad = pd.DataFrame([
        {c: "" for c in gn_cols} | {"id": "chr2:1:G:A", "gene": "ALK", "consequence": "stop_gained", "hgvsp": "p.Arg1275Ter", "tier": "P/LP", "AC": 4, "AN": 100000},
        {c: "" for c in gn_cols} | {"id": "chr12:2:C:T", "gene": "POLE", "consequence": "stop_gained", "hgvsp": "p.Trp1834Ter", "tier": "P/LP", "AC": 8, "AN": 100000},
        {c: "" for c in gn_cols} | {"id": "chr7:3:G:A", "gene": "EGFR", "consequence": "missense_variant", "hgvsp": "p.Gly428Asp", "tier": "P/LP", "AC": 2, "AN": 100000},
        {c: "" for c in gn_cols} | {"id": "chr7:4:G:A", "gene": "EGFR", "consequence": "missense_variant", "hgvsp": "p.Arg776His", "tier": "P/LP", "AC": 1, "AN": 100000},
        {c: "" for c in gn_cols} | {"id": "chr15:5:C:T", "gene": "GREM1", "consequence": "frameshift_variant", "hgvsp": "p.Ala10fs", "tier": "P/LP", "AC": 1, "AN": 100000},
        {c: "" for c in gn_cols} | {"id": "chr17:6:G:A", "gene": "BRCA1", "consequence": "stop_gained", "hgvsp": "p.Arg1203Ter", "tier": "P/LP", "AC": 5, "AN": 100000},
    ])
    cand_row = pd.DataFrame([{
        "id": "37:17:6:G:A", "chrom": "17", "pos": 6, "ref": "G", "alt": "A",
        "gene": "BRCA1", "transcript": "ENST1", "mane_select": "NM_1",
        "consequence": "stop_gained", "impact": "HIGH", "exon": "10/23", "intron": "",
        "hgvsc": "c.3607C>T", "hgvsp": "p.Arg1203Ter", "acmg": "P", "acmg_criteria": "PVS1",
        "clinvar_sig": "Pathogenic", "clinvar_review": "criteria_provided",
        "gnomad_max_af": 5e-5, "gnomad_max_pop": "nfe", "gnomad_ac": 5, "gnomad_an": 100000,
        "revel": np.nan, "spliceai_max": 0.0, "phylop": 3.0, "pli": 0.9, "loeuf": 0.2,
        "clingen": "", "reason": "acmg_plp", "in_panel": 1, "tier": "P/LP", "tier_basis": "engine",
        "cohort_ac": 1,
    }])
    panel = pd.DataFrame({
        "gene": ["ALK", "POLE", "EGFR", "GREM1", "BRCA1"],
        "moi_class": ["AD", "AD", "AD", "AD", "AD"],
        "primary": [True, True, False, False, True],
    })
    out_dir = tmp_path / "rel"
    a22.write_release(
        out_dir, cand_row, pd.Series(dtype="int64"), pd.Series(dtype="object"),
        panel, gnomad, scope="panel", inputs={}, git={"commit": "a" * 40, "dirty": False}, annotation=None,
    )
    exported = pd.read_csv(out_dir / a22.GNOMAD_FILE, sep="\t").set_index("id")["tier"].to_dict()
    assert exported == {
        "chr2:1:G:A": "P/LP_offmech",
        "chr12:2:C:T": "P/LP_offmech",
        "chr7:3:G:A": "P/LP_offmech",
        "chr7:4:G:A": "P/LP",
        "chr15:5:C:T": "P/LP_offmech",
        "chr17:6:G:A": "P/LP",
    }


def test_guard_working_tree_mode_scans_dangling_and_valid_symlinks(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "-C", str(repo), "init", "-q"], check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.email", "t@example.org"], check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.name", "t"], check=True)

    dangling = repo / "dangling_ref.tsv"
    dangling.symlink_to(f"/nonexistent_dir/{PATIENT}-01A.vcf")
    clean_target = repo / "clean.txt"
    clean_target.write_text("gene\tn\nBRCA1\t5\n")
    clean_link = repo / "clean_link.txt"
    clean_link.symlink_to("clean.txt")

    subprocess.run(["git", "-C", str(repo), "add", "dangling_ref.tsv", "clean.txt", "clean_link.txt"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-q", "-m", "symlinks"], check=True)

    problems = guard.scan(repo, cohort_list=tmp_path / "missing_cohort.txt", staged=False)
    assert any(name == "dangling_ref.tsv" and "TCGA barcode" in what for name, what, _ in problems)
    assert all(PATIENT not in f"{name} {what}" for name, what, _ in problems)
    assert not any(name == "clean_link.txt" for name, _, _ in problems)


def test_guard_detects_per_case_identifier_keys_in_json_and_jsonl_without_cohort_list():
    bad_json = json.dumps([{"bcr_patient_barcode": SHORT_ID, "gene": "BRCA1"}]).encode()
    bad_jsonl = (json.dumps({"patient_id": SHORT_ID, "variant": "17:41245466:G:A"}) + "\n").encode()
    clean_json = json.dumps({"genes": [{"gene": "BRCA1", "carriers_bin": "3-4"}]}).encode()

    p_json = guard.scan_blob("records.json", bad_json, short=frozenset())
    p_jsonl = guard.scan_blob("records.jsonl", bad_jsonl, short=frozenset())
    p_clean = guard.scan_blob("clean.json", clean_json, short=frozenset())

    assert any("per-case identifier column" in what for _, what, _ in p_json)
    assert any("per-case identifier column" in what for _, what, _ in p_jsonl)
    assert p_clean == []


def test_guard_sheet_rows_decodes_ooxml_boolean_cells_and_passes_zenodo_count_audit(tmp_path):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "S3C"
    ws.append(["id", "gene", "carriers", "in_gnomad_table", "in_2018_table"])
    ws.append(["37:17:41209079:T:TG", "BRCA1", 13, True, True])
    ws.append(["37:17:41245090:TG:T", "BRCA1", 3, False, True])
    xlsx_path = tmp_path / "supp.xlsx"
    wb.save(xlsx_path)

    import zipfile
    with zipfile.ZipFile(xlsx_path) as zf:
        rows = guard.sheet_rows(zf, max_rows=None)[0]
    assert rows[1][3:] == ["TRUE", "TRUE"]
    assert rows[2][3:] == ["FALSE", "TRUE"]
    assert zr.audit_release([xlsx_path], frozenset()) == []
    assert zr.exempt_column("in_gnomad_table", reference=False)
    assert zr.exempt_column("in_2018_table", reference=False)


def test_zenodo_local_path_catches_hpc_windows_and_cloud_identifiers():
    arion = "/".join(("", "sc", "arion", "projects", "lab", "file.tsv"))
    hpc_u = "/".join(("", "hpc", "users", "researcher01", "file.tsv"))
    win_u = "\\".join(("C:", "Users", "researcher01", "Documents", "file.tsv"))
    wb_id = "-".join(("wb", "workspace1234"))
    aou_id = "-".join(("aou", "rw", "namespace1234"))
    fc_id = "-".join(("fc", "secure", "000011112222"))
    gs_uri = "://".join(("gs", "bucket-controlled-01/data.vcf"))

    for probe in (arion, hpc_u, win_u, wb_id, aou_id, fc_id, gs_uri):
        assert zr.LOCAL_PATH.search(probe), f"missed {probe}"
    for safe in ("results/A1_gene_excess_main.tsv", "https://zenodo.org/records/100", "analysis/common.py"):
        assert not zr.LOCAL_PATH.search(safe)


def test_zenodo_count_audit_detects_variant_entries_without_id_header(tmp_path):
    df_var = pd.DataFrame({
        "tier_group": ["Tier2B_founder_gt0.5pct", "Primary_set_gene"],
        "entry": ["CHEK2 c.1100delC (BRCA)", "POT1 P/LP rare (all cancers)"],
        "gene": ["CHEK2", "POT1"],
        "n_cases": ["1073", "10380"],
        "carriers_obs": ["3", "11"],
        "loh_obs": ["2", "0"],
        "loh_evaluable": ["2", "10"],
    })
    msgs = zr.audit_frame(df_var, "results/tier2.tsv")
    assert any("'loh_obs'" in m for m in msgs)
    assert any("'loh_evaluable'" in m for m in msgs)

    tsv_path = tmp_path / "tier2.tsv"
    df_var.to_csv(tsv_path, sep="\t", index=False)
    rel_msgs = zr.audit_release([tsv_path], frozenset())
    assert any("loh_obs" in m for m in rel_msgs)

    # Pure gene-level rows without HGVS coding/protein tokens stay treated as gene tables
    df_gene_only = pd.DataFrame({
        "tier_group": ["Primary_set_gene"],
        "entry": ["POT1 rare (SKCM+SARC)"],
        "gene": ["POT1"],
        "carriers_obs": ["2"],
    })
    assert zr.audit_frame(df_gene_only, "results/genes_only.tsv") == []


def test_a5b_withholds_carrier_cancer_subset_sum_n_when_sub3_cancer_present():
    fit = {"carriers": 3, "n": 1281, "beta_int": -1.5}
    red_blank = a5b.redact_variant_fit_n(fit, n_cancers=2, top_ca="")
    assert np.isnan(red_blank["n"]) and fit["n"] == 1281

    red_partial = a5b.redact_variant_fit_n({"carriers": 4, "n": 1359, "beta_int": -1.2}, n_cancers=2, top_ca="BRCA (3)")
    assert np.isnan(red_partial["n"])

    kept_single = a5b.redact_variant_fit_n({"carriers": 3, "n": 179, "beta_int": -0.8}, n_cancers=1, top_ca="PCPG (3)")
    assert kept_single["n"] == 179


def test_a4c_coarsens_variant_expectations_when_sub3_cancer_present():
    raw = {
        "carriers_seg": 3,
        "loh_obs": 2,
        "loh_expected": 1.7613923202358883,
        "loh_baseline": 0.5871307734119627,
        "loh_fold": 1.1354653802123456,
        "loh_wgd_expected": 1.8148917611215742,
        "loh_wgd_fold": 1.1019940932123456,
        "del_expected": 0.6400864476064958,
        "cn_expected": 0.7280753680166194,
        "amp_expected": 0.3932305046127728,
        "amp_wgd_expected": 0.5568827172501016,
        "biallelic_expected": 1.773022003330617,
        "biallelic_fold": 1.6920263788968823,
        "loh_p": 0.1558628299228686,
    }
    coarsened = a4c.coarsen_suppressed_variant_expectations(raw, n_cancers=2, top_ca="")
    assert coarsened["loh_expected"] == pytest.approx(1.76, abs=1e-9)
    assert str(coarsened["loh_expected"]) == "1.76"
    assert str(coarsened["del_expected"]) == "0.64"
    assert coarsened["loh_p"] == raw["loh_p"]  # p-values untouched for BH FDR

    untouched = a4c.coarsen_suppressed_variant_expectations(raw, n_cancers=1, top_ca="PCPG (3)")
    assert untouched["loh_expected"] == raw["loh_expected"]


def test_a20b_sanitizes_sub3_tier2_counts_for_public_output():
    r_sub3_carriers = a20b.sanitize_public_tier2_row({
        "entry": "POT1 P/LP rare (SKCM+SARC+GBM+LGG)",
        "carriers_obs": 2,
        "carriers_exp": 0.7877,
        "obs_over_exp": 2 / 0.7877,
        "p_burden": 0.1868,
        "loh_obs": 0,
        "loh_evaluable": 1,
        "loh_fold": 0.0,
        "p_loh": 1.0,
    })
    assert r_sub3_carriers["carriers_obs"] == "1-2"
    assert np.isnan(r_sub3_carriers["obs_over_exp"])
    assert np.isnan(r_sub3_carriers["loh_evaluable"]) and np.isnan(r_sub3_carriers["loh_obs"])

    r_sub3_loh = a20b.sanitize_public_tier2_row({
        "entry": "CHEK2 c.1100delC (BRCA)",
        "carriers_obs": 3,
        "carriers_exp": 4.2726,
        "obs_over_exp": 3 / 4.2726,
        "p_burden": 0.7992,
        "loh_obs": 2,
        "loh_evaluable": 2,
        "loh_fold": 2.6025,
        "p_loh": 0.1476,
    })
    assert r_sub3_loh["carriers_obs"] == 3
    assert np.isnan(r_sub3_loh["loh_evaluable"]) and np.isnan(r_sub3_loh["loh_obs"])
    assert np.isnan(r_sub3_loh["loh_fold"]) and np.isnan(r_sub3_loh["p_loh"])


def test_gitignore_covers_ruff_cache_and_ci_runs_full_suite(tmp_path):
    import os
    import shutil

    probe_repo = tmp_path / "probe_repo"
    probe_repo.mkdir()
    shutil.copy(ROOT / ".gitignore", probe_repo / ".gitignore")
    isolated_env = {
        **os.environ,
        "HOME": str(tmp_path),
        "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_NOSYSTEM": "1",
        "XDG_CONFIG_HOME": str(tmp_path),
    }
    subprocess.run(["git", "-C", str(probe_repo), "init", "-q"], env=isolated_env, check=True)
    res = subprocess.run(
        ["git", "-c", f"core.excludesFile={os.devnull}", "-C", str(probe_repo), "check-ignore", "-q", ".ruff_cache/0.17.7/cache"],
        env=isolated_env,
        check=False,
    )
    assert res.returncode == 0
    wf = yaml.safe_load((ROOT / ".github/workflows/privacy-guard.yml").read_text())
    assert "tests" in wf["jobs"]
    wf_text = (ROOT / ".github/workflows/privacy-guard.yml").read_text()
    assert "test_public_release.py" in wf_text and "test_zenodo_release.py" in wf_text
    assert "ruff check" in wf_text
