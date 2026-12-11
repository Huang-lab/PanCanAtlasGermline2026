"""Tests of the static portal (portal/, vercel.json, .vercelignore) that need no browser and no Node.

They compare the committed data bundles with results/ at run time (no number of the data is copied into this file), check the contract
between app.js and the bundle, the statistic templates of index.html, the privacy rules, the deployment files, the text rules and the
colour contrast of the style sheet.
The Node tests of the page behaviour are in tests/test_portal_node.py.
"""
from __future__ import annotations

import ast
import gzip
import html
import importlib.util
import json
import math
import re
import sys
from html.parser import HTMLParser
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
PORTAL = ROOT / "portal"
RESULTS = ROOT / "results"
CATALOG = RESULTS / "catalog"

BIN_LABELS = ["<10%", "10-20%", "20-40%", "40-60%", ">60%"]
CARRIER_BINS = ["1-2", "3-4", "5+"]
EM_DASH = chr(0x2014)  # written as a code point so that this file holds no em dash itself
# the same rule as the bundle: 3 significant digits for p-values, FDRs and allele frequencies, 4 decimals otherwise
SIGNIFICANT_COLUMN = re.compile(r"(^|_)(p|fdr)(_|$)|(^|_)af$")


# ---------- loaders ----------
def _reject_constant(name: str):
    raise ValueError(f"non-standard JSON token {name}")


def _load_strict(path: Path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


def _import_by_path(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def build_mod():
    return _import_by_path("portal_build_under_test", PORTAL / "build_portal_data.py")


@pytest.fixture(scope="module")
def bundle():
    return _load_strict(PORTAL / "data/atlas_bundle.json")


@pytest.fixture(scope="module")
def exome():
    return json.loads(gzip.decompress((PORTAL / "data/exome_loh_atlas.json.gz").read_bytes()).decode("utf-8"), parse_constant=_reject_constant)


@pytest.fixture(scope="module")
def app_js():
    return (PORTAL / "app.js").read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def index_html():
    return (PORTAL / "index.html").read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def contract(app_js):
    match = re.search(r"/\* bundle-contract:begin \*/(.*?)/\* bundle-contract:end \*/", app_js, re.S)
    assert match, "app.js has no bundle-contract block"
    return json.loads(match.group(1))


@pytest.fixture(scope="module")
def stats(bundle):
    return bundle["meta"]["stats"]


@pytest.fixture(scope="module")
def stats_lib():
    return _import_by_path("stats_lib_under_test", ROOT / "scripts/stats_lib.py")


@pytest.fixture(scope="module")
def a21_summary():
    return _load_strict(RESULTS / "A21_summary.json")


@pytest.fixture(scope="module")
def panel_lookup():
    return pd.read_csv(CATALOG / "tcga_panel_loh_wgd_lookup_2026.tsv", sep="\t")


@pytest.fixture(scope="module")
def atlas():
    return pd.read_csv(CATALOG / "tcga_exomewide_loh_background_atlas_2026.tsv.gz", sep="\t", dtype={"chrom37": str})


def _tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(RESULTS / name, sep="\t")


def _round_like_bundle(column: str, value: float):
    if value == 0:
        return 0.0
    if value == int(value) and not SIGNIFICANT_COLUMN.search(column):
        return int(value)
    return float(f"{value:.3g}") if SIGNIFICANT_COLUMN.search(column) else round(value, 4)


def _bin_of(rate: float, edges: list[float]) -> str:
    for label, upper in zip(BIN_LABELS, edges, strict=False):
        if rate < upper:
            return label
    return BIN_LABELS[-1]


class _TemplateCollector(HTMLParser):
    """Collects (template, text) of every element that carries data-stat-text, and fails when such an element has children."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.items: list[tuple[str, str]] = []
        self._open: list | None = None
        self.nested: list[str] = []

    def handle_starttag(self, tag, attrs):
        if self._open is not None:
            self.nested.append(tag)
            return
        template = dict(attrs).get("data-stat-text")
        if template is not None:
            self._open = [tag, template, []]

    def handle_data(self, data):
        if self._open is not None:
            self._open[2].append(data)

    def handle_endtag(self, tag):
        if self._open is not None and tag == self._open[0]:
            self.items.append((self._open[1], "".join(self._open[2])))
            self._open = None


def _templates(index_html: str) -> list[tuple[str, str]]:
    parser = _TemplateCollector()
    parser.feed(index_html)
    assert not parser.nested, f"elements with a data-stat-text template have child elements: {parser.nested[:5]}"
    return parser.items


def _render(template: str, stats: dict[str, str]) -> str:
    return re.sub(r"\{([a-z][a-z0-9_]*)\}", lambda m: stats[m.group(1)], template)


# ---------- contract between app.js and the bundle ----------
def test_data_files_are_strict_json_and_have_the_expected_blocks(bundle, exome):
    assert set(bundle) >= {"meta", "genes", "variants", "gene_cancer_cells", "gene_loci", "loh_wgd_lookup"}
    assert set(exome) == {"cancers", "cell_fields", "genes"}


def test_contract_blocks_match_the_bundle(bundle, contract):
    for name, fields in contract["blocks"].items():
        rows = bundle[name]
        assert rows, f"block {name} is empty"
        present = set().union(*(r.keys() for r in rows))
        if name in ("genes", "variants"):
            # these two keep every column of their tables (the TSV downloads and the detail panels list all of them)
            assert set(fields) <= present, f"{name}: contract fields missing from every record: {sorted(set(fields) - present)}"
        else:
            assert present == set(fields), f"{name}: bundle fields and contract differ: {sorted(present ^ set(fields))}"


def test_contract_top_level_and_meta_keys_exist(bundle, contract):
    assert set(contract["top"]) <= set(bundle)
    assert set(contract["meta"]) <= set(bundle["meta"])
    for part in ("schemas", "calculator", "exome_loh_atlas"):
        assert set(contract[part]) <= set(bundle["meta"][part]), part


def test_download_schemas_name_existing_fields(bundle):
    schemas = bundle["meta"]["schemas"]
    variant_keys = set().union(*(v.keys() for v in bundle["variants"]))
    gene_keys = set().union(*(g.keys() for g in bundle["genes"]))
    assert set(schemas["data_s1_columns"]) <= set(schemas["data_s2_columns"])
    assert set(schemas["data_s2_columns"]) <= variant_keys
    assert set(schemas["gene_columns"]) <= gene_keys


def test_carrier_excess_fields_come_together(bundle):
    """The heatmap and the gene table subtract expected from observed carriers, so a gene with an FDR has both counts."""
    for g in bundle["genes"]:
        if "burden_fdr" in g:
            assert isinstance(g["tcga_carriers"], int) and isinstance(g["gnomad_exp"], float), g["gene"]


def test_a_blank_copy_number_fit_is_absent_together(bundle):
    """carriers_cn is blank when the copy-number-adjusted model was not fitted; its estimate is blank too and nothing shows 0 for it."""
    for g in bundle["genes"]:
        for prefix in ("rna", "rppa"):
            has_n, has_beta = f"{prefix}_carriers" in g, f"{prefix}_cn_adj_sd" in g
            assert has_n == has_beta, (g["gene"], prefix)
            if f"{prefix}_fdr" in g:
                assert has_beta, (g["gene"], prefix)
            if has_n:
                assert g[f"{prefix}_carriers"] > 0, (g["gene"], prefix)


# ---------- statistics in the page text ----------
def test_every_statistic_is_defined_and_used(app_js, index_html, stats):
    in_html = {k for template, _ in _templates(index_html) for k in re.findall(r"\{([a-z][a-z0-9_]*)\}", html.unescape(template))}
    in_js = set(re.findall(r'\bS\("([a-z0-9_]+)"\)', app_js)) | set(re.findall(r"(?<!\$)\{([a-z][a-z0-9_]*)\}", app_js))
    used = in_html | in_js
    assert not used - set(stats), f"statistics read but not defined: {sorted(used - set(stats))}"
    assert not set(stats) - used, f"statistics defined but shown nowhere: {sorted(set(stats) - used)}"


def test_index_html_text_is_the_rendering_of_its_templates(index_html, stats):
    items = _templates(index_html)
    assert len(items) > 40
    wrong = [(t, text) for t, text in items if _render(html.unescape(t), stats) != text]
    assert not wrong, f"{len(wrong)} elements do not hold the text of their template, for example {wrong[:2]}"


# Numerals of the static page text that are definitions and not results: sub-tier point ranges, thresholds, page sizes, bins, citations
ALLOWED_STATIC_NUMERALS = {
    "0", "1", "2", "3", "4", "5", "10", "50", "100", "250",  # list numbers, point steps, page sizes
    "0.05", "0.10", "1.0", "4.1",  # FDR cut-offs, the viewport scale, the gnomAD release
    "1-2", "3-4", "5+", "6-9", "4-5", "2-3", "0-1",  # carrier bins and the point ranges of the sub-tiers
    "2018", "2026", "173:355",  # years and the citation
}


def test_static_page_text_holds_no_result_numerals(index_html):
    static = re.sub(r"<!--.*?-->", "", index_html, flags=re.S)
    static = re.sub(r'<(\w+)([^>]*?)\sdata-stat-text="[^"]*"([^>]*)>.*?</\1>', "<GEN/>", static, flags=re.S)
    static = re.sub(r'\sdata-stat-text="[^"]*"', "", static)
    attrs = " ".join(m.group(2) for m in re.finditer(r'\s(title|placeholder|aria-label|alt|content)="([^"]*)"', static))
    text = html.unescape(attrs + " " + re.sub(r"<[^>]+>", " ", static))
    text = re.sub(r"\b[A-Za-z]+\d[A-Za-z0-9_]*\b|\b\d+_\d+[a-z]+\b", " ", text)  # identifiers such as R474H, S2, A10c, PS3, GRCh38, 657_661del
    tokens = set(re.findall(r"\d+(?:[.,:\-]\d+)*\+?", text))
    unknown = sorted(t for t in tokens if t not in ALLOWED_STATIC_NUMERALS)
    assert not unknown, f"numerals in the static page text; use a data-stat-text template for results or allow a definition: {unknown}"


def test_app_js_holds_no_result_numerals(app_js, stats):
    code = re.sub(r"/\* bundle-contract:begin \*/.*?/\* bundle-contract:end \*/", "", app_js, flags=re.S)
    code = re.sub(r"(?m)^\s*//[^\n]*", "", code)
    code = re.sub(r"/\*.*?\*/", "", code, flags=re.S)
    assert not re.findall(r"\b\d{1,3}(?:,\d{3})+\b", code), "a thousands-separated number is written into app.js"
    shown = {tok for value in stats.values() for tok in re.findall(r"\d{3,}(?:[.,]\d+)*", value)}
    literals = [t for t in shown if re.search(r"(?<![\w.$])" + re.escape(t) + r"(?![\w.]\d|\w)", code)]
    # 249 is also an SVG coordinate: only a number written next to a unit word can be a copied result
    unit = re.compile(r"(?<![\w.$])\d[\d,.]*\s*(?:genes?|patients?|tumou?rs?|cases|variants|cancer types|alleles|assays|samples|loci)\b", re.I)
    counted = [m.group(0) for m in unit.finditer(code) if not code[max(0, m.start() - 4): m.start()].endswith(("per ", "1-"))]
    assert not counted, f"a count with a unit is written into app.js: {counted[:3]}"
    assert not [t for t in literals if len(t) >= 4], f"result numbers copied into app.js: {literals}"


def test_statistics_match_the_results_files(stats, a21_summary):
    """Recomputes the statistics of the page from results/ and compares the displayed text (nothing is copied into this file)."""
    a1 = _tsv("A1_carrier_frequency_main.tsv")
    row = a1[a1["cancer"] == "ALL"].iloc[0]
    n_cases = int(row["n_cases"])
    assert stats["n_cases"] == f"{n_cases:,}"
    assert stats["n_carriers"] == f"{int(row['n_carriers']):,}"
    assert stats["carrier_pct"] == f"{row['freq'] * 100:.1f}"
    assert stats["expected_pct"] == f"{row['expected_gnomad'] / n_cases * 100:.1f}"
    assert stats["excess_raw_per_100"] == f"{row['excess_per_100']:.1f}"
    assert stats["excess_cal_per_100"] == f"{row['excess_calibrated_per_100']:.1f}"
    a0 = _load_strict(RESULTS / "A0_pipeline_counts.json")
    assert stats["n_pancan_cases"] == f"{int(a0['carrier_patients']):,}"
    assert stats["n_excluded_cases"] == f"{int(a0['carrier_patients']) - n_cases:,}"
    assert stats["n_cancers"] == f"{(a1['cancer'] != 'ALL').sum():,}"

    panel = pd.read_csv(ROOT / "analysis/gene_panel/primary_set_v2.tsv", sep="\t")
    primary = panel["primary_v2"].astype(bool)
    ar = (panel["moi_class_v2"] == "AR") & ~primary
    assert stats["n_panel_genes"] == f"{len(panel):,}"
    assert stats["n_primary_genes"] == f"{int(primary.sum()):,}"
    assert stats["n_ar_genes"] == f"{int(ar.sum()):,}"
    assert stats["n_other_genes"] == f"{int((~primary & ~ar).sum()):,}"
    assert stats["n_burden_genes"] == f"{int(_tsv('A1_gene_excess_main.tsv')['fdr_excess'].notna().sum()):,}"

    s1 = pd.read_csv(CATALOG / "germline_plp_catalog_2026.tsv", sep="\t", nrows=1)
    s2 = pd.read_csv(CATALOG / "germline_variant_atlas_2026_enriched.tsv", sep="\t", low_memory=False)
    assert stats["n_variants"] == f"{len(s2):,}"
    assert stats["n_s1_columns"] == f"{s1.shape[1]:,}"
    assert stats["n_s2_columns"] == f"{s2.shape[1]:,}"
    assert stats["n_s2_extra_columns"] == f"{s2.shape[1] - s1.shape[1]:,}"

    sub = _tsv("A17b_vus_subtiers_svc_v4.tsv")
    n_vus = int(sub["unique_variants"].sum())
    down = int(sub[sub["svc_v4_subtier"].str.startswith("Downgraded")]["unique_variants"].sum())
    assert stats["n_vus_unique"] == f"{n_vus:,}"
    assert stats["pct_vus_downgraded"] == f"{down / n_vus * 100:.1f}"

    bench = _tsv("A17b_engine_comparison_clinvar.tsv")
    bench = bench[bench["reference"] == "ClinVar >=2*"]

    def sens(consequence: str, track: str) -> float:
        r = bench[(bench["consequence"] == consequence) & (bench["track"] == track)]
        assert len(r) == 1
        return float(r.iloc[0]["sensitivity"]) * 100

    mave_class = [c for c in bench["consequence"].unique() if re.fullmatch(r"missense_in_\d+_mave_genes", c)]
    assert len(mave_class) == 1
    assert stats["recall_t1_all"] == f"{sens('missense', 'T1_fastVEP_generic_v2'):.1f}"
    assert stats["recall_t4_all"] == f"{sens('missense', 'T4_VCEP_AlphaMissense_MAVE'):.1f}"
    assert stats["recall_t1_mave16"] == f"{sens(mave_class[0], 'T1_fastVEP_generic_v2'):.1f}"
    assert stats["recall_t4_mave16"] == f"{sens(mave_class[0], 'T4_VCEP_AlphaMissense_MAVE'):.1f}"
    assert stats["n_mave_primary_genes"] == re.fullmatch(r"missense_in_(\d+)_mave_genes", mave_class[0]).group(1)
    t4 = bench[(bench["consequence"] == mave_class[0]) & (bench["track"] == "T4_VCEP_AlphaMissense_MAVE")].iloc[0]
    assert stats["fp_mave16"] == f"{int(t4['fp_blb']):,}"
    assert stats["blb_mave16"] == f"{int(t4['clinvar_blb']):,}"

    mave = _tsv("A16b_mave_assay_oddspath.tsv")
    assert stats["n_mave_assays"] == f"{len(mave):,}"
    assert stats["n_mave_genes"] == f"{mave['gene'].nunique():,}"
    assert stats["n_tracks"] == f"{len(_tsv('A17b_symmetric_tcga_excess.tsv')):,}"

    val = _tsv("A10c_bayesian_model_validation_main.tsv")
    assert stats["n_val_benchmarks"] == f"{len(val):,}"
    assert stats["n_val_moderate"] == f"{int((val['mh_gene_lr_ge2pts'] >= 4.33).sum()):,}"

    msk = _load_strict(RESULTS / "A13b_summary.json")
    assert stats["n_msk_patients"] == f"{int(msk['msk_patients']):,}"
    assert stats["n_msk_calls"] == f"{int(msk['msk_total_germline_observations']):,}"
    assert stats["n_exome_genes"] == f"{int(a21_summary['exome_genes_covered']):,}"
    assert stats["n_exome_pairs"] == f"{int(a21_summary['exome_gene_cancer_rows']):,}"
    assert stats["n_panel_loh_genes"] == f"{int(a21_summary['panel_genes_covered']):,}"


def test_statistics_of_the_exome_atlas_match_the_catalog(stats, atlas, panel_lookup, a21_summary):
    assert len(atlas) == a21_summary["exome_gene_cancer_rows"]
    assert atlas["gene"].nunique() == a21_summary["exome_genes_covered"]
    tumors = atlas.groupby("cancer")["n_tumors"].max().sum()
    assert stats["n_absolute_tumors"] == f"{int(tumors):,}"
    assert panel_lookup[panel_lookup["wgd_stratum"] == "all"].groupby("cancer")["n_tumors"].max().sum() == tumors
    assert stats["n_s3_rows"] == f"{len(panel_lookup):,}"
    assert stats["min_tumors"] == f"{int(atlas['n_tumors'].min())}" == f"{int(panel_lookup['n_tumors'].min())}"
    per_gene = atlas.groupby("gene")["cancer"].nunique()
    assert stats["n_genes_partial_coverage"] == f"{int((per_gene < atlas['cancer'].nunique()).sum()):,}"
    chrx = atlas[atlas["chrom37"].astype(str) == "X"]
    assert stats["n_chrx_genes"] == f"{chrx['gene'].nunique():,}"
    assert stats["chrx_cancers"] == ", ".join(sorted(chrx["cancer"].unique()))
    assert stats["chrx_tumors_min"] == f"{int(chrx['n_tumors'].min()):,}"
    assert stats["chrx_tumors_max"] == f"{int(chrx['n_tumors'].max()):,}"

    def pct(gene: str, cancer: str) -> str:
        r = panel_lookup[(panel_lookup["gene"] == gene) & (panel_lookup["cancer"] == cancer) & (panel_lookup["wgd_stratum"] == "all")]
        assert len(r) == 1
        return f"{r.iloc[0]['any_loh_rate'] * 100:.0f}"

    assert stats["tp53_ov_loh_pct"] == pct("TP53", "OV")
    assert stats["brca1_ov_loh_pct"] == pct("BRCA1", "OV")


# ---------- the bundle against results/ ----------
def _same(column: str, got, raw: str):
    """A catalog cell (text) against the bundle value after the bundle rounding; a blank cell is an absent field or null."""
    if raw in ("", "nan"):
        assert got is None, (column, got)
        return
    if isinstance(got, bool):
        assert raw in ("True", "False") and got == (raw == "True"), (column, got, raw)
    elif isinstance(got, (int, float)):
        assert got == _round_like_bundle(column, float(raw)) or math.isclose(got, float(raw), rel_tol=5e-3, abs_tol=6e-5), (column, got, raw)
    else:
        assert got == raw, (column, got, raw)


def test_variant_records_equal_the_catalog_rows(bundle):
    cat = pd.read_csv(CATALOG / "germline_variant_atlas_2026_enriched.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert len(cat) == len(bundle["variants"])
    by_id = {(r["gene"], r["variant_id_grch38"]): r for r in bundle["variants"]}
    assert len(by_id) == len(cat), "variant ids are not unique"
    for row in cat.to_dict("records"):
        rec = by_id[(row["gene"], row["variant_id_grch38"])]
        for col, raw in row.items():
            _same(col, rec.get(col), raw)


def test_gene_records_equal_the_result_tables(bundle):
    genes = {g["gene"]: g for g in bundle["genes"]}
    a1 = _tsv("A1_gene_excess_main.tsv").set_index("gene")
    for gene, r in a1.iterrows():
        g = genes[gene]
        assert g["tcga_carriers"] == int(r["carriers"])
        assert g["gnomad_exp"] == _round_like_bundle("gnomad_exp", float(r["expected_gnomad"]))
        assert g["burden_rr"] == _round_like_bundle("burden_rr", float(r["fold"]))
        assert g["burden_fdr"] == _round_like_bundle("burden_fdr", float(r["fdr_excess"]))
    rna = _tsv("A5b_gene_expression_main.tsv")
    rna = rna[rna["consequence_class"] == "all"].set_index("gene")
    for gene, g in genes.items():
        if gene in rna.index and not math.isnan(rna.at[gene, "carriers_cn"]):
            assert g["rna_carriers"] == int(rna.at[gene, "carriers_cn"])
            assert g["rna_cn_adj_sd"] == _round_like_bundle("rna_cn_adj_sd", float(rna.at[gene, "beta_cn_int"]))
        else:
            assert "rna_carriers" not in g and "rna_cn_adj_sd" not in g, gene
    rppa = _tsv("A5b_rppa_gene_main.tsv")
    rppa = rppa[(rppa["relation"] == "cis") & rppa["is_primary_ab"].astype(bool) & (rppa["consequence_class"] == "all")].set_index("gene")
    for gene, g in genes.items():
        if gene in rppa.index and not math.isnan(rppa.at[gene, "carriers_cn"]):
            assert g["rppa_carriers"] == int(rppa.at[gene, "carriers_cn"])
        else:
            assert "rppa_carriers" not in g, gene


def test_panel_lookup_equals_the_catalog(bundle, panel_lookup):
    lookup = bundle["loh_wgd_lookup"]
    assert sum(len(c) for by_cancer in lookup.values() for c in by_cancer.values()) == len(panel_lookup)
    schema = bundle["meta"]["schemas"]["loh_lookup_cell"]
    for r in panel_lookup.itertuples(index=False):
        cell = dict(zip(schema, lookup[r.gene][r.cancer][r.wgd_stratum], strict=True))
        assert cell["n_tumors"] == r.n_tumors
        assert cell["any_loh_rate"] == _round_like_bundle("any_loh_rate", r.any_loh_rate)
        assert cell["loh_bg_bin"] == r.loh_bg_bin
        assert cell["acmg_v4_pts_segment_loh"] == r.acmg_v4_pts_segment_loh
        assert cell["acmg_v4_pts_loss_of_wt"] == r.acmg_v4_pts_loss_of_wt
    loci = bundle["gene_loci"]
    assert set(loci) == set(panel_lookup["gene"])


def test_exome_bundle_equals_the_atlas(exome, atlas, bundle):
    fields = exome["cell_fields"]
    assert fields == ["n_tumors", "any_loh_bp", "del_loh_bp", "cn_loh_bp", "amp_loh_bp", "mean_total_cn_x100", "bin_code"]
    cancers = exome["cancers"]
    assert cancers == bundle["meta"]["cancers"]
    cancer_ix = {c: i for i, c in enumerate(cancers)}
    assert len(exome["genes"]) == atlas["gene"].nunique() >= 17000
    rows = {}
    for gene, chrom, mid, cells in exome["genes"]:
        for ci, cell in enumerate(cells):
            if cell is not None:
                rows[(gene, ci)] = (chrom, mid, cell)
    assert len(rows) == len(atlas)
    for r in atlas.itertuples(index=False):
        chrom, mid, cell = rows[(r.gene, cancer_ix[r.cancer])]
        assert (cell[0], cell[1], cell[2], cell[3], cell[4]) == (
            r.n_tumors, round(r.any_loh_rate * 10000), round(r.del_loh_rate * 10000), round(r.cn_loh_rate * 10000), round(r.amp_loh_rate * 10000)
        ), (r.gene, r.cancer)
        assert cell[5] == round(r.mean_total_cn * 100)
        assert BIN_LABELS[cell[6]] == r.loh_bg_bin
        assert str(chrom) == str(r.chrom37) and mid == r.pos37_mid


# ---------- the calculator against its sources ----------
def test_calculator_points_follow_the_msk_likelihood_ratios(bundle, a21_summary, stats_lib):
    """Segment and wild-type-loss points per background stratum are lr_to_acmg_v4 of the MSK-IMPACT ratios (A13b), recomputed here."""
    t = _tsv("A13b_msk_baseline_stratified_lr.tsv")
    expected = {}
    for label in BIN_LABELS:
        pts = []
        for metric in ("Any LOH (matches TCGA segment-level LOH)", "Allele-specific Loss_of_WT (mutant retained!)"):
            r = t[(t["metric"] == metric) & (t["stratum"] == f"bg LOH {label}")]
            assert len(r) == 1, (metric, label)
            pts.append(stats_lib.lr_to_acmg_v4(float(r.iloc[0]["lr"]), float(r.iloc[0]["ci_lo"]), float(r.iloc[0]["ci_hi"]))[1])
        expected[label] = pts
    assert a21_summary["bin_points_segment_loss_of_wt"] == expected
    points = bundle["meta"]["calculator"]["points"]
    assert {b: [points[b]["seg"], points[b]["wt"]] for b in BIN_LABELS} == expected
    assert all(points[b]["mut"] == 0 for b in BIN_LABELS), "loss of the variant copy is information only"


def test_catalog_points_and_bins_follow_the_calculator(bundle, atlas, panel_lookup):
    calc = bundle["meta"]["calculator"]
    assert calc["bins"] == BIN_LABELS
    edges = calc["bin_edges"]
    assert edges == sorted(edges) and len(edges) == len(BIN_LABELS) - 1
    for name, frame in (("atlas", atlas), ("panel lookup", panel_lookup)):
        assert (frame["any_loh_rate"].map(lambda x: _bin_of(x, edges)) == frame["loh_bg_bin"]).all(), name
        for label in BIN_LABELS:
            sub = frame[frame["loh_bg_bin"] == label]
            assert (sub["acmg_v4_pts_segment_loh"] == calc["points"][label]["seg"]).all(), (name, label)
            assert (sub["acmg_v4_pts_loss_of_wt"] == calc["points"][label]["wt"]).all(), (name, label)


def test_calculator_rules_equal_the_a10c_source(bundle, stats):
    src = (ROOT / "analysis/A10c_bayesian_tumor_acmg_v4.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    sets = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) and node.targets[0].id in ("HR_CORE", "MMR_GENES"):
            sets[node.targets[0].id] = set(ast.literal_eval(node.value))
    meta = bundle["meta"]
    assert set(meta["hr_core_genes"]) == sets["HR_CORE"]
    assert set(meta["mmr_genes"]) == sets["MMR_GENES"]
    epi = re.search(r'epi_phenocopy"\] = np\.where\(df\["gene"\]\.isin\((\[[^\]]*\])\)', src)
    assert epi and set(meta["epi_genes"]) == set(ast.literal_eval(epi.group(1)))

    def grab(pattern: str) -> str:
        m = re.search(pattern, src)
        assert m, f"A10c no longer contains {pattern}"
        return m.group(1)

    scheme = meta["calculator"]["scheme"]
    assert stats["call_hr_sig_z"] == f"{float(grab(r'z_id6\"\]\.fillna\(-9\) >= ([0-9.]+)')):.1f}"
    assert stats["call_hrd_z"] == f"{float(grab(r'z_hrd\"\] >= ([0-9.]+)')):.1f}"
    assert stats["call_hrd_low_z"] == f"{float(grab(r'z_hrd\"\]\.fillna\(9\) < ([0-9.]+)')):.1f}"
    assert stats["call_id6_low_z"] == f"{float(grab(r'z_id6\"\]\.fillna\(9\) < ([0-9.]+)')):.1f}"
    assert stats["call_mmr_z"] == f"{float(grab(r'z_mmr\"\]\.fillna\(-9\) >= ([0-9.]+)')):.1f}"
    assert stats["call_mmr_hp"] == f"{int(grab(r'hp_indels\"\]\.fillna\(0\) >= ([0-9]+)'))}"
    assert stats["call_rppa_z"] == f"{float(grab(r'rppa_z\"\] <= -([0-9.]+)')):.1f}"
    assert scheme["pathway_pts"] == float(grab(r"np\.where\(pos_hr \| pos_mmr, ([0-9.]+),"))
    assert scheme["protein_pts"] == float(grab(r"prot_pts = np\.where\(pos_prot, ([0-9.]+),"))
    assert scheme["negative_hr_pts"] == float(grab(r"neg_pts = np\.where\(neg_hr_wt, (-[0-9.]+),"))
    cap = re.search(r"np\.clip\(s\.sum\(\), (-[0-9.]+), ([0-9.]+)\)", src)
    assert cap and scheme["cap"] == [float(cap.group(1)), float(cap.group(2))]
    assert float(grab(r'epi_silenced\"\] >= ([0-9.]+)')) == 0.5, "the methylation call of A10c changed: update the calculator text"


def test_calculator_criteria_equal_the_a10c_table(bundle):
    t = _tsv("A10c_tumor_criteria_lr_table_main.tsv")
    names = {
        "hr_loh_sig": "Core HR: locus LOH + sequence signature (ID6/SBS3)",
        "hr_loh_hrd": "Core HR: locus LOH + HRD >= 1.0 SD",
        "mmr": "MMR: MSI slippage (>=10 hp indels) or SBS_MMR >= 1.5 SD",
        "rppa": "RPPA tumor protein depletion (rank-INT z <= -1.5 SD)",
        "epi": "Somatic promoter methylation phenocopy (BRCA1/RAD51C/MLH1)",
    }
    scopes = {"all": "all_LoF_genes", "missense": "missense_only"}
    for key, name in names.items():
        for scope_key, rec in bundle["meta"]["calculator"]["criteria"][key].items():
            r = t[(t["criterion"] == name) & (t["scope"] == scopes[scope_key])]
            assert len(r) == 1, (key, scope_key)
            assert rec["lr_pos"] == round(float(r.iloc[0]["lr_pos"]), 4)
            assert rec["ci_lo"] == round(float(r.iloc[0]["ci_lo"]), 4)
            assert rec["ci_hi"] == round(float(r.iloc[0]["ci_hi"]), 4)


# ---------- privacy ----------
BARCODE = re.compile(r"TCGA-[A-Za-z0-9]{2}-[A-Za-z0-9]{4}")
PER_CASE_KEY = re.compile(r"(^|_)(patient|case|sample|participant|aliquot|submitter)(_id|_ids|_barcode|_name)?$|barcode", re.I)


def _keys(obj, found: set[str]):
    if isinstance(obj, dict):
        for k, v in obj.items():
            found.add(k)
            _keys(v, found)
    elif isinstance(obj, list):
        for v in obj[:5000]:
            _keys(v, found)


def test_no_tcga_barcode_in_any_portal_file(exome):
    texts = {
        "atlas_bundle.json": (PORTAL / "data/atlas_bundle.json").read_text(encoding="utf-8"),
        "exome_loh_atlas.json (decompressed)": json.dumps(exome),
        "index.html": (PORTAL / "index.html").read_text(encoding="utf-8"),
        "app.js": (PORTAL / "app.js").read_text(encoding="utf-8"),
        "README.md": (PORTAL / "README.md").read_text(encoding="utf-8"),
        "styles.css": (PORTAL / "styles.css").read_text(encoding="utf-8"),
    }
    for name, text in texts.items():
        assert not BARCODE.search(text), name
        assert "TCGA-" not in text, name
    raw = (PORTAL / "data/exome_loh_atlas.json.gz").read_bytes()
    assert not BARCODE.search(raw.decode("latin-1")), "barcode inside the compressed bytes"


def test_per_variant_carriers_are_bins_and_there_is_no_case_level_field(bundle, exome):
    keys: set[str] = set()
    _keys(bundle, keys)
    _keys(exome, keys)
    assert not [k for k in keys if PER_CASE_KEY.search(k)], "a per-case key name is in a bundle"
    for v in bundle["variants"]:
        assert v["carriers_bin"] in CARRIER_BINS, v["variant_id_grch38"]
        counts = [k for k in v if re.search(r"carrier|count|_n$", k) and k != "carriers_bin"]
        assert not counts, (v["variant_id_grch38"], counts)
        if v["carriers_bin"] == "1-2":
            assert not any(k in v for k in ("E_freq", "E_loh", "E_expr", "E_som", "n_evidence")), "tumor flags of a rare variant"


def test_exome_cells_have_the_minimum_tumor_count(exome, bundle):
    minimum = bundle["meta"]["calculator"]["min_tumors"]
    n = exome["cell_fields"].index("n_tumors")
    assert min(cell[n] for _g, _c, _m, cells in exome["genes"] for cell in cells if cell is not None) >= minimum


# ---------- deployment files ----------
def test_vercel_json_headers():
    cfg = _load_strict(ROOT / "vercel.json")
    assert cfg["outputDirectory"] == "portal"
    by_source = {h["source"]: {x["key"]: x["value"] for x in h["headers"]} for h in cfg["headers"]}
    site = by_source["/(.*)"]
    assert site["X-Content-Type-Options"] == "nosniff"
    assert site["X-Frame-Options"] == "DENY"
    csp = {d.split()[0]: d.split()[1:] for d in site["Content-Security-Policy"].split(";") if d.strip()}
    assert csp["default-src"] == ["'none'"]
    assert csp["script-src"] == ["'self'"], "no inline or remote script"
    assert csp["connect-src"] == ["'self'"]
    assert csp["img-src"] == ["'self'"]
    assert csp["frame-ancestors"] == ["'none'"] and csp["object-src"] == ["'none'"]
    assert csp["base-uri"] == ["'none'"] and csp["form-action"] == ["'none'"]
    assert "'unsafe-eval'" not in site["Content-Security-Policy"]
    assert set(csp["style-src"]) == {"'self'", "'unsafe-inline'"}
    assert by_source["/data/(.*)"]["Cache-Control"] == "public, max-age=0, must-revalidate"


def test_page_has_no_inline_script_handler_or_remote_resource(index_html, app_js):
    assert re.findall(r"<script\b[^>]*>", index_html) == ['<script src="app.js" defer>']
    for name, text in (("index.html", index_html), ("app.js", app_js)):
        assert not re.search(r"\son(?:click|change|input|keydown|keyup|keypress|submit|load|error|mouseover|mouseout|focus|blur)\s*=\s*[\"']", text), f"{name}: an event-handler attribute"
        assert "javascript:" not in text, name
        assert not re.search(r"\beval\(|new Function\(|document\.write\(", text), name
        assert "<style" not in text, f"{name}: an inline style element"
    assert not re.search(r'(?:src|href)="(?:https?:)?//', index_html), "a remote resource in index.html"
    css = (PORTAL / "styles.css").read_text(encoding="utf-8")
    assert "@import" not in css and "url(" not in css.replace("url(#", ""), "styles.css loads another resource"


def test_vercelignore_allows_exactly_what_the_page_serves():
    lines = [ln.strip() for ln in (ROOT / ".vercelignore").read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
    assert lines[0] == "*"
    allowed = {ln[1:] for ln in lines[1:] if ln.startswith("!")}
    served = {"vercel.json", "portal/", "portal/index.html", "portal/styles.css", "portal/app.js", "portal/favicon.svg",
              "portal/data/", "portal/data/atlas_bundle.json", "portal/data/exome_loh_atlas.json.gz"}
    assert allowed == served
    for rel in served:
        assert (ROOT / rel).exists(), rel
    for ref in ("data/atlas_bundle.json", "data/exome_loh_atlas.json.gz", "favicon.svg", "styles.css", "app.js"):
        assert f"portal/{ref}" in allowed


# ---------- text rules ----------
def _text_files() -> list[Path]:
    files = [p for p in PORTAL.iterdir() if p.is_file()] + [ROOT / "vercel.json", ROOT / ".vercelignore"]
    files += sorted(ROOT.glob("tests/test_portal*.py"))
    return files


def test_no_em_dash_in_portal_files():
    for path in _text_files():
        text = path.read_text(encoding="utf-8")
        assert EM_DASH not in text and "&" + "mdash;" not in text and "&#" + "8212;" not in text, path.name


def test_no_lint_suppression_comments_in_the_build():
    text = (PORTAL / "build_portal_data.py").read_text(encoding="utf-8")
    assert "noqa" not in text and "BLE001" not in text


def test_readme_has_one_sentence_per_line():
    in_code = False
    for n, line in enumerate((PORTAL / "README.md").read_text(encoding="utf-8").splitlines(), 1):
        if line.startswith("```"):
            in_code = not in_code
            continue
        if in_code or line.startswith(("|", "#")) or not line.strip():
            continue
        plain = re.sub(r"`[^`]*`", "x", re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line))
        sentences = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9*(\[])", plain.strip())
        assert len(sentences) == 1, f"README.md line {n} holds {len(sentences)} sentences: {line[:80]}"


def test_page_text_states_the_population_reference_not_controls(index_html, app_js):
    # gnomAD is the population reference that gives the expected number of carriers; it is not a control group (the manuscript says so)
    pattern = re.compile(r"gnomAD[^.\n]{0,60}\bcontrols?\b|\bcontrols?\b[^.\n]{0,30}gnomAD", re.IGNORECASE)
    for name, text in (("index.html", index_html), ("app.js", app_js)):
        assert not pattern.search(text), name


def test_page_text_calls_the_gene_set_dominant_genes(index_html, app_js):
    # the manuscript calls the rule-defined set "dominant genes"; "primary" stays for the primary classification and the primary analysis
    for name, text in (("index.html", index_html), ("app.js", app_js)):
        assert not re.search(r"\bprimary (?:dominant )?genes?\b", text, re.IGNORECASE), name


# ---------- static accessibility and structure of index.html ----------
class _Dom(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.elements: list[tuple[str, dict[str, str | None]]] = []
        self._in_label = 0

    def handle_starttag(self, tag, attrs):
        if tag == "label":
            self._in_label += 1
        attrs = dict(attrs)
        if self._in_label:
            attrs["_in_label"] = "1"
        self.elements.append((tag, attrs))

    def handle_endtag(self, tag):
        if tag == "label":
            self._in_label -= 1


@pytest.fixture(scope="module")
def dom(index_html):
    parser = _Dom()
    parser.feed(index_html)
    return parser.elements


def test_ids_of_index_html_are_unique(dom):
    ids = [a["id"] for _t, a in dom if a.get("id")]
    assert len(ids) == len(set(ids)), sorted({i for i in ids if ids.count(i) > 1})


def test_every_form_control_has_an_accessible_name(dom, index_html):
    labelled = set(re.findall(r'<label[^>]*\sfor="([^"]+)"', index_html))
    for tag, a in dom:
        if tag in ("input", "select", "textarea") and a.get("type") != "hidden":
            named = a.get("aria-label") or a.get("aria-labelledby") or a.get("id") in labelled or a.get("_in_label")
            assert named, f"{tag}#{a.get('id')} has no label"
    for tag, a in dom:
        if tag == "input" and a.get("type") == "checkbox":
            assert a.get("id"), "a checkbox without id"


def test_toggles_expose_their_state_and_the_drawer_is_a_closed_dialog(dom):
    by_id = {a["id"]: a for _t, a in dom if a.get("id")}
    for toggle in ("scope-panel-btn", "scope-exome-btn", "btn-viz-cancers", "btn-viz-heatmap"):
        assert by_id[toggle].get("aria-pressed") in ("true", "false"), toggle
    drawer = by_id["detail-drawer"]
    assert drawer.get("role") == "dialog" and drawer.get("aria-modal") == "true" and drawer.get("aria-labelledby") == "drawer-title"
    assert "inert" in drawer and drawer.get("aria-hidden") == "true", "the closed drawer must be inert and hidden"
    assert by_id["calc-out"].get("aria-live") == "polite"
    assert by_id["toast"].get("role") == "status"
    assert all(a.get("type") == "button" for t, a in dom if t == "button"), "a button without type=button"
    assert any(t == "html" and a.get("lang") == "en" for t, a in dom)


def test_ids_that_app_js_uses_exist(app_js, index_html):
    static = set(re.findall(r'\sid="([A-Za-z0-9_-]+)"', index_html))
    dynamic = set(re.findall(r'\sid="([A-Za-z0-9_-]+)"', app_js))
    used = set(re.findall(r'\$\("([A-Za-z0-9_-]+)"\)', app_js)) | set(re.findall(r'getElementById\("([A-Za-z0-9_-]+)"\)', app_js))
    assert not used - static - dynamic, sorted(used - static - dynamic)
    # an id of the page that nothing refers to is dead markup: it has to appear in app.js (also as an argument), in a label or in the style sheet
    named_in_js = {i for i in static if re.search(r'["\'`]' + re.escape(i) + r'["\'`]', app_js)}
    related = set(re.findall(r'(?:for|aria-labelledby|aria-describedby)="([A-Za-z0-9_-]+)"', index_html + app_js))
    css = (PORTAL / "styles.css").read_text(encoding="utf-8")
    styled = {i for i in static if "#" + i in css}
    prefixes = tuple(re.findall(r'"([a-z]+-)" \+', app_js))  # ids that app.js builds, such as "tab-" + name
    built = {i for i in static if i.startswith(prefixes)} if prefixes else set()
    unread = static - used - named_in_js - related - styled - built
    assert not unread, f"ids that nothing uses: {sorted(unread)}"


def test_every_css_class_used_by_the_page_has_a_rule(app_js, index_html):
    css = re.sub(r"/\*.*?\*/", "", (PORTAL / "styles.css").read_text(encoding="utf-8"), flags=re.S)
    defined = set(re.findall(r"\.([a-zA-Z][a-zA-Z0-9_-]*)", css))
    used: set[str] = set()
    for text in (index_html, app_js):
        for m in re.finditer(r'class="([^"]*)"', text):
            used.update(c for c in re.sub(r"\$\{[^}]*\}", " ", m.group(1)).split() if re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_-]*", c))
    for m in re.finditer(r"classList\.(?:add|remove)\(([^)]*)\)", app_js):
        used.update(re.findall(r'"([a-zA-Z][a-zA-Z0-9_-]*)"', m.group(1)))
    used.update(re.findall(r'classList\.toggle\(\s*"([a-zA-Z][a-zA-Z0-9_-]*)"', app_js))
    hooks = {"tab-btn"}  # selected only by script, but styled as well
    assert not used - defined - hooks, f"classes without a rule: {sorted(used - defined - hooks)}"


# ---------- colour contrast of the style sheet ----------
def _theme_vars(css: str, selector: str) -> dict[str, str]:
    start = css.index(selector + " {")
    block = css[start: css.index("}", start)]
    return dict(re.findall(r"--([a-z0-9-]+):\s*([^;]+);", block))


def _rgba(value: str) -> tuple[float, float, float, float]:
    value = value.strip()
    if value.startswith("#"):
        h = value[1:]
        h = "".join(c * 2 for c in h) if len(h) == 3 else h
        return (*(int(h[i: i + 2], 16) for i in (0, 2, 4)), 1.0)
    parts = [float(p) for p in re.match(r"rgba?\(([^)]*)\)", value).group(1).split(",")]
    return (parts[0], parts[1], parts[2], parts[3] if len(parts) > 3 else 1.0)


def _over(fg: tuple, bg: tuple) -> tuple:
    a = fg[3]
    return tuple(fg[i] * a + bg[i] * (1 - a) for i in range(3)) + (1.0,)


def _luminance(c: tuple) -> float:
    def channel(v: float) -> float:
        v /= 255
        return v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4

    return 0.2126 * channel(c[0]) + 0.7152 * channel(c[1]) + 0.0722 * channel(c[2])


def _ratio(a: tuple, b: tuple) -> float:
    la, lb = sorted((_luminance(a), _luminance(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


@pytest.mark.parametrize("theme", ["dark", "light"])
def test_text_colours_reach_4_5_to_1_and_control_borders_3_to_1(theme, app_js):
    css = (PORTAL / "styles.css").read_text(encoding="utf-8")
    v = _theme_vars(css, f'[data-theme="{theme}"]') if theme == "light" else _theme_vars(css, ':root,\n[data-theme="dark"]')
    col = {name: _rgba(value) for name, value in v.items() if not name.endswith("grad") and not name.startswith("shadow")}
    surfaces = ["bg", "bg-elev", "surface", "surface-2"]
    hover_row = _over(col["accent-soft"], col["bg-elev"])
    problems = []

    def check(label: str, fg: tuple, bg: tuple, minimum: float = 4.5):
        r = _ratio(_over(fg, bg), bg)
        if r < minimum:
            problems.append(f"{label}: {r:.2f}")

    for fg in ("text", "text-2", "muted", "accent", "emerald", "amber", "rose", "violet", "teal"):
        for bg in surfaces:
            check(f"{fg} on {bg}", col[fg], col[bg])
    for fg in ("text", "text-2", "muted"):
        check(f"{fg} on surface-3", col[fg], col["surface-3"])
    for badge, fg in (("rose", "rose"), ("amber", "amber"), ("emerald", "emerald"), ("violet", "violet"), ("accent", "accent")):
        for base in (col["bg-elev"], col["surface"], col["surface-2"], hover_row):
            check(f"badge {badge}", col[fg], _over(col[f"{badge}-soft"], base))
    check("text on a hovered row", col["text"], hover_row)
    check("text-2 on a hovered row", col["text-2"], hover_row)
    check("white on a primary button", (255, 255, 255, 1.0), col["accent-strong"])
    check("white on a hovered primary button", (255, 255, 255, 1.0), col["accent-strong-hover"])
    for header_stop in re.findall(r"#[0-9a-fA-F]{6}", v["header-grad"]):
        for fg in ("text", "muted", "accent"):
            check(f"{fg} on the header", col[fg], _rgba(header_stop))
    for bg in ("surface-2", "surface"):
        check(f"control border on {bg}", col["control-border"], col[bg], 3.0)
    # the shade of the carrier matrix stops at HEATMAP_ALPHA_MAX so that the number inside stays readable
    alpha = float(re.search(r"HEATMAP_ALPHA_MAX = ([0-9.]+)", app_js).group(1))
    check("matrix cell number", col["text"], _over((79, 156, 249, alpha), col["bg-elev"]))
    assert not problems, problems


def test_both_themes_define_the_same_variables():
    css = (PORTAL / "styles.css").read_text(encoding="utf-8")
    assert set(_theme_vars(css, ':root,\n[data-theme="dark"]')) == set(_theme_vars(css, '[data-theme="light"]'))


def test_drawer_is_hidden_while_closed_and_motion_can_be_reduced():
    css = (PORTAL / "styles.css").read_text(encoding="utf-8")
    drawer = css[css.index(".drawer {"): css.index(".drawer.open")]
    assert "visibility: hidden" in drawer
    assert "prefers-reduced-motion: reduce" in css and ":focus-visible" in css


# ---------- the build script ----------
def test_bundles_and_page_are_current(build_mod, bundle):
    """Rebuilds in memory from results/ and compares with the committed files, so a change of results/ cannot leave a stale portal."""
    fresh_bundle, fresh_exome, fresh_stats = build_mod.build()
    payload = json.dumps(fresh_bundle, separators=(",", ":"), allow_nan=False)
    assert payload == (PORTAL / "data/atlas_bundle.json").read_text(encoding="utf-8"), "portal/data/atlas_bundle.json is stale: run portal/build_portal_data.py"
    exome_json = json.dumps(fresh_exome, separators=(",", ":"), allow_nan=False)
    on_disk = gzip.decompress((PORTAL / "data/exome_loh_atlas.json.gz").read_bytes()).decode("utf-8")
    assert exome_json == on_disk, "portal/data/exome_loh_atlas.json.gz is stale: run portal/build_portal_data.py"
    page, _n = build_mod.render_static_stats((PORTAL / "index.html").read_text(encoding="utf-8"), fresh_stats, (PORTAL / "app.js").read_text(encoding="utf-8"))
    assert page == (PORTAL / "index.html").read_text(encoding="utf-8"), "portal/index.html holds stale statistics: run portal/build_portal_data.py"


STATS = {"a": "1", "b": "2"}
APP = 'S("a") S("b")'


def test_build_refuses_an_unknown_unused_or_nested_statistic(build_mod):
    page = '<p data-stat-text="{a} and {b}"></p>'
    assert build_mod.render_static_stats(page, STATS, "")[0] == '<p data-stat-text="{a} and {b}">1 and 2</p>'
    with pytest.raises(SystemExit, match="does not define"):
        build_mod.render_static_stats('<p data-stat-text="{a} {zzz}"></p>', STATS, APP)
    with pytest.raises(SystemExit, match="shown nowhere"):
        build_mod.render_static_stats('<p data-stat-text="{a}"></p>', STATS, "")
    with pytest.raises(SystemExit, match="only text"):
        build_mod.render_static_stats('<p data-stat-text="{a} {b}"><b>x</b></p>', STATS, "")
    with pytest.raises(SystemExit, match="app.js"):
        build_mod.render_static_stats('<p data-stat-text="{a} {b}"></p>', STATS, 'S("c")')


def test_build_privacy_check_refuses_barcodes_per_case_fields_and_rare_variant_flags(build_mod):
    fake = "-".join(["TCGA", "AA", "A0AA"])  # assembled here so that no file of the repository holds a barcode-shaped string
    variant = {"variant_id_grch38": "chr1:1:A:C", "carriers_bin": "3-4"}
    ok = {"variants": [variant]}
    build_mod.check_privacy(ok, "{}", "{}")
    with pytest.raises(SystemExit, match="barcode"):
        build_mod.check_privacy(ok, '{"x":"' + fake + '"}', "{}")
    with pytest.raises(SystemExit, match="barcode"):
        build_mod.check_privacy(ok, "{}", '{"x":"' + fake + '"}')
    with pytest.raises(SystemExit, match="per-case"):
        build_mod.check_privacy({"variants": [{**variant, "patient_id": "x"}]}, "{}", "{}")
    with pytest.raises(SystemExit, match="per-case"):
        build_mod.check_privacy({"variants": [{**variant, "carriers_exact": 2}]}, "{}", "{}")
    with pytest.raises(SystemExit, match="carrier bin"):
        build_mod.check_privacy({"variants": [{**variant, "carriers_bin": "2"}]}, "{}", "{}")
    with pytest.raises(SystemExit, match="tumor evidence"):
        build_mod.check_privacy({"variants": [{**variant, "carriers_bin": "1-2", "E_loh": True}]}, "{}", "{}")


def test_build_helpers(build_mod, tmp_path):
    assert [build_mod.bin_of(x) for x in (0.0, 0.0999, 0.1, 0.2, 0.3999, 0.4, 0.6, 1.0)] == ["<10%", "<10%", "10-20%", "20-40%", "20-40%", "40-60%", ">60%", ">60%"]
    assert build_mod.round_value("any_loh_rate", 0.123456) == 0.1235
    assert build_mod.round_value("fdr", 1.234567e-9) == 1.23e-9
    assert build_mod.round_value("gnomad_max_af", 0.000123456) == 0.000123
    assert build_mod.round_value("x", 0.0) == 0.0
    with pytest.raises(SystemExit, match="rounding underflow"):
        build_mod.round_value("any_loh_rate", 1e-9)
    frame = pd.DataFrame({"count": [43.0, None], "rate": [0.12345, float("nan")], "text": ["a", ""]})
    assert build_mod.df_to_records(frame, drop_empty=True) == [{"count": 43, "rate": 0.1235, "text": "a"}, {}]
    assert build_mod.df_to_records(frame) == [{"count": 43, "rate": 0.1235, "text": "a"}, {"count": None, "rate": None, "text": ""}]
    assert isinstance(build_mod.df_to_records(frame, drop_empty=True)[0]["count"], int)
    path = tmp_path / "summary.json"
    path.write_text('{"a": 1, "b": null}')
    assert build_mod.read_json(path, ["a"])["a"] == 1
    with pytest.raises(SystemExit):
        build_mod.read_json(path, ["b"])
    with pytest.raises(SystemExit):
        build_mod.read_json(path, ["missing"])
