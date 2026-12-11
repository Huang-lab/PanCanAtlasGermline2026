/* PanCanGermline 2026 Interactive Web Atlas & Tumor-Evidence Calculator
 * Zero external runtime dependencies; strictly aggregate and de-identified data.
 *
 * Every number that comes from the analysis is read from the data bundle (data/atlas_bundle.json): the point weights and
 * likelihood ratios of the calculator (meta.calculator), the headline statistics (meta.stats) and all tables.
 * What this file keeps are the rules of the scoring scheme itself (which findings combine how); the weights come from the bundle.
 */
(function () {
  "use strict";

  // Fields of data/atlas_bundle.json that this file reads. portal/build_portal_data.py ships exactly these fields for the
  // aggregate tables (the gene table and the variant catalog keep every column because the TSV downloads write them) and stops
  // when one is missing; tests/test_portal.py records every read of this file and compares it with this list.
  const BUNDLE_CONTRACT = /* bundle-contract:begin */ {
    "meta": ["stats", "calculator", "cancers", "cancer_names", "hr_core_genes", "mmr_genes", "epi_genes", "exome_loh_atlas", "schemas"],
    "top": ["gene_loci", "loh_wgd_lookup"],
    "schemas": ["data_s1_columns", "data_s2_columns", "data_s3_columns", "gene_columns", "loh_lookup_cell"],
    "calculator": ["bins", "bin_edges", "points", "scheme", "thresholds", "lr", "lr_pooled", "lr_tcga_segment", "criteria", "min_tumors"],
    "exome_loh_atlas": ["exome_genes_covered"],
    "blocks": {
      "cancer_burden": ["cancer", "cancer_name", "n_cases", "n_carriers", "freq", "ci_lo", "ci_hi", "expected_gnomad", "excess_calibrated_per_100"],
      "genes": ["gene", "primary_v2", "moi_class_v2", "mechanism_v2", "allele_rule", "basis_v2", "clingen_cancer_dominant", "clingen_cancer_recessive",
        "in_acmg_sf", "in_2018_panel", "tcga_carriers", "gnomad_exp", "burden_rr", "burden_fdr", "tcga_loh_n", "loh_obs", "loh_fold", "loh_wgd_fold",
        "loh_fdr", "del_loh_n", "cn_loh_n", "amp_loh_n", "carriers_dual", "biallelic_obs", "biallelic_fold", "biallelic_fdr", "rna_carriers",
        "rna_cn_adj_sd", "rna_fdr", "rppa_carriers", "rppa_cn_adj_sd", "rppa_fdr", "cptac_n", "cptac_ms_z", "cptac_fdr", "msk_carriers",
        "msk_loss_wt_fold", "msk_loss_wt_fdr"],
      "gene_cancer_cells": ["gene", "cancer", "n_cases", "carriers", "expected_gnomad", "carrier_freq", "fdr_tcga", "fdr_gnomad", "carriers_dual",
        "biallelic_obs", "biallelic_fold", "biallelic_fdr"],
      "lineage_second_hits_fdr10": ["gene", "cancer", "carriers_dual", "biallelic_obs", "biallelic_fold", "biallelic_fdr"],
      "variants": ["gene", "tier", "tier_basis", "primary_dominant_set", "moi_class", "consequence", "hgvsc", "hgvsp", "hgvsp_one_letter", "transcript",
        "variant_id_grch37", "variant_id_grch38", "acmg", "acmg_criteria", "clinvar_sig", "clinvar_review", "gnomad_max_af", "revel", "spliceai_max",
        "carriers_bin", "in_2018_catalog", "class_2018", "E_freq", "E_loh", "E_expr", "E_som", "n_evidence", "alphamissense_score",
        "alphamissense_pp3_bp4_pts", "mave_call", "mave_damage_z", "mave_ps3_bs3_pts", "svc_v4_points_vcep_am_mave", "svc_v4_subtier",
        "alphafold_burial_class", "alphafold_contacts_10A", "alphafold_plddt", "mane_nmd_class"],
      "vus_subtiers": ["svc_v4_subtier", "unique_variants", "median_am_score", "loh_fold"],
      "symmetric_tracks": ["track", "primary_carriers_obs", "primary_carriers_exp", "calibrated_excess_per_100", "loh_fold"],
      "engine_benchmark": ["consequence", "track", "sensitivity", "tp", "clinvar_plp", "fpr_blb", "fp_blb", "clinvar_blb", "precision_vs_blb"],
      "acmg_v4_criteria": ["criterion", "scope", "lr_pos", "ci_lo", "ci_hi", "acmg_v4_if_present", "acmg_v4_if_absent"],
      "acmg_v4_validation": ["benchmark", "n_pos", "n_neg", "lr_ge2pts", "mh_gene_lr_ge2pts", "mh2_lo", "mh2_hi", "auc"],
      "msk_lr_replication": ["metric", "stratum", "lr", "ci_lo", "ci_hi", "plp_rate", "ctrl_rate"],
      "msk_lineage_replication": ["discovery", "msk_carriers", "loss_wt_n", "loss_wt_rate", "loss_wt_fold", "p_loss_wt"],
      "signature_mechanisms": ["test", "signature", "carriers", "mean_raw", "beta_z", "fdr_mwu"],
      "mave_assays": ["gene", "role", "n_assay_variants", "oddspath_pathogenic", "ps3_points", "bs3_points"]
    }
  } /* bundle-contract:end */;

  let ATLAS = null;
  let EXOME = null;
  let EXOME_MAP = null;
  let EXOME_LOADING = null;
  let CELL = null; // field name -> index in a cell of meta.schemas.loh_lookup_cell (panel LOH lookup)
  let XCELL = null; // field name -> index in a cell of the exome atlas (EXOME.cell_fields)

  // O(1) lookup indexes populated once when ATLAS loads
  const INDEX = {
    geneBySym: new Map(),
    gcByGene: new Map(),
    varsByGene: new Map(),
    cancerIdx: new Map(),
    hrSet: new Set(),
    mmrSet: new Set(),
    epiSet: new Set(),
  };

  const TABS = ["calc", "genes", "variants", "exome", "benchmarks"];

  // Gene x cancer carrier matrix: which genes are listed and how the cells are shaded
  const HEATMAP_MIN_CARRIERS = 8; // dominant genes with at least this many carrier patients (or a significant carrier excess) are listed
  const HEATMAP_FULL_SCALE_FREQ = 0.1; // carrier frequency at which the shading is darkest
  // The shade is the opacity of one blue; it stops at 0.6 so that the cell number keeps at least 4.5:1 contrast in both themes
  const HEATMAP_ALPHA_MIN = 0.14;
  const HEATMAP_ALPHA_MAX = 0.6;

  const STATE = {
    tab: "calc",
    calcScope: "panel",
    calcExomeGene: "BARD1",
    calcNotice: "",
    tumorQueue: [],
    geneViz: "cancers",
    geneSort: { key: "tcga_carriers", dir: "desc" },
    secondHitSort: { key: "biallelic_fdr", dir: "asc" },
    varSort: { key: "svc_v4_points_vcep_am_mave", dir: "desc" },
    varPage: 1,
    varPageSize: 50,
    varFiltered: [],
    exomeSelectedGene: "ARID1A",
    exomeSort: { key: "median_loh", dir: "desc" },
    exomePage: 1,
    exomePageSize: 100,
    hashSync: false, // the address bar is only written after the initial hash has been restored
    drawerReturnFocus: null,
  };

  // Plain-English display mappings for internal pipeline identifiers
  const TRACK_LABELS = {
    T1_fastVEP_generic_v2: "1. Primary ACMG Engine (REVEL)",
    T2_fastVEP_AlphaMissense_2025: "2. Engine + Calibrated AlphaMissense",
    T3_ClinGen_VCEP_SVC_v4: "3. ClinGen Cancer VCEP Rules (Points)",
    T4b_ZeroClinVar_VCEP_AM_MAVE: "4a. Updated Track (Zero-ClinVar: No PS1/PM5)",
    T4_VCEP_AlphaMissense_MAVE: "4b. Full Updated Track (VCEP + AlphaMissense + MaveDB)",
    T5_Integrated_2026_VCEP_AM_MAVE_ClinVar: "5. Full Updated Track + ClinVar (≥2★)",
  };

  const TIER_LABELS = {
    "P/LP": "Pathogenic / LP",
    VUS_PRI: "Prioritized VUS",
    "P/LP_offmech": "Off-Mechanism P/LP",
  };

  const TIER_BASIS_LABELS = {
    "clinvar+engine": "Both ClinVar (≥2★) and automated ACMG engine",
    clinvar: "ClinVar (≥2★) pathogenic assertion",
    engine: "Automated ACMG/AMP engine (no ClinVar entry)",
    engine_clinvar_1star: "Automated ACMG engine + ClinVar 1★ assertion",
    engine_clinvar_0star: "Automated ACMG engine + ClinVar 0★ assertion",
    clinvar_1star: "ClinVar 1★ pathogenic assertion (prioritized VUS)",
    engine_vus_strong_item: "ACMG engine VUS with ≥Moderate pathogenic criterion",
  };

  const SIG_LABELS = {
    SBS36_frac: "COSMIC SBS36 (MUTYH BER deficiency %)",
    SBS30_frac: "COSMIC SBS30 (NTHL1 BER deficiency %)",
    SBS3_frac: "COSMIC SBS3 (HR deficiency %)",
    SBS_MMR_frac: "COSMIC MMR Substitution Signatures (%)",
    SBS_POLE_frac: "COSMIC POLE Proofreading Signature (%)",
    SBS_POLE_log: "COSMIC POLE Proofreading Counts (log)",
    SBS1_frac: "COSMIC SBS1 (Clock-like Deamination %)",
    mutyh_ca_frac: "C>A Transversion Fraction",
    cpg_ct_frac: "CpG>TpG Transition Fraction",
    id6_log_count: "ID6 Microhomology Deletions (log count)",
    msi_indel_log_count: "MSI Homopolymer Indels (log count)",
  };

  const MAVE_ROLE_LABELS = {
    primary_sge: "Saturation Genome Editing (Primary SGE)",
    supplement_sge: "Saturation Genome Editing (Supplementary SGE)",
    primary_dms: "Deep Mutational Scan (Primary DMS)",
    primary_interaction_dms: "Protein Interaction Deep Mutational Scan (Primary DMS)",
    primary_dms_clinvar_free: "Deep Mutational Scan (Primary DMS, ClinVar-Free)",
    supplement_dms: "Deep Mutational Scan (Supplementary DMS)",
    abundance_vampseq: "Protein Abundance (VAMP-seq)",
    abundance_dms: "Protein Abundance (DMS)",
  };

  const SUBTIER_CARD_MAP = {
    Upgraded_LP_ge6pts: ["Upgraded LP (≥6 pts)", "LP (6-9)"],
    VUS_Hot_4_to_5pts: ["Hot VUS (4-5 pts)", "VUS_Hot (4-5)"],
    VUS_Warm_2_to_3pts: ["Warm VUS (2-3 pts)", "VUS_Warm (2-3)"],
    VUS_Tepid_0_to_1pts: ["Tepid VUS (0-1 pt)", "VUS_Tepid (0-1)"],
    Downgraded_LB_neg3_to_neg1: ["Downgraded LB (−3 to −1)", "LB (-3 to -1)"],
    Downgraded_B_le_neg4: ["Downgraded B (≤−4 pts)", "B (<=-4)"],
  };

  // Example scenarios (gene, cancer and findings of the calculator). The title of each button states its expected result in index.html.
  const PRESETS = {
    brca1_ov_hrd: { scope: "panel", gene: "BRCA1", cancer: "OV", wgd: "all", conseq: "missense", loh: "seg_loh", hr: "sig", mmr: false, prot: false, epi: false },
    chek2_brca_prot: { scope: "panel", gene: "CHEK2", cancer: "BRCA", wgd: "WGD_0", conseq: "missense", loh: "loss_wt", hr: "na", mmr: false, prot: true, epi: false },
    brca1_epi_gate: { scope: "panel", gene: "BRCA1", cancer: "BRCA", wgd: "all", conseq: "missense", loh: "seg_loh", hr: "both", mmr: false, prot: false, epi: true },
    mlh1_coad_msi: { scope: "panel", gene: "MLH1", cancer: "COAD", wgd: "all", conseq: "missense", loh: "seg_loh", hr: "na", mmr: true, prot: false, epi: false },
    brca2_brca_wt: { scope: "panel", gene: "BRCA2", cancer: "BRCA", wgd: "all", conseq: "missense", loh: "none", hr: "low", mmr: false, prot: false, epi: false },
    tp53_ov_lossmut: { scope: "panel", gene: "TP53", cancer: "OV", wgd: "all", conseq: "missense", loh: "loss_mut", hr: "na", mmr: false, prot: false, epi: false },
  };

  // Calculator defaults (also what "Reset Inputs" restores)
  const CALC_DEFAULTS = { gene: "BRCA1", cancer: "BRCA", wgd: "all", conseq: "missense", loh: "none", hr: "na" };

  // Sequence-ontology terms that count as loss of function (the pattern of analysis/common.py LOF_PATTERN)
  const LOF_CONSEQUENCE = /frameshift_variant|stop_gained|splice_donor_variant|splice_acceptor_variant|start_lost|transcript_ablation/;

  // ---------- Utility Helpers ----------
  const $ = (id) => document.getElementById(id);
  const MISSING = "-";
  const CALC = () => ATLAS.meta.calculator;

  // Headline statistic of the bundle as formatted text (the same strings the build writes into index.html)
  function S(key) {
    const v = ATLAS?.meta?.stats?.[key];
    if (typeof v !== "string") throw new Error(`the bundle has no statistic '${key}'`);
    return v;
  }

  function renderTemplate(tpl) {
    return tpl.replace(/\{([a-z0-9_]+)\}/g, (_m, key) => S(key));
  }

  // Text of every element that carries a template such as data-stat-text="{n_cases} patients"
  function fillStatText() {
    document.querySelectorAll("[data-stat-text]").forEach((el) => {
      el.textContent = renderTemplate(el.dataset.statText);
    });
  }

  function debounce(fn, ms = 80) {
    let timer = null;
    return function (...args) {
      clearTimeout(timer);
      timer = setTimeout(() => fn.apply(this, args), ms);
    };
  }

  function esc(val) {
    if (val === null || val === undefined) return "";
    return String(val)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  const isMissing = (v) => v === null || v === undefined || v === "" || (typeof v === "number" && !Number.isFinite(v));

  function fmt(v, d = 2) {
    if (isMissing(v)) return MISSING;
    return typeof v === "number" ? v.toFixed(d) : esc(v);
  }

  // p-values and FDRs keep three significant digits (the bundle stores them that way); only a stored 0 prints as a bound
  function fmtP(v) {
    if (isMissing(v)) return MISSING;
    const n = Number(v);
    if (!Number.isFinite(n)) return MISSING;
    if (n === 0) return "<1e-300";
    return n < 0.0001 ? n.toExponential(2) : String(Number(n.toPrecision(3)));
  }

  // Allele frequency with three significant digits; only a missing value means "not in gnomAD"
  function fmtAf(v) {
    if (v === null || v === undefined) return "Absent from gnomAD";
    const n = Number(v);
    return n === 0 ? "0" : n.toExponential(2);
  }

  function fmtPct(v, d = 1) {
    if (isMissing(v)) return MISSING;
    return (Number(v) * 100).toFixed(d) + "%";
  }

  function fmtPts(n) {
    const a = Math.abs(n);
    const unit = a === 1 ? "pt" : "pts";
    if (n > 0) return `+${n} ${unit}`;
    if (n < 0) return `−${a} ${unit}`;
    return "0 pt";
  }

  const signed = (n) => (n > 0 ? `+${n}` : n < 0 ? `−${Math.abs(n)}` : "0");

  // Background-LOH stratum of a rate (the cut points come from the bundle)
  function binOfRate(rate) {
    const { bins, bin_edges: edges } = CALC();
    for (let i = 0; i < edges.length; i++) if (rate < edges[i]) return bins[i];
    return bins[bins.length - 1];
  }

  // A rate as a percentage that never lands on the other side of a stratum edge than its stratum label (9.96% is not shown as 10.0%)
  function fmtRate(rate, bin) {
    const one = (rate * 100).toFixed(1);
    return `${binOfRate(Number(one) / 100) === bin ? one : (rate * 100).toFixed(2)}%`;
  }

  function binPoints(bin) {
    const p = CALC().points[bin];
    if (!p) throw new Error(`the bundle has no points for the background-LOH stratum '${bin}'`);
    return p;
  }

  function cleanLabel(s) {
    if (s === null || s === undefined || s === "") return "";
    let out = String(s);
    try {
      out = decodeURIComponent(out);
    } catch (_e) {
      out = out.replace(/%2C/gi, ",").replace(/%3B/gi, ";");
    }
    return out.replace(/_/g, " ");
  }

  function showToast(msg) {
    const el = $("toast");
    if (!el) return;
    el.textContent = msg;
    el.classList.add("show");
    clearTimeout(showToast._t);
    showToast._t = setTimeout(() => el.classList.remove("show"), 2600);
  }

  function downloadTSV(filename, columns, rows) {
    const lines = [columns.join("\t")];
    for (const r of rows) {
      lines.push(
        columns
          .map((c) => {
            const v = r[c];
            return v === null || v === undefined ? "" : String(v).replace(/[\t\r\n]+/g, " ");
          })
          .join("\t")
      );
    }
    const blob = new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
    showToast(`Downloaded ${filename} (${rows.length.toLocaleString()} rows)`);
  }

  function sortRows(rows, sortState, getVal) {
    if (!sortState || !sortState.key) return rows;
    const { key, dir } = sortState;
    const mul = dir === "asc" ? 1 : -1;
    return rows.slice().sort((a, b) => {
      const va = getVal ? getVal(a, key) : a[key];
      const vb = getVal ? getVal(b, key) : b[key];
      const na = va === null || va === undefined || va === "";
      const nb = vb === null || vb === undefined || vb === "";
      if (na && nb) return 0;
      if (na) return 1;
      if (nb) return -1;
      if (typeof va === "number" && typeof vb === "number") return (va - vb) * mul;
      return String(va).localeCompare(String(vb), undefined, { numeric: true, sensitivity: "base" }) * mul;
    });
  }

  // Click and keyboard (Enter / Space) activation for elements that act as buttons
  function onActivate(el, handler) {
    el.addEventListener("click", handler);
    el.addEventListener("keydown", (e) => {
      if (e.key === "Enter" || e.key === " ") {
        e.preventDefault();
        handler(e);
      }
    });
  }

  function renderSortableTable(elId, cols, rows, sortState, onSort, onRowClick) {
    const el = $(elId);
    if (!el) return;
    let html = "<thead><tr>";
    for (const c of cols) {
      const tipAttr = c.tip ? ` title="${esc(c.tip)}"` : "";
      if (c.sortKey) {
        const isSorted = sortState && sortState.key === c.sortKey;
        const cls = ["sortable", c.num ? "num" : "", isSorted ? `sorted-${sortState.dir}` : ""].filter(Boolean).join(" ");
        const arrow = isSorted ? (sortState.dir === "asc" ? "▲" : "▼") : "⇅";
        const aria = isSorted ? (sortState.dir === "asc" ? "ascending" : "descending") : "none";
        html += `<th class="${cls}" data-sort="${esc(c.sortKey)}" tabindex="0" aria-sort="${aria}"${tipAttr}>${c.label}<span class="sort-ind" aria-hidden="true">${arrow}</span></th>`;
      } else {
        html += `<th class="${c.num ? "num" : ""}"${tipAttr}>${c.label}</th>`;
      }
    }
    html += "</tr></thead><tbody>";
    if (!rows.length) {
      html += `<tr><td colspan="${cols.length}" style="text-align:center;padding:1.6rem;color:var(--muted);">No matching records found. Try broadening your search or filter criteria.</td></tr>`;
    } else {
      for (let i = 0; i < rows.length; i++) {
        const r = rows[i];
        html += `<tr class="${onRowClick ? "clickable-row" : ""}" data-idx="${i}"${onRowClick ? ' tabindex="0"' : ""}>`;
        for (const c of cols) {
          const val = c.render ? c.render(r) : !isMissing(r[c.key]) ? esc(r[c.key]) : MISSING;
          html += `<td class="${c.num ? "num" : ""}">${val}</td>`;
        }
        html += "</tr>";
      }
    }
    html += "</tbody>";
    el.innerHTML = html;

    if (onSort) {
      el.querySelectorAll("th.sortable").forEach((th) => {
        onActivate(th, () => {
          const k = th.dataset.sort;
          if (sortState.key === k) {
            sortState.dir = sortState.dir === "asc" ? "desc" : "asc";
          } else {
            sortState.key = k;
            sortState.dir = k === "gene" || k === "cancer" || k.includes("fdr") || k === "p" ? "asc" : "desc";
          }
          onSort();
        });
      });
    }
    if (onRowClick) {
      el.querySelectorAll("tr.clickable-row").forEach((tr) => {
        onActivate(tr, () => {
          const idx = Number(tr.dataset.idx);
          if (rows[idx]) onRowClick(rows[idx]);
        });
      });
    }
  }

  // ---------- Theme ----------
  // localStorage can be blocked (private mode, strict privacy settings); the choice is then kept for this visit only and the page says so
  function storageGet(key) {
    try {
      return window.localStorage.getItem(key);
    } catch (_e) {
      return null;
    }
  }

  function storageSet(key, val) {
    try {
      window.localStorage.setItem(key, val);
      return true;
    } catch (_e) {
      return false;
    }
  }

  function initTheme() {
    const saved = storageGet("pcg2026_theme");
    applyTheme(saved === "light" || saved === "dark" ? saved : "dark");
    $("btn-theme").addEventListener("click", () => {
      const next = document.documentElement.getAttribute("data-theme") === "dark" ? "light" : "dark";
      applyTheme(next);
      if (!storageSet("pcg2026_theme", next)) showToast("Theme changed for this visit only: this browser blocks local storage");
    });
  }

  function applyTheme(theme) {
    document.documentElement.setAttribute("data-theme", theme);
    $("theme-label").textContent = theme === "dark" ? "Light Mode" : "Dark Mode";
  }

  // ---------- Lazy Exome Loader ----------
  const EXOME_CELL_NAMES = ["n_tumors", "any_loh_bp", "del_loh_bp", "cn_loh_bp", "amp_loh_bp", "mean_total_cn_x100", "bin_code"];

  function median(sortedValues) {
    const n = sortedValues.length;
    if (!n) return null;
    const mid = Math.floor(n / 2);
    return n % 2 ? sortedValues[mid] : (sortedValues[mid - 1] + sortedValues[mid]) / 2;
  }

  // The all-gene reference is a separate file; a stale cached copy next to a new bundle must not be used silently
  function validateExome(data) {
    const known = ATLAS.meta.cancers;
    const sameCancers = Array.isArray(data.cancers) && data.cancers.length === known.length && data.cancers.every((c, i) => c === known[i]);
    if (!sameCancers) throw new Error("the all-gene LOH reference lists other cancer types than the atlas bundle (stale cache? reload the page)");
    const expected = ATLAS.meta.exome_loh_atlas.exome_genes_covered;
    if (!Array.isArray(data.genes) || data.genes.length !== expected) {
      throw new Error(`the all-gene LOH reference has ${data.genes?.length} genes but the bundle expects ${expected} (stale cache? reload the page)`);
    }
    const missing = EXOME_CELL_NAMES.filter((n) => !data.cell_fields?.includes(n));
    if (missing.length) throw new Error(`the all-gene LOH reference lacks the cell field(s) ${missing.join(", ")}`);
  }

  function exomeLocus(cell) {
    const bin = CALC().bins[cell[XCELL.bin_code]];
    if (bin === undefined) throw new Error(`the all-gene LOH reference has the unknown stratum code ${cell[XCELL.bin_code]}`);
    return {
      nTum: cell[XCELL.n_tumors],
      anyRate: cell[XCELL.any_loh_bp] / 10000,
      delRate: cell[XCELL.del_loh_bp] / 10000,
      cnRate: cell[XCELL.cn_loh_bp] / 10000,
      ampRate: cell[XCELL.amp_loh_bp] / 10000,
      bgBin: bin,
      meanCn: cell[XCELL.mean_total_cn_x100] / 100,
    };
  }

  async function ensureExomeLoaded() {
    if (EXOME) return EXOME;
    if (EXOME_LOADING) return EXOME_LOADING;
    const banner = $("exome-loading-banner");
    const status = $("exome-calc-status");
    if (banner) {
      banner.style.display = "flex";
      banner.textContent = `Loading the compressed ${S("n_exome_genes")}-gene LOH reference...`;
    }
    if (status) status.textContent = "Loading...";

    EXOME_LOADING = (async () => {
      const res = await fetch("data/exome_loh_atlas.json.gz");
      if (!res.ok) throw new Error(`HTTP ${res.status} for data/exome_loh_atlas.json.gz`);
      const buf = await res.arrayBuffer();
      const bytes = new Uint8Array(buf);
      const gzipped = bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b;
      let text;
      if (gzipped) {
        if (typeof DecompressionStream === "undefined") {
          throw new Error("this browser cannot decompress gzip data (DecompressionStream is missing); use a current Chrome, Edge, Firefox or Safari");
        }
        text = await new Response(new Blob([buf]).stream().pipeThrough(new DecompressionStream("gzip"))).text();
      } else {
        text = new TextDecoder("utf-8").decode(buf); // the server already removed the gzip layer
      }
      const data = JSON.parse(text);
      validateExome(data);
      XCELL = Object.fromEntries(data.cell_fields.map((name, i) => [name, i]));

      const map = new Map();
      const chromSet = new Set();
      data.rows = data.genes.map(([gene, chrom, mid, cells]) => {
        const rates = [];
        for (const cell of cells) if (cell) rates.push(cell[XCELL.any_loh_bp]);
        if (!rates.length) throw new Error(`the all-gene LOH reference has no estimate for ${gene}`);
        rates.sort((a, b) => a - b);
        const row = { gene, chrom, mid, cells, medianBp: median(rates), nCancers: rates.length };
        map.set(gene.toUpperCase(), row);
        chromSet.add(chrom);
        return row;
      });
      EXOME = data;
      EXOME_MAP = map;

      const chromSel = $("ex-chrom");
      if (chromSel && chromSel.options.length <= 1) {
        const chroms = Array.from(chromSet).sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
        chromSel.innerHTML =
          `<option value="all">All Chromosomes (${chroms.length})</option>` +
          chroms.map((c) => `<option value="${esc(c)}">Chromosome ${esc(c)}</option>`).join("");
      }
      const canSel = $("ex-cancer");
      if (canSel && canSel.options.length <= 1) {
        canSel.innerHTML =
          `<option value="pan">Median LOH Across the Cancers With Data</option>` +
          EXOME.cancers.map((c) => `<option value="${esc(c)}">${esc(c)} - ${esc(ATLAS.meta.cancer_names[c] || c)}</option>`).join("");
      }
      populateExomeDatalist("");
      if (banner) banner.style.display = "none";
      if (status) status.textContent = `${EXOME.genes.length.toLocaleString()} genes loaded`;
      return EXOME;
    })().catch((err) => {
      EXOME_LOADING = null;
      if (banner) {
        banner.style.display = "flex";
        banner.innerHTML = `<span style="color:var(--rose)">Could not load the all-gene LOH reference: ${esc(err.message)}. Switch tabs to try again.</span>`;
      }
      if (status) status.textContent = "Unavailable";
      throw err;
    });
    return EXOME_LOADING;
  }

  function populateExomeDatalist(query) {
    if (!EXOME) return;
    const dl = $("exome-gene-datalist");
    if (!dl) return;
    const q = (query || "").trim().toUpperCase();
    const matches = [];
    for (const row of EXOME.rows) {
      if (!q || row.gene.toUpperCase().startsWith(q)) {
        matches.push(row.gene);
        if (matches.length >= 60) break;
      }
    }
    dl.innerHTML = matches.map((g) => `<option value="${esc(g)}"></option>`).join("");
  }

  // ---------- Tab Navigation & URL Permalinks ----------
  function switchTab(tab, skipHash) {
    if (!TABS.includes(tab)) tab = "calc";
    STATE.tab = tab;
    document.querySelectorAll(".tab-btn").forEach((b) => {
      const on = b.dataset.tab === tab;
      b.classList.toggle("active", on);
      if (on) b.setAttribute("aria-current", "page");
      else b.removeAttribute("aria-current");
    });
    document.querySelectorAll(".panel").forEach((p) => p.classList.toggle("active", p.id === "tab-" + tab));
    let pending;
    if (tab === "exome") {
      pending = ensureExomeLoaded()
        .then(renderExomeTab)
        .catch((err) => showToast(`All-gene LOH reference unavailable: ${err.message}`));
    } else if (tab === "genes") {
      renderGenesViz();
    } else if (tab === "benchmarks") {
      renderBenchmarkCharts();
    }
    if (!skipHash) syncUrlHash();
    return pending;
  }

  // Parameters of the current view, as "#tab?key=value&..." (only values that differ from the defaults)
  function buildPermalinkHash() {
    const params = new URLSearchParams();
    const put = (key, value, dflt) => {
      if (value !== "" && value !== dflt) params.set(key, value);
    };
    if (STATE.tab === "calc") {
      const exome = STATE.calcScope === "exome";
      if (exome) params.set("scope", "exome");
      const gene = exome ? $("c-exome-input").value.trim().toUpperCase() || STATE.calcExomeGene : $("c-gene").value;
      if (gene) params.set("gene", gene);
      params.set("cancer", $("c-cancer").value);
      if (!exome) put("wgd", $("c-wgd").value, "all");
      put("conseq", $("c-conseq").value, "missense");
      put("loh", $("c-loh").value, "none");
      put("hr", $("c-hr").value, "na");
      if ($("c-mmrsig").checked) params.set("mmr", "1");
      if ($("c-prot").checked) params.set("prot", "1");
      if ($("c-epi").checked) params.set("epi", "1");
    } else if (STATE.tab === "genes") {
      put("q", $("g-search").value.trim(), "");
      put("f", $("g-filter").value, "all");
      put("viz", STATE.geneViz, "cancers");
    } else if (STATE.tab === "variants") {
      put("q", $("v-search").value.trim(), "");
      put("tier", $("v-tier").value, "all");
      put("set", $("v-set").value, "all");
      put("svc", $("v-svcv4").value, "all");
      put("extra", $("v-extra").value, "all");
    } else if (STATE.tab === "exome") {
      put("gene", STATE.exomeSelectedGene || "", "");
      put("q", $("ex-search").value.trim(), "");
    }
    const qs = params.toString();
    return `#${STATE.tab}${qs ? "?" + qs : ""}`;
  }

  function syncUrlHash() {
    if (!ATLAS || !STATE.hashSync) return;
    try {
      history.replaceState(null, "", buildPermalinkHash());
    } catch (_e) {
      /* some embedded or sandboxed pages refuse to change the address; the link then stays as it is */
    }
  }

  // Select an option by value; a value that is not one of the options is ignored
  function setSelectValue(id, value) {
    const sel = $(id);
    if (typeof value !== "string" || !Array.from(sel.options).some((o) => o.value === value)) return false;
    sel.value = value;
    return true;
  }

  function resetCalcInputs() {
    $("c-gene").value = CALC_DEFAULTS.gene;
    $("c-cancer").value = CALC_DEFAULTS.cancer;
    $("c-wgd").value = CALC_DEFAULTS.wgd;
    $("c-conseq").value = CALC_DEFAULTS.conseq;
    $("c-loh").value = CALC_DEFAULTS.loh;
    $("c-hr").value = CALC_DEFAULTS.hr;
    ["c-mmrsig", "c-prot", "c-epi"].forEach((id) => ($(id).checked = false));
    $("c-exome-input").value = "";
  }

  function resetGeneFilters() {
    $("g-search").value = "";
    $("g-filter").value = "all";
    STATE.geneViz = "cancers";
  }

  function resetVariantFilters() {
    $("v-search").value = "";
    ["v-tier", "v-set", "v-svcv4", "v-extra"].forEach((id) => ($(id).value = "all"));
    STATE.varPage = 1;
  }

  // Restore the view named by a location hash. Every value is validated; unknown tabs, genes and option values are ignored.
  // Returns true when the hash named a tab.
  async function applyUrlHash(hash) {
    const raw = String(hash || "").replace(/^#/, "");
    const cut = raw.indexOf("?");
    const tab = cut < 0 ? raw : raw.slice(0, cut);
    if (!TABS.includes(tab)) return false;
    const params = new URLSearchParams(cut < 0 ? "" : raw.slice(cut + 1));

    if (tab === "calc") {
      resetCalcInputs();
      const gene = params.get("gene") || "";
      if (params.get("scope") === "exome") {
        if ((await setCalcScope("exome")) === "exome" && EXOME_MAP.has(gene.toUpperCase())) {
          STATE.calcExomeGene = gene.toUpperCase();
          $("c-exome-input").value = STATE.calcExomeGene;
        }
      } else {
        await setCalcScope("panel");
        if (Object.hasOwn(ATLAS.loh_wgd_lookup, gene)) $("c-gene").value = gene;
        setSelectValue("c-wgd", params.get("wgd"));
      }
      setSelectValue("c-cancer", params.get("cancer"));
      setSelectValue("c-conseq", params.get("conseq"));
      setSelectValue("c-loh", params.get("loh"));
      setSelectValue("c-hr", params.get("hr"));
      $("c-mmrsig").checked = params.get("mmr") === "1";
      $("c-prot").checked = params.get("prot") === "1";
      $("c-epi").checked = params.get("epi") === "1";
      updateCalc();
    } else if (tab === "genes") {
      resetGeneFilters();
      $("g-search").value = params.get("q") || "";
      setSelectValue("g-filter", params.get("f"));
      if (params.get("viz") === "heatmap") STATE.geneViz = "heatmap";
      renderGenes();
    } else if (tab === "variants") {
      resetVariantFilters();
      $("v-search").value = params.get("q") || "";
      setSelectValue("v-tier", params.get("tier"));
      setSelectValue("v-set", params.get("set"));
      setSelectValue("v-svcv4", params.get("svc"));
      setSelectValue("v-extra", params.get("extra"));
      renderVariants();
    } else if (tab === "exome") {
      $("ex-search").value = params.get("q") || "";
      if (params.get("gene")) STATE.exomeSelectedGene = params.get("gene").toUpperCase();
      STATE.exomePage = 1;
    }
    await switchTab(tab, true);
    return true;
  }

  // ---------- TAB 1: CALCULATOR ----------
  function applyScopeToggle() {
    const exome = STATE.calcScope === "exome";
    $("scope-panel-btn").classList.toggle("active", !exome);
    $("scope-exome-btn").classList.toggle("active", exome);
    $("scope-panel-btn").setAttribute("aria-pressed", String(!exome));
    $("scope-exome-btn").setAttribute("aria-pressed", String(exome));
    $("wrap-panel-gene").style.display = exome ? "none" : "";
    $("wrap-exome-gene").style.display = exome ? "" : "none";
    $("c-wgd").disabled = exome;
  }

  // Switch between the panel genes and the all-gene reference; returns the scope that is active afterwards
  async function setCalcScope(scope) {
    let effective = scope;
    STATE.calcNotice = "";
    if (scope === "exome") {
      try {
        await ensureExomeLoaded();
      } catch (err) {
        effective = "panel";
        STATE.calcNotice = `The all-gene LOH reference could not be loaded (${err.message}). The panel genes remain available.`;
        showToast("All-gene LOH reference unavailable");
      }
    }
    STATE.calcScope = effective;
    applyScopeToggle();
    if (effective === "exome") {
      $("c-wgd").value = "all";
      if (!$("c-exome-input").value.trim()) $("c-exome-input").value = STATE.calcExomeGene || "BARD1";
    }
    updateCalc();
    return effective;
  }

  function lookupCalcLocus(gene, cancer, wgd) {
    if (STATE.calcScope === "panel") {
      const e = ATLAS.loh_wgd_lookup[gene]?.[cancer]?.[wgd];
      if (!e) return null;
      return {
        nTum: e[CELL.n_tumors],
        anyRate: e[CELL.any_loh_rate],
        delRate: e[CELL.del_loh_rate],
        cnRate: e[CELL.cn_loh_rate],
        ampRate: e[CELL.amp_loh_rate],
        bgBin: e[CELL.loh_bg_bin],
        meanCn: e[CELL.mean_total_cn],
      };
    }
    if (!EXOME_MAP) return null;
    const row = EXOME_MAP.get((gene || "").toUpperCase());
    if (!row) return { missingGene: true };
    const ci = INDEX.cancerIdx.get(cancer);
    const cell = ci !== undefined ? row.cells[ci] : null;
    return cell ? exomeLocus(cell) : null;
  }

  function readCalcInputs() {
    const exome = STATE.calcScope === "exome";
    return {
      gene: exome ? $("c-exome-input").value.trim().toUpperCase() : $("c-gene").value,
      cancer: $("c-cancer").value,
      wgd: exome ? "all" : $("c-wgd").value,
      conseq: $("c-conseq").value,
      loh: $("c-loh").value,
      hr: $("c-hr").value,
      mmr: $("c-mmrsig").checked,
      prot: $("c-prot").checked,
      epi: $("c-epi").checked,
    };
  }

  const lrText = (rec) => `${fmt(rec.lr, 2)} (95% CI ${fmt(rec.ci_lo, 2)}-${fmt(rec.ci_hi, 2)})`;

  // LR of a segment-LOH stratum: the TCGA calibration exists for the two low-background strata, the MSK-IMPACT one for all five
  function segLrText(bin) {
    const C = CALC();
    const tcga = C.lr_tcga_segment[bin];
    return tcga ? `${fmt(tcga.lr, 2)} (TCGA) / ${fmt(C.lr.seg[bin].lr, 2)} (MSK-IMPACT)` : `${fmt(C.lr.seg[bin].lr, 2)} (MSK-IMPACT)`;
  }

  function criterionLrText(key) {
    const c = CALC().criteria[key];
    return c.missense ? `LR = ${fmt(c.all.lr_pos, 2)} overall, ${fmt(c.missense.lr_pos, 2)} missense` : `LR = ${fmt(c.all.lr_pos, 2)}`;
  }

  // The tumor point scheme of analysis/A10c_bayesian_tumor_acmg_v4.py for one carrier tumor. The weights come from the bundle.
  //   LOH or pathway points are not additive: the larger of (locus LOH points) and (core HR or MMR phenotype points) counts
  //   somatic promoter methylation of BRCA1/RAD51C/MLH1 cancels those positive points (it never subtracts)
  //   a core HR carrier tumor without LOH and with the HR phenotype measured low scores the benign-leaning point
  //   missense variants with tumor protein loss score the protein point; the total is clipped to the cap
  function scoreTumor(inp, locus) {
    const C = CALC();
    const bin = locus.bgBin;
    const pw = binPoints(bin);
    const isHR = INDEX.hrSet.has(inp.gene);
    const isMMR = INDEX.mmrSet.has(inp.gene);
    const isEpi = INDEX.epiSet.has(inp.gene);
    const hrGenes = ATLAS.meta.hr_core_genes.join(", ");
    const items = [];
    const add = (text, pts, tone) => items.push({ text, pts, tone });

    // 1. Locus LOH. Loss of the inherited variant copy has LOH at the locus but is shown for information only
    let lohPts = 0;
    let locusLoh = false;
    if (inp.loh === "seg_loh") {
      lohPts = pw.seg;
      locusLoh = true;
      add(`Unphased segment LOH in a <strong>${esc(bin)}</strong> background-LOH cancer (calibrated LR = ${segLrText(bin)})`, fmtPts(lohPts), lohPts > 0 ? "pos" : "neu");
    } else if (inp.loh === "loss_wt") {
      lohPts = pw.wt;
      locusLoh = true;
      add(
        `Allele-specific <strong>loss of the normal copy</strong> (inherited variant retained) in the <strong>${esc(bin)}</strong> background stratum (MSK-IMPACT LR = ${lrText(C.lr.wt[bin])})`,
        fmtPts(lohPts),
        lohPts > 0 ? "pos" : "neu"
      );
    } else if (inp.loh === "loss_mut") {
      lohPts = pw.mut;
      const m = C.lr.mut[bin];
      add(
        `Allele-specific <strong>loss of the inherited variant copy</strong> (normal copy retained) in the <strong>${esc(bin)}</strong> stratum (MSK-IMPACT LR = ${lrText(m)}, ${m.events} of ${m.n} P/LP tumors). Shown for information: the calibrated scheme gives this finding no points and it does not count as locus LOH for the pathway criteria`,
        fmtPts(lohPts),
        "neu"
      );
    }

    // 2. Core HR / MMR phenotype points
    let pathwayPts = 0;
    if (inp.hr === "sig" || inp.hr === "hrd" || inp.hr === "both") {
      if (!isHR) {
        add(
          `HR phenotype not counted for <strong>${esc(inp.gene)}</strong>: calibrated only for the core HR genes (${esc(hrGenes)}); ATM, CHEK2 and NBN do not produce HRD signatures even with LOH`,
          "0 pt",
          "warn"
        );
      } else if (locusLoh) {
        pathwayPts = C.scheme.pathway_pts;
        const which =
          inp.hr === "both"
            ? "HR mutational signature + high HRD score"
            : inp.hr === "sig"
            ? `ID6/SBS3 HR mutational signature (${criterionLrText("hr_loh_sig")})`
            : `HRD genomic scar ≥ ${S("call_hrd_z")} SD (${criterionLrText("hr_loh_hrd")})`;
        add(`Core HR gene with locus LOH + ${which}`, fmtPts(pathwayPts), "pos");
      } else {
        add(
          `Core HR phenotype reported without detected locus LOH: the ${fmtPts(C.scheme.pathway_pts)} joint criterion requires locus LOH (subclonal LOH may be missed)`,
          "0 pt",
          "neu"
        );
      }
    }
    if (inp.mmr) {
      if (!isMMR) {
        add(`MSI-H / MMR signature not counted for <strong>${esc(inp.gene)}</strong>: applies only to canonical mismatch repair genes (${esc(ATLAS.meta.mmr_genes.join(", "))})`, "0 pt", "warn");
      } else {
        pathwayPts = Math.max(pathwayPts, C.scheme.pathway_pts);
        add(`Mismatch repair deficiency phenotype (MSI-H or COSMIC MMR signature; ${criterionLrText("mmr")})`, fmtPts(C.scheme.pathway_pts), "pos");
      }
    }

    let sigOrLohPts = Math.max(pathwayPts, lohPts);
    if (pathwayPts > 0 && lohPts > 0) {
      add(`Non-redundant combination of pathway deficiency and locus LOH (the higher of the two counts, they are not added)`, `max(${signed(pathwayPts)}, ${signed(lohPts)}) = ${signed(sigOrLohPts)}`, "neu");
    }

    // 3. Somatic promoter hypermethylation gate
    if (inp.epi) {
      if (!isEpi) {
        add(`Somatic promoter methylation gate applies only to ${esc(ATLAS.meta.epi_genes.join(", "))}`, "n/a", "warn");
      } else if (sigOrLohPts > 0) {
        add(
          `<strong>Somatic ${esc(inp.gene)} promoter hypermethylation gate</strong>: somatic silencing explains LOH and repair deficiency without the inherited variant, canceling ${fmtPts(sigOrLohPts)} to 0`,
          "Gate → 0 pt",
          "warn"
        );
        sigOrLohPts = 0;
      } else {
        add(`Somatic ${esc(inp.gene)} promoter hypermethylation: no positive LOH or pathway points to cancel (the gate never subtracts a point)`, "0 pt", "neu");
      }
    }

    // 4. Benign-leaning point: a core HR gene, no locus LOH, and an HR phenotype that was measured low
    let negPts = 0;
    if (inp.hr === "low") {
      if (!isHR) {
        add(`HR phenotype measured low is used only for the core HR genes (${esc(hrGenes)}); no point for <strong>${esc(inp.gene)}</strong>`, "0 pt", "warn");
      } else if (inp.loh === "none") {
        negPts = C.scheme.negative_hr_pts;
        add(
          `Core HR carrier tumor with <strong>no locus LOH and a low HR phenotype</strong> (HRD < ${S("call_hrd_low_z")} SD and ID6 < ${S("call_id6_low_z")} SD): wild-type retention argues against pathogenicity (missense LR− = ${fmt(C.criteria.hr_loh_sig.missense.lr_neg, 2)})`,
          fmtPts(negPts),
          "warn"
        );
      } else {
        add(`Low HR phenotype reported, but locus LOH is present: the benign-leaning point requires a tumor without locus LOH`, "0 pt", "neu");
      }
    } else if (isHR && inp.loh === "none" && inp.hr === "na") {
      add(`No locus LOH observed. The HR phenotype was not assessed, so no benign-leaning point is applied (choose "Measured low" to score it)`, "0 pt", "neu");
    }

    // 5. Orthogonal missense protein depletion
    let protPts = 0;
    if (inp.prot) {
      if (inp.conseq === "missense") {
        protPts = C.scheme.protein_pts;
        add(`Reduced tumor protein abundance (copy-number- &amp; purity-adjusted RPPA/MS ≤ −${S("call_rppa_z")} SD; missense LR = ${fmt(C.criteria.rppa.missense.lr_pos, 2)})`, fmtPts(protPts), "pos");
      } else {
        add(`Protein loss (${fmtPts(C.scheme.protein_pts)}) applies only to missense substitutions (truncating variants already receive PVS1 and undergo mRNA decay)`, "0 pt", "warn");
      }
    }

    const [lo, hi] = C.scheme.cap;
    const pts = Math.max(lo, Math.min(hi, sigOrLohPts + negPts + protPts));
    if (!items.length) add(`Both parental copies retained and no further tumor findings entered`, "0 pt", "neu");
    return { ...inp, pts, items, ...locus };
  }

  function acmgLabelForPoints(pts) {
    if (pts >= 4) return ["Strong Pathogenic Tumor Evidence (PP4_Strong)", "var(--emerald)"];
    if (pts >= 2) return ["Moderate Pathogenic Tumor Evidence (PP4_Moderate)", "var(--emerald)"];
    if (pts === 1) return ["Supporting Pathogenic Tumor Evidence (PP4_Supporting)", "var(--accent)"];
    if (pts <= -2) return ["Moderate Benign-Leaning Tumor Evidence (BP5_Moderate)", "var(--amber)"];
    if (pts === -1) return ["Supporting Benign-Leaning Tumor Evidence (BP5_Supporting)", "var(--amber)"];
    return ["Neutral / Uninformative Tumor Evidence (0 points)", "var(--muted)"];
  }

  function clampPoints(sum) {
    const [lo, hi] = CALC().scheme.cap;
    return Math.max(lo, Math.min(hi, sum));
  }

  function updateCalcCardStates(inp) {
    $("row-hr").classList.toggle("disabled", !INDEX.hrSet.has(inp.gene));
    $("card-mmrsig").classList.toggle("disabled", !INDEX.mmrSet.has(inp.gene));
    $("card-prot").classList.toggle("disabled", inp.conseq !== "missense");
    $("card-epi").classList.toggle("disabled", !INDEX.epiSet.has(inp.gene));
  }

  function updateCalc() {
    if (!ATLAS) return;
    const inp = readCalcInputs();
    updateCalcCardStates(inp);
    const locus = lookupCalcLocus(inp.gene, inp.cancer, inp.wgd);
    const out = $("calc-out");
    const notice = STATE.calcNotice ? `<p class="notice-warn">${esc(STATE.calcNotice)}</p>` : "";

    if (locus?.missingGene) {
      out.innerHTML = `${notice}<p style="color:var(--amber);font-weight:650;">Gene symbol "${esc(inp.gene || MISSING)}" was not found in the ${S("n_exome_genes")}-gene LOH reference.</p>
        <p class="sub">Enter a standard HGNC human protein-coding gene symbol (for example <code>BARD1</code>, <code>RAD51B</code>, <code>ARID1A</code>, or <code>CDKN2A</code>).</p>`;
      $("calc-chart-title").textContent = "Enter a valid gene symbol above to view its LOH profile";
      $("calc-loh-chart").innerHTML = "";
      $("calc-gene-quicklinks").innerHTML = "";
      syncUrlHash();
      return;
    }
    if (!locus) {
      out.innerHTML = `${notice}<p style="color:var(--amber);font-weight:650;">No LOH baseline for <strong>${esc(inp.gene)} / ${esc(inp.cancer)} (${esc(inp.wgd)})</strong>: the stratum has fewer than ${CALC().min_tumors} TCGA tumors, or the gene is not covered for this cancer type.</p>
        <p class="sub">Change Tumor Ploidy / Whole-Genome Doubling to <strong>All Tumors (Unknown WGD Status)</strong> to use the full cancer-type baseline, or pick another cancer type.</p>`;
      renderCalcLohChart(inp.gene, inp.cancer, "all");
      syncUrlHash();
      return;
    }

    const res = scoreTumor(inp, locus);
    res.gInfo = INDEX.geneBySym.get(inp.gene) || null;
    const [label, col] = acmgLabelForPoints(res.pts);
    const canName = ATLAS.meta.cancer_names[res.cancer] || res.cancer;
    const delPct = (res.delRate * 100).toFixed(1);
    const cnPct = (res.cnRate * 100).toFixed(1);
    const ampPct = (res.ampRate * 100).toFixed(1);
    const anyPct = fmtRate(res.anyRate, res.bgBin);

    let queueHtml = "";
    if (STATE.tumorQueue.length > 0) {
      const sumCapped = clampPoints(STATE.tumorQueue.reduce((acc, t) => acc + t.pts, 0));
      const [qLbl, qCol] = acmgLabelForPoints(sumCapped);
      const [capLo, capHi] = CALC().scheme.cap;
      queueHtml = `
        <div class="queue-box">
          <div style="display:flex;justify-content:space-between;align-items:center;gap:0.5rem;flex-wrap:wrap;margin-bottom:0.45rem;">
            <strong style="font-size:0.82rem;">Combined Across ${STATE.tumorQueue.length} Independent Carrier Tumor${STATE.tumorQueue.length === 1 ? "" : "s"}:</strong>
            <div style="display:flex;gap:0.4rem;">
              <span class="badge b-acc" style="color:${qCol};font-size:0.78rem;">Total (capped to [${signed(capLo)}, ${signed(capHi)}]): ${esc(fmtPts(sumCapped))} - ${esc(qLbl.split(" (")[0])}</span>
              <button type="button" class="btn btn-sm btn-ghost" id="btn-clear-queue">Clear Queue</button>
            </div>
          </div>
          <div style="display:flex;gap:0.4rem;flex-wrap:wrap;">
            ${STATE.tumorQueue
              .map((t, idx) => `<button type="button" class="pill" title="Click to remove this tumor" data-rm-q="${idx}">Tumor #${idx + 1}: ${esc(t.gene)} in ${esc(t.cancer)} (${esc(fmtPts(t.pts))}) &times;</button>`)
              .join("")}
          </div>
        </div>`;
    }

    const roleDesc = res.gInfo
      ? `${res.gInfo.primary_v2 ? "Dominant Risk Gene" : res.gInfo.moi_class_v2 === "AR" ? "Recessive Gene" : "Other Panel Gene"} (${res.gInfo.mechanism_v2 === "GoF" ? "Gain of Function" : "Loss of Function"})`
      : "Exome-Wide Reference Gene";
    const [capLo, capHi] = CALC().scheme.cap;

    out.innerHTML = `${notice}
      <div class="pts-header">
        <div>
          <div style="font-size:0.75rem;color:var(--muted);text-transform:uppercase;letter-spacing:0.06em;font-weight:700;">
            Calibrated ACMG/AMP Tumor Evidence (${esc(res.gene)} &bull; ${esc(res.cancer)})
          </div>
          <div class="pts-big" style="color:${col}">${signed(res.pts)} ${Math.abs(res.pts) === 1 ? "point" : "points"}</div>
          <div style="font-weight:650;font-size:0.93rem;">${esc(label)}</div>
        </div>
        <button type="button" class="btn btn-sm" id="btn-add-queue" title="Evaluating the same germline variant across 2 or more unrelated patients? Add each tumor here to sum points (capped at ${signed(capLo)} to ${signed(capHi)}).">
          + Add Another Carrier Tumor
        </button>
      </div>

      <div style="margin-top:0.95rem;padding-top:0.85rem;border-top:1px solid var(--border-subtle);">
        <div style="display:flex;justify-content:space-between;align-items:baseline;gap:0.5rem;flex-wrap:wrap;font-size:0.83rem;">
          <span>Baseline LOH in Non-Carrier <strong>${esc(canName)} (${esc(res.cancer)})</strong> Tumors:</span>
          <span><strong style="font-size:0.96rem;">${anyPct}</strong> <span style="color:var(--muted)">(${res.nTum} tumors &bull; Background bin: <strong>${esc(res.bgBin)}</strong>)</span></span>
        </div>
        <div class="bar-bg" title="Deletion LOH ${delPct}% | Copy-Neutral LOH ${cnPct}% | Amplified LOH ${ampPct}%">
          <div class="bar-seg" style="width:${Math.min(100, res.delRate * 100)}%;background:var(--rose)"></div>
          <div class="bar-seg" style="width:${Math.min(100, res.cnRate * 100)}%;background:var(--amber)"></div>
          <div class="bar-seg" style="width:${Math.min(100, res.ampRate * 100)}%;background:var(--violet)"></div>
        </div>
        <div style="display:flex;gap:0.95rem;font-size:0.78rem;color:var(--muted);flex-wrap:wrap;">
          <span><span style="color:var(--rose)">&#9632;</span> Deletion LOH: <strong>${delPct}%</strong></span>
          <span><span style="color:var(--amber)">&#9632;</span> Copy-Neutral LOH: <strong>${cnPct}%</strong></span>
          <span><span style="color:var(--violet)">&#9632;</span> Amplified LOH: <strong>${ampPct}%</strong></span>
          ${isMissing(res.meanCn) ? "" : `<span>Avg Copy Number: <strong>${res.meanCn.toFixed(2)}</strong></span>`}
          <span>Gene Class: <strong>${esc(roleDesc)}</strong></span>
        </div>
      </div>

      <div style="margin-top:0.95rem;padding-top:0.85rem;border-top:1px solid var(--border-subtle);">
        <div style="font-size:0.78rem;font-weight:700;color:var(--muted);text-transform:uppercase;letter-spacing:0.04em;">
          How This Score Was Calculated (Single-Variant Range: ${signed(capLo)} to ${signed(capHi)} Points)
        </div>
        <ul class="evidence-list">
          ${res.items
            .map((it) => {
              const badgeCls = it.tone === "pos" ? "b-ben" : it.tone === "warn" ? "b-hot" : "b-neu";
              return `<li><span>${it.text}</span><span class="badge ${badgeCls}">${esc(it.pts)}</span></li>`;
            })
            .join("")}
        </ul>
      </div>
      ${queueHtml}
    `;

    $("btn-add-queue").addEventListener("click", () => {
      STATE.tumorQueue.push({ gene: res.gene, cancer: res.cancer, pts: res.pts });
      updateCalc();
      showToast(`Added ${res.gene} (${res.cancer}: ${fmtPts(res.pts)}) to multi-tumor sum`);
    });
    if (STATE.tumorQueue.length > 0) {
      $("btn-clear-queue").addEventListener("click", () => {
        STATE.tumorQueue = [];
        updateCalc();
      });
      out.querySelectorAll("[data-rm-q]").forEach((el) => {
        el.addEventListener("click", () => {
          STATE.tumorQueue.splice(Number(el.dataset.rmQ), 1);
          updateCalc();
        });
      });
    }

    const ql = $("calc-gene-quicklinks");
    if (ql) {
      if (res.gInfo) {
        ql.innerHTML = `
          <button type="button" class="btn btn-sm" id="ql-gene-drawer">View ${esc(res.gene)} Gene Summary</button>
          <button type="button" class="btn btn-sm" id="ql-gene-vars">Browse ${esc(res.gene)} Variants</button>
        `;
        $("ql-gene-drawer").addEventListener("click", () => openGeneDrawer(res.gene));
        $("ql-gene-vars").addEventListener("click", () => filterVariantsByGene(res.gene));
      } else {
        ql.innerHTML = "";
      }
    }

    renderCalcLohChart(res.gene, res.cancer, res.wgd);
    syncUrlHash();
  }

  function filterVariantsByGene(gene) {
    resetVariantFilters();
    $("v-search").value = gene;
    renderVariants();
    switchTab("variants");
  }

  function renderCalcLohChart(gene, activeCancer, wgd) {
    const box = $("calc-loh-chart");
    const wgdLbl = wgd === "WGD_0" ? "Diploid Tumors (WGD = 0)" : wgd === "WGD_ge1" ? "Genome-Doubled Tumors (WGD ≥ 1)" : "All Tumors";
    $("calc-chart-title").textContent = `${gene} - Baseline LOH Frequency Across ${S("n_cancers")} Cancer Types (${wgdLbl})`;

    const bars = [];
    for (const c of ATLAS.meta.cancers) {
      const loc = lookupCalcLocus(gene, c, wgd);
      if (loc && !loc.missingGene) bars.push({ cancer: c, ...loc });
    }
    if (!bars.length) {
      box.innerHTML = `<p class="sub">No cancer strata available for ${esc(gene)}.</p>`;
      return;
    }
    bars.sort((a, b) => b.anyRate - a.anyRate);
    box.innerHTML = buildStackedLohSvg(bars, activeCancer);
    box.querySelectorAll("[data-cancer]").forEach((g) => {
      onActivate(g, () => {
        $("c-cancer").value = g.dataset.cancer;
        updateCalc();
      });
    });
  }

  function buildStackedLohSvg(bars, activeCancer) {
    const C = CALC();
    const W = 1060, H = 225, padL = 44, padR = 16, padT = 18, padB = 46;
    const plotW = W - padL - padR, plotH = H - padT - padB;
    const step = plotW / bars.length;
    const bw = Math.max(10, Math.min(22, step * 0.72));
    const yOf = (r) => padT + plotH * (1 - Math.min(1, Math.max(0, r)));
    // Stratum edges at which the points change; the line is labeled with the points of the stratum above it
    const pointEdges = [];
    C.bin_edges.forEach((edge, i) => {
      const below = binPoints(C.bins[i]), above = binPoints(C.bins[i + 1]);
      if (below.seg !== above.seg || below.wt !== above.wt) pointEdges.push({ edge, above });
    });

    let svg = `<svg viewBox="0 0 ${W} ${H}" class="svg-chart" role="img" aria-label="Background LOH stacked bar chart across ${esc(S("n_cancers"))} cancer types">`;
    for (const tick of [0, 0.2, 0.4, 0.6, 0.8, 1.0]) {
      const y = yOf(tick);
      svg += `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${W - padR}" y2="${y.toFixed(1)}" stroke="var(--border)" stroke-width="0.7" opacity="0.55"/>`;
      svg += `<text x="${padL - 6}" y="${(y + 3.5).toFixed(1)}" text-anchor="end" font-size="10" fill="var(--muted)">${Math.round(tick * 100)}%</text>`;
    }
    for (const { edge, above } of pointEdges) {
      const y = yOf(edge);
      svg += `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${W - padR}" y2="${y.toFixed(1)}" stroke="var(--amber)" stroke-dasharray="5,4" stroke-width="1.3"/>`;
      svg += `<text x="${W - padR - 4}" y="${(y - 4).toFixed(1)}" text-anchor="end" font-size="9.5" fill="var(--text-2)" font-weight="600">From ${Math.round(edge * 100)}%: segment LOH ${esc(fmtPts(above.seg))}, normal-copy loss ${esc(fmtPts(above.wt))}</text>`;
    }

    bars.forEach((b, i) => {
      const x = padL + i * step + (step - bw) / 2;
      const isAct = b.cancer === activeCancer;
      const hDel = plotH * b.delRate, hCn = plotH * b.cnRate, hAmp = plotH * b.ampRate;
      const yDel = padT + plotH - hDel, yCn = yDel - hCn, yAmp = yCn - hAmp;
      const canFull = ATLAS.meta.cancer_names[b.cancer] || b.cancer;
      const p = binPoints(b.bgBin);
      const tip = `${b.cancer} (${canFull}): ${fmtRate(b.anyRate, b.bgBin)} total LOH (Deletion ${(b.delRate * 100).toFixed(1)}%, Copy-Neutral ${(b.cnRate * 100).toFixed(1)}%, Amplified ${(b.ampRate * 100).toFixed(1)}%; n=${b.nTum} tumors; background ${b.bgBin}: segment LOH ${fmtPts(p.seg)}, normal-copy loss ${fmtPts(p.wt)})`;

      svg += `<g data-cancer="${esc(b.cancer)}" role="button" tabindex="0" aria-label="${esc(tip)}" style="cursor:pointer"><title>${esc(tip)}</title>`;
      if (isAct) {
        svg += `<rect x="${(x - 2.5).toFixed(1)}" y="${padT}" width="${(bw + 5).toFixed(1)}" height="${plotH}" rx="4" fill="var(--accent-soft)" stroke="var(--accent)" stroke-width="1.4"/>`;
      } else {
        svg += `<rect x="${x.toFixed(1)}" y="${padT}" width="${bw.toFixed(1)}" height="${plotH}" fill="transparent"/>`;
      }
      if (hDel > 0.2) svg += `<rect x="${x.toFixed(1)}" y="${yDel.toFixed(1)}" width="${bw.toFixed(1)}" height="${hDel.toFixed(1)}" fill="var(--rose)" opacity="0.9"/>`;
      if (hCn > 0.2) svg += `<rect x="${x.toFixed(1)}" y="${yCn.toFixed(1)}" width="${bw.toFixed(1)}" height="${hCn.toFixed(1)}" fill="var(--amber)" opacity="0.9"/>`;
      if (hAmp > 0.2) svg += `<rect x="${x.toFixed(1)}" y="${yAmp.toFixed(1)}" width="${bw.toFixed(1)}" height="${hAmp.toFixed(1)}" fill="var(--violet)" opacity="0.92"/>`;

      const lx = x + bw / 2, ly = padT + plotH + 11;
      svg += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" transform="rotate(-48 ${lx.toFixed(1)} ${ly.toFixed(1)})" text-anchor="end" font-size="10" font-weight="${isAct ? "750" : "500"}" fill="${isAct ? "var(--accent)" : "var(--text-2)"}">${esc(b.cancer)}</text>`;
      svg += `</g>`;
    });

    svg += `</svg>`;
    return svg;
  }

  // ---------- TAB 2: HEREDITARY CANCER GENES ----------
  const fmtFold = (v, d = 2) => (isMissing(v) ? MISSING : `${fmt(v, d)}×`);
  const fmtCount = (v) => (isMissing(v) ? MISSING : String(v));
  // Observed over assayed tumors; the pair is blank when fewer tumors than the minimum were assayed for both events
  const fmtRatio = (obs, n) => (isMissing(obs) || isMissing(n) ? MISSING : `${obs}/${n}`);

  function isSpecialMechanismGene(g) {
    if (g.mechanism_v2 === "GoF") return true;
    const rule = g.allele_rule || "";
    return Boolean(rule && rule !== "any pathogenic or likely pathogenic allele");
  }

  function getFilteredGenes() {
    const q = $("g-search").value.trim().toLowerCase();
    const f = $("g-filter").value;
    return ATLAS.genes.filter((g) => {
      if (f === "primary" && !g.primary_v2) return false;
      if (f === "recessive" && g.moi_class_v2 !== "AR") return false;
      if (f === "other" && (g.primary_v2 || g.moi_class_v2 === "AR")) return false;
      if (f === "enriched" && !(g.burden_fdr !== undefined && g.burden_fdr <= 0.05)) return false;
      if (f === "biallelic" && !(g.biallelic_fdr !== undefined && g.biallelic_fdr <= 0.05)) return false;
      if (f === "acmg" && !g.in_acmg_sf) return false;
      if (f === "gof" && !isSpecialMechanismGene(g)) return false;
      if (q) {
        const hay = `${g.gene} ${g.mechanism_v2 || ""} ${g.allele_rule || ""} ${g.clingen_cancer_dominant || ""} ${g.basis_v2 || ""}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });
  }

  function renderGenes() {
    if (!ATLAS) return;
    const filtered = sortRows(getFilteredGenes(), STATE.geneSort);
    $("g-count").textContent = `Showing ${filtered.length} of ${ATLAS.genes.length} panel genes`;

    renderSortableTable(
      "g-table",
      [
        { label: "Gene", sortKey: "gene", tip: "HGNC gene symbol (click row for full multi-omic profile)", render: (r) => `<strong>${esc(r.gene)}</strong>` },
        {
          label: "Gene Group",
          sortKey: "moi_class_v2",
          tip: `Rule-defined inheritance role: Dominant Risk (${S("n_primary_genes")} dominant genes), Recessive Comparison (${S("n_ar_genes")} AR genes), or Other/Excluded (${S("n_other_genes")})`,
          render: (r) =>
            r.primary_v2
              ? '<span class="badge b-plp">Dominant Risk</span>'
              : r.moi_class_v2 === "AR"
              ? '<span class="badge b-neu">Recessive Carrier</span>'
              : '<span class="badge b-pur">Other Panel</span>',
        },
        {
          label: "Mechanism",
          sortKey: "mechanism_v2",
          tip: "How pathogenic variants in this gene predispose to cancer",
          render: (r) => (r.mechanism_v2 === "GoF" ? "Gain of Function" : r.mechanism_v2 === "LoF" ? "Loss of Function" : esc(r.mechanism_v2 || MISSING)),
        },
        { label: "Observed", sortKey: "tcga_carriers", num: true, tip: `Observed TCGA patients carrying a qualifying P/LP variant (out of ${S("n_cases")})`, render: (r) => fmtCount(r.tcga_carriers) },
        { label: "Pop. Expected", sortKey: "gnomad_exp", num: true, tip: "Expected carriers from ancestry-matched gnomAD v4.1 exomes classified by identical rules", render: (r) => fmt(r.gnomad_exp, 1) },
        { label: "Fold Excess", sortKey: "burden_rr", num: true, tip: "Observed TCGA carriers divided by gnomAD v4.1 expected carriers", render: (r) => fmt(r.burden_rr, 2) },
        {
          label: "Excess FDR",
          sortKey: "burden_fdr",
          num: true,
          tip: "Benjamini-Hochberg false discovery rate for carrier excess above gnomAD v4.1",
          render: (r) => (r.burden_fdr !== undefined && r.burden_fdr <= 0.05 ? `<strong style="color:var(--emerald)">${fmtP(r.burden_fdr)}</strong>` : fmtP(r.burden_fdr)),
        },
        { label: "Tumor LOH Fold", sortKey: "loh_fold", num: true, tip: "Observed over expected locus LOH in carrier tumors vs cancer-matched non-carriers", render: (r) => fmtFold(r.loh_fold) },
        {
          label: "2nd-Hit Fold",
          sortKey: "biallelic_fold",
          num: true,
          tip: "Observed over expected biallelic inactivation (LOH or somatic mutation) in carrier tumors; blank when too few carrier tumors were assayed",
          render: (r) =>
            r.biallelic_fdr !== undefined && r.biallelic_fdr <= 0.05
              ? `<strong style="color:var(--accent)">${fmtFold(r.biallelic_fold)}</strong>`
              : fmtFold(r.biallelic_fold),
        },
        { label: "MSK Wild-Type Loss", sortKey: "msk_loss_wt_fold", num: true, tip: `Replication fold-enrichment of wild-type allele loss in ${S("n_msk_patients")} MSK-IMPACT tumors`, render: (r) => fmtFold(r.msk_loss_wt_fold) },
        { label: "RNA Shift (SD)", sortKey: "rna_cn_adj_sd", num: true, tip: "Tumor mRNA difference in carriers vs non-carriers (standard deviations, adjusted for cancer type, copy number, and purity)", render: (r) => fmt(r.rna_cn_adj_sd, 2) },
        { label: "Protein Shift (SD)", sortKey: "rppa_cn_adj_sd", num: true, tip: "Tumor RPPA protein difference in carriers vs non-carriers (standard deviations, adjusted for copy number and purity)", render: (r) => fmt(r.rppa_cn_adj_sd, 2) },
      ],
      filtered,
      STATE.geneSort,
      renderGenes,
      (row) => openGeneDrawer(row.gene)
    );
    syncUrlHash();
  }

  // Smallest multiple of `step` that is at least `value` (an axis maximum that always holds the data)
  const ceilTo = (value, step) => Math.ceil(value / step - 1e-9) * step;

  function setGeneViz(mode) {
    STATE.geneViz = mode;
    renderGenesViz();
    syncUrlHash();
  }

  function renderGenesViz() {
    if (!ATLAS) return;
    const box = $("genes-viz-container");
    for (const [id, mode] of [["btn-viz-cancers", "cancers"], ["btn-viz-heatmap", "heatmap"]]) {
      $(id).classList.toggle("btn-primary", STATE.geneViz === mode);
      $(id).setAttribute("aria-pressed", String(STATE.geneViz === mode));
    }

    if (STATE.geneViz === "cancers") {
      const rows = ATLAS.cancer_burden.filter((r) => r.cancer !== "ALL").slice().sort((a, b) => b.freq - a.freq);
      const W = 1060, H = 240, padL = 46, padR = 16, padT = 18, padB = 48;
      const plotW = W - padL - padR, plotH = H - padT - padB;
      const maxY = ceilTo(Math.max(...rows.map((r) => Math.max(r.ci_hi, r.freq, r.expected_gnomad / r.n_cases))), 0.05);
      const yOf = (v) => padT + plotH * (1 - Math.min(maxY, Math.max(0, v)) / maxY);
      const step = plotW / rows.length;
      const bw = Math.max(10, Math.min(20, step * 0.68));

      let svg = `<div class="chart-box"><svg viewBox="0 0 ${W} ${H}" class="svg-chart" role="img" aria-label="Observed P/LP carrier rate in the dominant genes vs gnomAD v4.1 expectation across ${esc(S("n_cancers"))} cancer types">`;
      for (let tick = 0; tick <= maxY + 1e-9; tick += 0.05) {
        const y = yOf(tick);
        svg += `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${W - padR}" y2="${y.toFixed(1)}" stroke="var(--border)" stroke-width="0.7" opacity="0.55"/>`;
        svg += `<text x="${padL - 6}" y="${(y + 3.5).toFixed(1)}" text-anchor="end" font-size="10" fill="var(--muted)">${Math.round(tick * 100)}%</text>`;
      }
      svg += `<rect x="${W - 355}" y="${padT + 2}" width="11" height="11" rx="2" fill="var(--accent)"/>`;
      svg += `<text x="${W - 339}" y="${padT + 11}" font-size="10.5" fill="var(--text-2)">Observed TCGA Carrier % (with 95% Wilson CI)</text>`;
      svg += `<line x1="${W - 355}" y1="${padT + 24}" x2="${W - 342}" y2="${padT + 24}" stroke="var(--amber)" stroke-width="2.6"/>`;
      svg += `<text x="${W - 339}" y="${padT + 28}" font-size="10.5" fill="var(--text-2)">Expected % from gnomAD v4.1 Population Reference</text>`;

      rows.forEach((r, i) => {
        const x = padL + i * step + (step - bw) / 2, cx = x + bw / 2;
        const expRate = r.expected_gnomad / r.n_cases;
        const hObs = plotH * (Math.min(maxY, r.freq) / maxY), yObs = padT + plotH - hObs;
        const tip = `${r.cancer} (${r.cancer_name}): ${(r.freq * 100).toFixed(1)}% observed (${r.n_carriers}/${r.n_cases} patients) vs ${(expRate * 100).toFixed(1)}% population expected; calibrated excess ${r.excess_calibrated_per_100 >= 0 ? "+" : ""}${r.excess_calibrated_per_100.toFixed(1)} per 100 patients. Click to select in Calculator.`;

        svg += `<g style="cursor:pointer" data-jump-cancer="${esc(r.cancer)}" role="button" tabindex="0" aria-label="${esc(tip)}"><title>${esc(tip)}</title>`;
        svg += `<rect x="${x.toFixed(1)}" y="${yObs.toFixed(1)}" width="${bw.toFixed(1)}" height="${hObs.toFixed(1)}" rx="2.5" fill="var(--accent)" opacity="0.86"/>`;
        svg += `<line x1="${cx.toFixed(1)}" y1="${yOf(r.ci_hi).toFixed(1)}" x2="${cx.toFixed(1)}" y2="${yOf(r.ci_lo).toFixed(1)}" stroke="var(--text)" stroke-width="1.2" opacity="0.75"/>`;
        svg += `<line x1="${(x - 1.5).toFixed(1)}" y1="${yOf(expRate).toFixed(1)}" x2="${(x + bw + 1.5).toFixed(1)}" y2="${yOf(expRate).toFixed(1)}" stroke="var(--amber)" stroke-width="2.5"/>`;
        const ly = padT + plotH + 11;
        svg += `<text x="${cx.toFixed(1)}" y="${ly.toFixed(1)}" transform="rotate(-48 ${cx.toFixed(1)} ${ly.toFixed(1)})" text-anchor="end" font-size="10" fill="var(--text-2)">${esc(r.cancer)}</text>`;
        svg += `</g>`;
      });
      svg += `</svg></div>`;
      box.innerHTML = svg;
      box.querySelectorAll("[data-jump-cancer]").forEach((el) => {
        onActivate(el, () => {
          $("c-cancer").value = el.dataset.jumpCancer;
          updateCalc();
          switchTab("calc");
          showToast(`Selected ${el.dataset.jumpCancer} in Tumor-Evidence Calculator`);
        });
      });
    } else {
      // Only genes with a carrier-excess test can be listed (observed, expected and FDR exist together); the largest observed minus expected excess comes first
      const topGenes = ATLAS.genes
        .filter((g) => g.primary_v2 && g.burden_fdr !== undefined && (g.tcga_carriers >= HEATMAP_MIN_CARRIERS || g.burden_fdr <= 0.05))
        .sort((a, b) => b.tcga_carriers - b.gnomad_exp - (a.tcga_carriers - a.gnomad_exp));
      const cellMap = new Map(ATLAS.gene_cancer_cells.map((c) => [`${c.gene}|${c.cancer}`, c]));
      const cancers = ATLAS.meta.cancers;

      let html = `<div style="font-size:0.78rem;color:var(--muted);margin-bottom:0.55rem;display:flex;gap:1.1rem;flex-wrap:wrap;">
        <span><strong>Genes</strong>: dominant genes with a carrier-excess test and at least ${HEATMAP_MIN_CARRIERS} carrier patients or a significant excess (FDR &le; 0.05)</span>
        <span><strong>Cell number</strong>: observed carrier patients; <strong>shade</strong>: carrier frequency in that cancer type (darkest at ${HEATMAP_FULL_SCALE_FREQ * 100}% or more)</span>
        <span><strong>Solid border</strong>: enriched above population &amp; above other TCGA cancers (FDR &lt; 0.05)</span>
        <span><strong>Dashed blue border</strong>: enriched above population reference (FDR &lt; 0.05)</span>
        <span><strong>Click any gene or cell</strong> to open its detailed profile</span>
      </div><div class="heatmap-wrap"><table class="hm-table"><thead><tr><th>Gene</th>`;
      for (const c of cancers) html += `<th class="hm-rot" title="${esc(ATLAS.meta.cancer_names[c] || c)}">${esc(c)}</th>`;
      html += `<th class="num">Total</th></tr></thead><tbody>`;

      for (const g of topGenes) {
        html += `<tr><th style="cursor:pointer;color:var(--text);" data-hm-gene="${esc(g.gene)}" tabindex="0" role="button">${esc(g.gene)}</th>`;
        for (const c of cancers) {
          const cell = cellMap.get(`${g.gene}|${c}`);
          const n = cell ? cell.carriers : 0;
          const pct = n > 0 ? Math.min(1, cell.carrier_freq / HEATMAP_FULL_SCALE_FREQ) : 0;
          const sigG = cell?.fdr_gnomad !== undefined && cell.fdr_gnomad < 0.05;
          const sigT = cell?.fdr_tcga !== undefined && cell.fdr_tcga < 0.05;
          const sigCls = sigG && sigT ? "hm-sig-both" : sigG ? "hm-sig-gnomad" : "";
          const bg = n > 0 ? `rgba(79, 156, 249, ${(HEATMAP_ALPHA_MIN + (HEATMAP_ALPHA_MAX - HEATMAP_ALPHA_MIN) * pct).toFixed(2)})` : "var(--surface-2)";
          const second = cell && cell.biallelic_obs !== undefined && cell.carriers_dual !== undefined ? `; Tumor 2nd hits ${cell.biallelic_obs}/${cell.carriers_dual}` : "";
          const tip = cell
            ? `${g.gene} in ${c}: ${n}/${cell.n_cases} carriers (${(cell.carrier_freq * 100).toFixed(1)}%; population expected ${fmt(cell.expected_gnomad, 2)}; FDR=${fmtP(cell.fdr_gnomad)}${second})`
            : `${g.gene} in ${c}: 0 carriers`;
          html += `<td class="hm-cell ${sigCls}" style="background:${bg};color:${n > 0 ? "var(--text)" : "transparent"}" title="${esc(tip)}" data-hm-gene="${esc(g.gene)}" data-hm-cancer="${esc(c)}">${n || "."}</td>`;
        }
        html += `<td class="num" style="font-weight:700;padding-left:0.45rem;">${fmtCount(g.tcga_carriers)}</td></tr>`;
      }
      html += `</tbody></table></div>`;
      box.innerHTML = html;
      box.querySelectorAll("[data-hm-gene]").forEach((el) => {
        onActivate(el, () => openGeneDrawer(el.dataset.hmGene, el.dataset.hmCancer || null));
      });
    }
  }

  // ---------- TAB 3: VARIANT & VUS CATALOG ----------
  function renderVusSubtierStrip() {
    const box = $("vus-subtier-strip");
    if (!box) return;
    const active = $("v-svcv4").value;
    box.innerHTML = ATLAS.vus_subtiers
      .map((s) => {
        const [niceTitle, filterVal] = SUBTIER_CARD_MAP[s.svc_v4_subtier] || [cleanLabel(s.svc_v4_subtier), s.svc_v4_subtier];
        const isAct = active === filterVal;
        return `<div class="subtier-card ${isAct ? "active" : ""}" data-st="${esc(filterVal)}" role="button" tabindex="0" aria-pressed="${isAct}" title="Summary across all ${esc(S("n_vus_unique"))} unique VUS in the ${esc(S("n_primary_genes"))} dominant genes; click to filter the ${esc(S("n_variants"))}-allele catalog below to ${esc(niceTitle)}">
          <div class="st-title">${esc(niceTitle)}</div>
          <div class="st-val">${Number(s.unique_variants).toLocaleString()} <span style="font-size:0.73rem;font-weight:500;color:var(--muted)">dominant-gene VUS</span></div>
          <div class="st-meta">Tumor LOH: <strong>${fmtFold(s.loh_fold)}</strong> &bull; Med AM: ${fmt(s.median_am_score, 2)}</div>
        </div>`;
      })
      .join("");
    box.querySelectorAll("[data-st]").forEach((el) => {
      onActivate(el, () => {
        const st = el.dataset.st;
        $("v-svcv4").value = $("v-svcv4").value === st ? "all" : st;
        STATE.varPage = 1;
        renderVariants();
      });
    });
  }

  function renderVariants() {
    if (!ATLAS) return;
    renderVusSubtierStrip();

    const q = $("v-search").value.trim().toLowerCase();
    const tier = $("v-tier").value;
    const gset = $("v-set").value;
    const svc = $("v-svcv4").value;
    const extra = $("v-extra").value;

    const filtered = ATLAS.variants.filter((v) => {
      if (tier !== "all" && v.tier !== tier) return false;
      if (gset === "primary" && !v.primary_dominant_set) return false;
      if (gset === "AR" && v.moi_class !== "AR") return false;
      if (gset === "other" && (v.primary_dominant_set || v.moi_class === "AR")) return false;
      if (svc !== "all" && v.svc_v4_subtier !== svc) return false;
      if (extra === "new2026" && v.in_2018_catalog) return false;
      if (extra === "in2018" && !v.in_2018_catalog) return false;
      if (extra === "mave_abn" && v.mave_call !== "abnormal") return false;
      if (extra === "mave_any" && v.mave_damage_z === undefined) return false;
      if (extra === "buried" && v.alphafold_burial_class !== "buried_core") return false;
      if (extra === "nmd_esc" && !(v.mane_nmd_class && v.mane_nmd_class.endsWith("_escape"))) return false;
      if (extra === "recurrent5" && v.carriers_bin !== "5+") return false;
      if (q) {
        const hay = `${v.gene} ${v.hgvsc || ""} ${v.hgvsp_one_letter || ""} ${v.hgvsp || ""} ${v.variant_id_grch38 || ""} ${v.variant_id_grch37 || ""} ${v.acmg_criteria || ""} ${v.clinvar_sig || ""}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    // the NMD column shows "-" for a variant that is not truncating, so that value sorts as blank (last in both directions)
    const variantSortValue = (r, k) => (k === "mane_nmd_class" && r.mane_nmd_class === "non_truncating" ? null : r[k]);
    STATE.varFiltered = sortRows(filtered, STATE.varSort, variantSortValue);
    const total = STATE.varFiltered.length;
    const totalPages = Math.max(1, Math.ceil(total / STATE.varPageSize));
    if (STATE.varPage > totalPages) STATE.varPage = totalPages;
    const start = (STATE.varPage - 1) * STATE.varPageSize;
    const pageRows = STATE.varFiltered.slice(start, start + STATE.varPageSize);

    $("v-count").textContent = total
      ? `Showing ${(start + 1).toLocaleString()}-${Math.min(start + STATE.varPageSize, total).toLocaleString()} of ${total.toLocaleString()} alleles (click any row to inspect all ${S("n_s2_columns")} evidence fields)`
      : "0 matching alleles";
    $("v-page-info").textContent = `Page ${STATE.varPage} / ${totalPages}`;
    $("v-prev").disabled = STATE.varPage <= 1;
    $("v-next").disabled = STATE.varPage >= totalPages;

    renderSortableTable(
      "v-table",
      [
        { label: "Gene", sortKey: "gene", tip: "HGNC gene symbol", render: (r) => `<strong>${esc(r.gene)}</strong>` },
        { label: "Protein Change", sortKey: "hgvsp_one_letter", tip: "One-letter HGVSp protein consequence on MANE Select transcript", render: (r) => `<span class="mono">${esc(r.hgvsp_one_letter || MISSING)}</span>` },
        { label: "Coding Change", sortKey: "hgvsc", tip: "HGVSc coding sequence change on MANE Select transcript", render: (r) => `<span class="mono">${esc((r.hgvsc || "").split(":").pop() || MISSING)}</span>` },
        { label: "Consequence", sortKey: "consequence", tip: "Sequence Ontology variant consequence on MANE Select transcript", render: (r) => esc(cleanLabel((r.consequence || "").replace(/_variant/g, ""))) },
        {
          label: "Primary Class",
          sortKey: "tier",
          tip: "Locked primary classification tier (Data S1): Pathogenic/LP, Prioritized VUS, or Off-Mechanism P/LP",
          render: (r) => `<span class="badge ${r.tier === "P/LP" ? "b-plp" : r.tier === "VUS_PRI" ? "b-hot" : "b-pur"}">${esc(TIER_LABELS[r.tier] || r.tier)}</span>`,
        },
        { label: "Updated Pts", sortKey: "svc_v4_points_vcep_am_mave", num: true, tip: "Total ACMG/AMP points under the updated VCEP + AlphaMissense + MaveDB research track (Data S2)", render: (r) => fmtCount(r.svc_v4_points_vcep_am_mave) },
        {
          label: "Updated Sub-Tier",
          sortKey: "svc_v4_subtier",
          tip: "Points-scale sub-tier under the updated missense track (≥10 P, 6-9 LP, 4-5 Hot VUS, 2-3 Warm VUS, 0-1 Tepid VUS, −3..−1 LB, ≤−4 B)",
          render: (r) => {
            if (!r.svc_v4_subtier) return MISSING;
            const cls =
              r.svc_v4_subtier.startsWith("P") || r.svc_v4_subtier.startsWith("LP")
                ? "b-plp"
                : r.svc_v4_subtier.includes("Hot")
                ? "b-hot"
                : r.svc_v4_subtier.startsWith("L") || r.svc_v4_subtier.startsWith("B")
                ? "b-ben"
                : "b-neu";
            return `<span class="badge ${cls}">${esc(r.svc_v4_subtier)}</span>`;
          },
        },
        { label: "AlphaMissense", sortKey: "alphamissense_score", num: true, tip: "AlphaMissense missense pathogenicity score (0 = benign, 1 = pathogenic)", render: (r) => fmt(r.alphamissense_score, 3) },
        { label: "REVEL", sortKey: "revel", num: true, tip: "REVEL ensemble missense pathogenicity score (0 to 1)", render: (r) => fmt(r.revel, 3) },
        { label: "MaveDB z", sortKey: "mave_damage_z", num: true, tip: "Experimental functional damage z-score from MaveDB multiplexed assay", render: (r) => fmt(r.mave_damage_z, 2) },
        { label: "3D Structure", sortKey: "alphafold_burial_class", tip: "Residue burial class in AlphaFold / PDB 3D structure based on 10Å Cβ neighbor count (missense variants only)", render: (r) => esc(cleanLabel(r.alphafold_burial_class) || MISSING) },
        { label: "NMD Rule", sortKey: "mane_nmd_class", tip: "Predicted nonsense-mediated mRNA decay (NMD) fate for truncating variants on MANE transcript", render: (r) => esc(r.mane_nmd_class && r.mane_nmd_class !== "non_truncating" ? cleanLabel(r.mane_nmd_class) : MISSING) },
        { label: "Carriers", sortKey: "carriers_bin", num: true, tip: "Privacy-preserving TCGA carrier count per variant, reported only as a bin (1-2, 3-4, or 5+)", render: (r) => `<span class="badge b-neu">${esc(r.carriers_bin)}</span>` },
        {
          label: "2018 Catalog",
          sortKey: "in_2018_catalog",
          tip: "Whether this allele appeared in the original Huang et al. (2018) variant table",
          render: (r) => (r.in_2018_catalog ? `<span class="badge b-neu">${esc(r.class_2018 || "In 2018")}</span>` : '<span class="badge b-acc">Added in 2026</span>'),
        },
      ],
      pageRows,
      STATE.varSort,
      renderVariants,
      openVariantDrawer
    );
    syncUrlHash();
  }

  // ---------- TAB 4: ALL-GENE LOH BASELINES ----------
  const getExomeRow = (gene) => EXOME_MAP?.get(String(gene || "").toUpperCase());

  function renderExomeTab() {
    if (!EXOME) return;
    const C = CALC();
    const q = $("ex-search").value.trim().toUpperCase();
    const chr = $("ex-chrom").value;
    const canMode = $("ex-cancer").value;
    const binFilter = $("ex-bin").value;
    const ci = canMode !== "pan" ? INDEX.cancerIdx.get(canMode) : undefined;

    const matched = [];
    for (const row of EXOME.rows) {
      if (chr !== "all" && row.chrom !== chr) continue;
      if (q && !row.gene.toUpperCase().includes(q)) continue;
      let rate, bin, coverage;
      if (ci === undefined) {
        rate = row.medianBp / 10000;
        bin = binOfRate(rate);
        coverage = row.nCancers;
      } else {
        const cell = row.cells[ci];
        if (!cell) continue;
        rate = cell[XCELL.any_loh_bp] / 10000;
        bin = C.bins[cell[XCELL.bin_code]];
        coverage = cell[XCELL.n_tumors];
      }
      if (binFilter !== "all" && bin !== binFilter) continue;
      matched.push({ gene: row.gene, chrom: row.chrom, mid: row.mid, rate, bin, binCode: C.bins.indexOf(bin), coverage });
    }

    const sorted = sortRows(matched, STATE.exomeSort, (r, k) => (k === "median_loh" ? r.rate : k === "bin" ? r.binCode : r[k]));
    const total = sorted.length;
    const pages = Math.max(1, Math.ceil(total / STATE.exomePageSize));
    if (STATE.exomePage > pages) STATE.exomePage = pages;
    const start = (STATE.exomePage - 1) * STATE.exomePageSize;
    const pageRows = sorted.slice(start, start + STATE.exomePageSize);
    $("ex-count").textContent = `${total.toLocaleString()} of ${EXOME.genes.length.toLocaleString()} genes`;
    $("ex-page-count").textContent = total ? `Showing ${(start + 1).toLocaleString()}-${(start + pageRows.length).toLocaleString()} of ${total.toLocaleString()} genes` : "0 matching genes";
    $("ex-page-info").textContent = `Page ${STATE.exomePage} / ${pages}`;
    $("ex-prev").disabled = STATE.exomePage <= 1;
    $("ex-next").disabled = STATE.exomePage >= pages;

    renderSortableTable(
      "ex-gene-table",
      [
        { label: "Gene", sortKey: "gene", tip: "Click any gene to view its LOH profile on the right", render: (r) => `<strong>${esc(r.gene)}</strong>` },
        { label: "Genomic Midpoint (hg19)", sortKey: "chrom", tip: "GRCh37 gene midpoint matched to TCGA ABSOLUTE segments", render: (r) => `<span class="mono">chr${esc(r.chrom)}:${Number(r.mid).toLocaleString()}</span>` },
        {
          label: canMode === "pan" ? "Median LOH" : `${canMode} LOH`,
          sortKey: "median_loh",
          num: true,
          tip: "Percentage of tumors with loss of heterozygosity at this gene (median across the cancer types with data when no cancer type is selected)",
          render: (r) => `<strong>${fmtRate(r.rate, r.bin)}</strong>`,
        },
        {
          label: "Background Level",
          sortKey: "bin",
          tip: "Calibrated background LOH stratum",
          render: (r) => {
            const cls = r.bin === C.bins[0] || r.bin === C.bins[1] ? "b-ben" : r.bin === C.bins[C.bins.length - 1] ? "b-plp" : "b-hot";
            return `<span class="badge ${cls}">${esc(r.bin)}</span>`;
          },
        },
        {
          label: canMode === "pan" ? "Cancers" : "Tumors",
          sortKey: "coverage",
          num: true,
          tip: canMode === "pan" ? `Number of the ${S("n_cancers")} cancer types with an LOH estimate for this gene (the median uses these)` : "ABSOLUTE-profiled TCGA tumors of this cancer type",
          render: (r) => (canMode === "pan" ? `${r.coverage}/${S("n_cancers")}` : String(r.coverage)),
        },
        {
          label: "Points (Seg / WT-Loss)",
          tip: "Calibrated ACMG/AMP points for Unphased Segment LOH vs Allele-Specific Wild-Type Loss",
          render: (r) => {
            const p = binPoints(r.bin);
            return `<span class="mono">${signed(p.seg)} / ${signed(p.wt)}</span>`;
          },
        },
      ],
      pageRows,
      STATE.exomeSort,
      () => {
        STATE.exomePage = 1;
        renderExomeTab();
      },
      (row) => {
        STATE.exomeSelectedGene = row.gene;
        renderExomeGeneDetail(row.gene);
        syncUrlHash();
      }
    );

    const target = getExomeRow(STATE.exomeSelectedGene) ? STATE.exomeSelectedGene : sorted[0]?.gene;
    if (target) {
      STATE.exomeSelectedGene = target;
      renderExomeGeneDetail(target);
    } else {
      $("ex-detail-title").textContent = "No gene matches the current filters";
      $("ex-detail-sub").textContent = "";
      $("ex-detail-chart").innerHTML = "";
      $("ex-detail-table").innerHTML = "";
    }
    syncUrlHash();
  }

  function renderExomeGeneDetail(gene) {
    const row = getExomeRow(gene);
    if (!row) return;
    $("ex-detail-title").innerHTML = `<strong>${esc(row.gene)}</strong> - Background LOH Across ${row.nCancers} of ${esc(S("n_cancers"))} Cancer Types`;
    $("ex-detail-sub").innerHTML = `GRCh37 midpoint <span class="mono">chr${esc(row.chrom)}:${Number(row.mid).toLocaleString()}</span> &bull; ${
      Object.hasOwn(ATLAS.loh_wgd_lookup, row.gene) ? `Included in the ${esc(S("n_panel_loh_genes"))}-gene WGD-stratified hereditary panel` : "Exome-wide protein-coding reference gene"
    }`;

    const bars = [];
    for (let i = 0; i < EXOME.cancers.length; i++) {
      const cell = row.cells[i];
      if (cell) bars.push({ cancer: EXOME.cancers[i], ...exomeLocus(cell) });
    }
    bars.sort((a, b) => b.anyRate - a.anyRate);
    $("ex-detail-chart").innerHTML = buildStackedLohSvg(bars, $("ex-cancer").value);
    renderSortableTable(
      "ex-detail-table",
      [
        { label: "Cancer Type", tip: "Click any cancer row to load this gene + cancer into the Calculator", render: (r) => `<strong>${esc(r.cancer)}</strong> <span style="color:var(--muted);font-size:0.75rem;">${esc(ATLAS.meta.cancer_names[r.cancer] || "")}</span>` },
        { label: "Tumors", num: true, key: "nTum", tip: "Number of ABSOLUTE-profiled TCGA tumors in this cancer type" },
        { label: "Total LOH", num: true, tip: "Total percentage of tumors with LOH at this locus", render: (r) => `<strong>${fmtRate(r.anyRate, r.bgBin)}</strong>` },
        { label: "Del / CN / Amp %", num: true, tip: "Split into Deletion LOH, Copy-Neutral LOH, and Amplified LOH", render: (r) => `${(r.delRate * 100).toFixed(1)} / ${(r.cnRate * 100).toFixed(1)} / ${(r.ampRate * 100).toFixed(1)}%` },
        { label: "Level", render: (r) => `<span class="badge b-neu">${esc(r.bgBin)}</span>` },
        {
          label: "Seg / WT-Loss Pts",
          num: true,
          tip: "Points for Unphased Segment LOH vs Allele-Specific Wild-Type Loss",
          render: (r) => {
            const p = binPoints(r.bgBin);
            return `${signed(p.seg)} / ${signed(p.wt)}`;
          },
        },
      ],
      bars,
      null,
      null,
      (r) => jumpGeneToCalc(row.gene, r.cancer)
    );
  }

  async function jumpGeneToCalc(gene, cancer) {
    if (Object.hasOwn(ATLAS.loh_wgd_lookup, gene)) {
      await setCalcScope("panel");
      $("c-gene").value = gene;
    } else {
      if ((await setCalcScope("exome")) !== "exome") return;
      STATE.calcExomeGene = gene;
      $("c-exome-input").value = gene;
    }
    if (cancer && INDEX.cancerIdx.has(cancer)) $("c-cancer").value = cancer;
    updateCalc();
    switchTab("calc");
    showToast(`Loaded ${gene}${cancer ? " (" + cancer + ")" : ""} into Tumor-Evidence Calculator`);
  }

  // ---------- TAB 5: BENCHMARKS & DOWNLOADS ----------
  const BENCH_CONSEQ_FIXED = { all: "All Variant Types", loss_of_function: "Predicted Loss-of-Function" };

  function benchConseqLabel(key) {
    if (BENCH_CONSEQ_FIXED[key]) return BENCH_CONSEQ_FIXED[key];
    if (key === "missense") return `Missense (All ${S("n_primary_genes")} Dominant Genes)`;
    const m = /^missense_in_(\d+)_mave_genes$/.exec(key);
    if (m) return `Missense (${m[1]} MaveDB-Assayed Genes)`;
    return cleanLabel(key);
  }

  // Render a chart into a box; a failure shows its reason in the box instead of leaving a half-drawn chart
  function renderChart(boxId, draw) {
    const box = $(boxId);
    try {
      box.innerHTML = draw();
    } catch (err) {
      console.error(err);
      box.innerHTML = `<p class="notice-warn">This chart could not be drawn: ${esc(err.message)}</p>`;
    }
  }

  function benchRow(map, track) {
    const r = map.get(track);
    if (!r) throw new Error(`the engine benchmark has no row for track ${track}`);
    return r;
  }

  function renderBenchmarkCharts() {
    if (!ATLAS) return;
    const C = CALC();

    const trackOrder = [
      ["T1_fastVEP_generic_v2", "Primary Engine (REVEL)"],
      ["T2_fastVEP_AlphaMissense_2025", "+ Calibrated AlphaMissense"],
      ["T4b_ZeroClinVar_VCEP_AM_MAVE", "Updated Track (Zero-ClinVar)"],
      ["T4_VCEP_AlphaMissense_MAVE", "Full Updated Track (VCEP+AM+MAVE)"],
    ];
    const misAll = new Map(ATLAS.engine_benchmark.filter((r) => r.consequence === "missense").map((r) => [r.track, r]));
    const mis16 = new Map(ATLAS.engine_benchmark.filter((r) => /^missense_in_\d+_mave_genes$/.test(r.consequence)).map((r) => [r.track, r]));

    renderChart("chart-engine", () => {
      const pct = trackOrder.map(([tk]) => [benchRow(misAll, tk).sensitivity * 100, benchRow(mis16, tk).sensitivity * 100]);
      const axisMax = ceilTo(Math.max(...pct.flat()) * 1.18, 10);
      let svgE = `<svg viewBox="0 0 570 185" class="svg-chart" role="img" aria-label="Missense recall across ${trackOrder.length} classification tracks">`;
      trackOrder.forEach(([, lbl], i) => {
        const y = 20 + i * 40;
        const [pAll, p16] = pct[i];
        const wAll = (pAll / axisMax) * 245, w16 = (p16 / axisMax) * 245;
        svgE += `<text x="218" y="${y + 11}" text-anchor="end" font-size="10.2" fill="var(--text-2)" font-weight="600">${esc(lbl)}</text>`;
        svgE += `<rect x="226" y="${y}" width="${wAll.toFixed(1)}" height="11" rx="2.5" fill="var(--accent)"/>`;
        svgE += `<text x="${(231 + wAll).toFixed(1)}" y="${y + 9.5}" font-size="9.5" fill="var(--accent)" font-weight="700">${pAll.toFixed(1)}% (all ${esc(S("n_primary_genes"))} genes)</text>`;
        svgE += `<rect x="226" y="${y + 13}" width="${w16.toFixed(1)}" height="11" rx="2.5" fill="var(--teal)"/>`;
        svgE += `<text x="${(231 + w16).toFixed(1)}" y="${y + 22.5}" font-size="9.5" fill="var(--teal)" font-weight="700">${p16.toFixed(1)}% (${esc(S("n_mave_primary_genes"))} MAVE genes)</text>`;
      });
      return svgE + `</svg>`;
    });

    renderChart("chart-val", () => {
      const rows = ATLAS.acmg_v4_validation;
      const axisMax = [10, 20, 35, 50, 100, 200, 500].find((v) => v >= Math.max(...rows.map((r) => r.mh2_hi))) ?? ceilTo(Math.max(...rows.map((r) => r.mh2_hi)), 100);
      const axisMin = 0.8;
      let svgV = `<svg viewBox="0 0 580 205" class="svg-chart" role="img" aria-label="Within-gene Mantel-Haenszel likelihood ratios for the tumor point model at 2 or more points">`;
      const xLog = (lr) => 258 + (Math.log10(Math.max(axisMin, Math.min(axisMax, lr)) / axisMin) / Math.log10(axisMax / axisMin)) * 265;
      for (const [thr, lbl, col, anchor, dx] of [
        [C.thresholds.supporting, `Supp (${C.thresholds.supporting})`, "var(--accent)", "end", -3],
        [C.thresholds.moderate, `Mod (${C.thresholds.moderate})`, "var(--emerald)", "start", 3],
      ]) {
        const xt = xLog(thr);
        svgV += `<line x1="${xt.toFixed(1)}" y1="13" x2="${xt.toFixed(1)}" y2="188" stroke="${col}" stroke-dasharray="4,3" stroke-width="1.2"/>`;
        svgV += `<text x="${(xt + dx).toFixed(1)}" y="10" text-anchor="${anchor}" font-size="9" fill="${col}" font-weight="700">${lbl}</text>`;
      }
      rows.forEach((r, i) => {
        const y = 26 + i * 24;
        const shortLbl = r.benchmark
          .replace("In-sample: ", "TCGA: ")
          .replace("Out-of-time ClinVar 2018->2026: ", "Post-2018 ClinVar: ")
          .replace(/^\d+-gene MaveDB SGE: /, "MaveDB: ")
          .replace(" (abnormal vs normal)", "");
        const xm = xLog(r.mh_gene_lr_ge2pts), xlo = xLog(r.mh2_lo), xhi = xLog(r.mh2_hi);
        svgV += `<text x="249" y="${y + 4}" text-anchor="end" font-size="9.6" fill="var(--text-2)">${esc(shortLbl)}</text>`;
        svgV += `<line x1="${xlo.toFixed(1)}" y1="${y}" x2="${xhi.toFixed(1)}" y2="${y}" stroke="var(--accent)" stroke-width="2"/>`;
        svgV += `<circle cx="${xm.toFixed(1)}" cy="${y}" r="4.2" fill="var(--emerald)"/>`;
        svgV += `<text x="${Math.min(572, xhi + 6).toFixed(1)}" y="${y + 3.5}" font-size="9.2" fill="var(--text)" font-weight="650">${fmt(r.mh_gene_lr_ge2pts, 2)}</text>`;
      });
      return svgV + `</svg>`;
    });

    renderChart("chart-msklr", () => {
      const strata = C.bins.map((b) => `bg LOH ${b}`);
      const mskLookup = (prefix, st) => {
        const rec = ATLAS.msk_lr_replication.find((r) => r.metric.startsWith(prefix) && r.stratum === st);
        if (!rec) throw new Error(`the MSK-IMPACT table has no row for ${prefix} / ${st}`);
        return rec;
      };
      const series = [
        ["Allele-specific Loss_of_WT", "var(--emerald)", 0, "Wild-Type Lost", C.lr_pooled.wt],
        ["Any LOH", "var(--accent)", 18, "Unphased Segment LOH", C.lr_pooled.seg],
        ["Allele-specific Loss_of_Mut", "var(--rose)", 36, "Variant Copy Lost", C.lr_pooled.mut],
      ];
      const recs = series.map((s) => strata.map((st) => mskLookup(s[0], st)));
      const yMax = Math.max(C.thresholds.moderate * 1.2, ...recs.flat().map((r) => r.lr * 1.1));
      const yLr = (lr) => 150 - (Math.min(yMax, Math.max(0, lr)) / yMax) * 125;
      let svgM = `<svg viewBox="0 0 540 190" class="svg-chart" role="img" aria-label="MSK-IMPACT likelihood ratios across ${strata.length} background LOH strata">`;
      for (const [v, col, lbl] of [
        [1.0, "var(--border)", "1.0"],
        [C.thresholds.supporting, "var(--accent)", `Supp ${C.thresholds.supporting}`],
        [C.thresholds.moderate, "var(--emerald)", `Mod ${C.thresholds.moderate}`],
      ]) {
        const y = yLr(v);
        svgM += `<line x1="48" y1="${y.toFixed(1)}" x2="525" y2="${y.toFixed(1)}" stroke="${col}" ${v > 1 ? 'stroke-dasharray="4,3"' : ""} stroke-width="1.1"/>`;
        svgM += `<text x="44" y="${(y + 3).toFixed(1)}" text-anchor="end" font-size="9" fill="${v > 1 ? col : "var(--muted)"}">${lbl}</text>`;
      }
      strata.forEach((st, i) => {
        const gx = 72 + i * 90;
        series.forEach(([, col, dx, name], k) => {
          const rec = recs[k][i];
          const y = yLr(rec.lr);
          svgM += `<rect x="${gx + dx}" y="${y.toFixed(1)}" width="15" height="${Math.max(2, 150 - y).toFixed(1)}" rx="2" fill="${col}"><title>${esc(st)} - ${name}: LR = ${fmt(rec.lr, 2)} (95% CI ${fmt(rec.ci_lo, 2)}-${fmt(rec.ci_hi, 2)})</title></rect>`;
        });
        svgM += `<text x="${gx + 25}" y="168" text-anchor="middle" font-size="9.8" fill="var(--text-2)" font-weight="600">${esc(st.replace("bg LOH ", ""))}</text>`;
      });
      series.forEach(([, col, , name, pooled], k) => {
        const x = 55 + k * 152.5;
        svgM += `<rect x="${x}" y="177" width="9" height="9" rx="2" fill="${col}"/><text x="${x + 13}" y="185" font-size="9.5" fill="var(--text-2)">${name} (pooled LR ${fmt(pooled.lr, 2)})</text>`;
      });
      return svgM + `</svg>`;
    });
  }

  function renderBenchSubtable() {
    if (!ATLAS) return;
    const mode = $("bench-subtable-mode").value;
    if (mode === "sig") {
      renderSortableTable(
        "sig-table",
        [
          { label: "Carrier Group & Locus State", key: "test" },
          { label: "Mutational Signature", render: (r) => esc(SIG_LABELS[r.signature] || cleanLabel(r.signature)) },
          { label: "Tumors", num: true, key: "carriers" },
          { label: "Mean Value", num: true, render: (r) => fmt(r.mean_raw, 3) },
          { label: "Shift (SD)", num: true, tip: "Standardized shift vs cancer-matched non-carrier tumors", render: (r) => fmt(r.beta_z, 2) },
          {
            label: "FDR (Mann-Whitney)",
            num: true,
            tip: "Benjamini-Hochberg FDR of the Mann-Whitney test of the carrier tumors against cancer-matched non-carrier tumors; blank when there were too few carrier tumors",
            render: (r) => fmtP(r.fdr_mwu),
          },
        ],
        ATLAS.signature_mechanisms
      );
    } else if (mode === "mave") {
      renderSortableTable(
        "sig-table",
        [
          { label: "Gene", render: (r) => `<strong>${esc(r.gene)}</strong>` },
          { label: "Assay Type", render: (r) => esc(MAVE_ROLE_LABELS[r.role] || cleanLabel(r.role) || MISSING) },
          { label: "Variants Assayed", num: true, render: (r) => (isMissing(r.n_assay_variants) ? MISSING : Number(r.n_assay_variants).toLocaleString()) },
          { label: "Cross-Validated OddsPath", num: true, tip: "5-fold out-of-fold Brnich OddsPath for functionally abnormal scores", render: (r) => fmt(r.oddspath_pathogenic, 1) },
          { label: "Max Point Weight (PS3 / BS3)", render: (r) => `<span class="badge b-ben">${isMissing(r.ps3_points) ? MISSING : signed(r.ps3_points)} / ${isMissing(r.bs3_points) ? MISSING : signed(r.bs3_points)} pts</span>` },
        ],
        ATLAS.mave_assays
      );
    } else if (mode === "criteria") {
      renderSortableTable(
        "sig-table",
        [
          { label: "Tumor Finding", key: "criterion" },
          { label: "Variant Scope", render: (r) => (r.scope === "missense_only" ? "Missense Only" : "All LoF-Gene Variants") },
          { label: "Likelihood Ratio (95% CI)", num: true, render: (r) => `<strong>${fmt(r.lr_pos, 2)}</strong> (${fmt(r.ci_lo, 2)}-${fmt(r.ci_hi, 2)})` },
          { label: "Points When Present", render: (r) => esc(cleanLabel(r.acmg_v4_if_present)) },
          { label: "Points When Absent", render: (r) => esc(cleanLabel(r.acmg_v4_if_absent)) },
        ],
        ATLAS.acmg_v4_criteria
      );
    } else if (mode === "tracks") {
      renderSortableTable(
        "sig-table",
        [
          { label: "Classification Track", render: (r) => esc(TRACK_LABELS[r.track] || cleanLabel(r.track)) },
          { label: "Observed Carriers", num: true, key: "primary_carriers_obs" },
          { label: "Population Expected", num: true, render: (r) => fmt(r.primary_carriers_exp, 1) },
          { label: "Calibrated Excess / 100", num: true, render: (r) => `<strong>${isMissing(r.calibrated_excess_per_100) ? MISSING : signed(Number(r.calibrated_excess_per_100.toFixed(2)))}</strong>` },
          { label: "Tumor LOH Fold", num: true, render: (r) => fmtFold(r.loh_fold) },
        ],
        ATLAS.symmetric_tracks
      );
    }
  }

  // ---------- SLIDE-OVER DETAIL DRAWERS ----------
  // While the drawer is open the rest of the page is inert (no focus, no clicks for assistive technology); closing restores the focus
  const PAGE_REGIONS = "header.site-header, nav.top-nav, main, footer.site-footer";

  function openDrawer(eyebrow, title, subtitle, bodyHtml) {
    const drawer = $("detail-drawer");
    if (!drawer.classList.contains("open")) STATE.drawerReturnFocus = document.activeElement;
    $("drawer-eyebrow").textContent = eyebrow;
    $("drawer-title").textContent = title;
    $("drawer-subtitle").textContent = subtitle || "";
    $("drawer-body").innerHTML = bodyHtml;
    $("drawer-body").scrollTop = 0;
    $("drawer-backdrop").classList.add("open");
    drawer.classList.add("open");
    drawer.removeAttribute("inert");
    drawer.setAttribute("aria-hidden", "false");
    document.querySelectorAll(PAGE_REGIONS).forEach((el) => el.setAttribute("inert", ""));
    $("drawer-close").focus();
  }

  function closeDrawer() {
    const drawer = $("detail-drawer");
    if (!drawer.classList.contains("open")) return;
    $("drawer-backdrop").classList.remove("open");
    drawer.classList.remove("open");
    drawer.setAttribute("inert", "");
    drawer.setAttribute("aria-hidden", "true");
    document.querySelectorAll(PAGE_REGIONS).forEach((el) => el.removeAttribute("inert"));
    const back = STATE.drawerReturnFocus;
    STATE.drawerReturnFocus = null;
    if (back && typeof back.focus === "function" && document.body.contains(back)) back.focus();
  }

  const isDrawerOpen = () => $("detail-drawer").classList.contains("open");

  function openGeneDrawer(geneSym, focusCancer) {
    const g = INDEX.geneBySym.get(geneSym);
    if (!g) return;
    const gcRows = (INDEX.gcByGene.get(geneSym) || []).slice().sort((a, b) => b.carriers - a.carriers);
    const geneVars = INDEX.varsByGene.get(geneSym) || [];
    const plpVars = geneVars.filter((v) => v.tier === "P/LP").length;
    const vusVars = geneVars.filter((v) => v.tier === "VUS_PRI").length;
    const noSecondHit = "Too few carrier tumors assayed for both LOH and somatic mutation";

    const html = `
      <div style="display:flex;gap:0.5rem;flex-wrap:wrap;margin-bottom:1rem;">
        <button type="button" class="btn btn-sm btn-primary" id="dr-gene-calc">Open ${esc(g.gene)} in Calculator</button>
        <button type="button" class="btn btn-sm" id="dr-gene-vars">Browse ${geneVars.length} Catalog Alleles (${plpVars} P/LP, ${vusVars} Prior. VUS)</button>
      </div>

      <div class="kv-grid">
        <div class="kv-item"><div class="k">Panel Group</div><div class="v">${g.primary_v2 ? `Dominant Risk Gene (${esc(S("n_primary_genes"))})` : g.moi_class_v2 === "AR" ? `Autosomal-Recessive Comparison (${esc(S("n_ar_genes"))})` : "Excluded / Other Panel Gene"}</div></div>
        <div class="kv-item"><div class="k">Predisposition Mechanism &amp; Rule</div><div class="v">${g.mechanism_v2 === "GoF" ? "Gain of Function" : "Loss of Function"}<div style="font-size:0.76rem;color:var(--muted);font-weight:400;margin-top:0.12rem;">${esc(g.allele_rule || MISSING)}</div></div></div>
        <div class="kv-item"><div class="k">ClinGen Gene-Disease Validity</div><div class="v">${esc(g.clingen_cancer_dominant || g.clingen_cancer_recessive || "Not curated by ClinGen cancer panels")}</div></div>
        <div class="kv-item"><div class="k">Clinical Lists &amp; History</div><div class="v">${g.in_acmg_sf ? "ACMG Secondary Findings • " : ""}${g.in_2018_panel ? "In 2018 TCGA Panel" : "Added in 2026 Panel"}</div></div>
      </div>

      <div class="drawer-section">
        <h4>Population Carrier Excess &amp; Tumor Second Hits</h4>
        <div class="kv-grid">
          <div class="kv-item"><div class="k">TCGA Observed vs Population Expected</div><div class="v">${fmtCount(g.tcga_carriers)} observed vs ${fmt(g.gnomad_exp, 1)} expected (${fmtFold(g.burden_rr)}, FDR ${fmtP(g.burden_fdr)})</div></div>
          <div class="kv-item"><div class="k">TCGA Tumor LOH Enrichment</div><div class="v">${fmtRatio(g.loh_obs, g.tcga_loh_n)} tumors (${fmtFold(g.loh_fold)}; WGD-adjusted ${fmtFold(g.loh_wgd_fold)}; FDR ${fmtP(g.loh_fdr)})</div></div>
          <div class="kv-item"><div class="k">TCGA Biallelic Second Hits (LOH or SNV)</div><div class="v">${g.biallelic_obs === undefined ? noSecondHit : `${fmtRatio(g.biallelic_obs, g.carriers_dual)} tumors (${fmtFold(g.biallelic_fold)}; FDR ${fmtP(g.biallelic_fdr)})`}</div></div>
          <div class="kv-item"><div class="k">MSK-IMPACT (${esc(S("n_msk_patients"))} Patients) Wild-Type Loss</div><div class="v">${g.msk_carriers ? `${g.msk_carriers} carriers • ${fmtFold(g.msk_loss_wt_fold)} enrichment (FDR ${fmtP(g.msk_loss_wt_fdr)})` : "Not assayed in MSK-IMPACT or too few carriers"}</div></div>
        </div>
      </div>

      <div class="drawer-section">
        <h4>Tumor RNA &amp; Protein Expression Shifts in Carriers (Adjusted for Copy Number &amp; Purity)</h4>
        <div class="kv-grid">
          <div class="kv-item"><div class="k">Tumor mRNA (RNA-seq)</div><div class="v">${g.rna_cn_adj_sd !== undefined ? `${fmt(g.rna_cn_adj_sd, 2)} SD (n=${fmtCount(g.rna_carriers)}, FDR ${fmtP(g.rna_fdr)})` : "Insufficient carrier tumors"}</div></div>
          <div class="kv-item"><div class="k">Tumor Protein Array (RPPA)</div><div class="v">${g.rppa_cn_adj_sd !== undefined ? `${fmt(g.rppa_cn_adj_sd, 2)} SD (n=${fmtCount(g.rppa_carriers)}, FDR ${fmtP(g.rppa_fdr)})` : "No primary RPPA antibody"}</div></div>
          <div class="kv-item"><div class="k">Mass Spectrometry (CPTAC-TCGA)</div><div class="v">${g.cptac_ms_z !== undefined ? `${fmt(g.cptac_ms_z, 2)} SD (n=${fmtCount(g.cptac_n)}, FDR ${fmtP(g.cptac_fdr)})` : "Insufficient CPTAC carriers"}</div></div>
          <div class="kv-item"><div class="k">Carrier LOH Subtypes (Del / CN / Amp)</div><div class="v">${g.loh_obs ? `${fmtCount(g.del_loh_n)} Deletion / ${fmtCount(g.cn_loh_n)} Copy-Neutral / ${fmtCount(g.amp_loh_n)} Amplified` : MISSING}</div></div>
        </div>
      </div>

      <div class="drawer-section">
        <h4>Breakdown by Cancer Type (${gcRows.length} cancer types with carriers)</h4>
        ${
          gcRows.length
            ? `<div class="table-wrap" style="max-height:260px"><table>
                <thead><tr><th>Cancer</th><th class="num">Observed Carriers</th><th class="num">Pop. Expected</th><th class="num">Excess FDR</th><th class="num">Tumor 2nd Hits</th><th class="num">2nd-Hit FDR</th></tr></thead>
                <tbody>
                  ${gcRows
                    .map(
                      (c) => `<tr style="${focusCancer === c.cancer ? "background:var(--accent-soft);" : ""}">
                      <td><strong>${esc(c.cancer)}</strong> <span style="color:var(--muted);font-size:0.73rem;">${esc(ATLAS.meta.cancer_names[c.cancer] || "")}</span></td>
                      <td class="num">${c.carriers}/${c.n_cases} (${(c.carrier_freq * 100).toFixed(1)}%)</td>
                      <td class="num">${fmt(c.expected_gnomad, 2)}</td>
                      <td class="num">${fmtP(c.fdr_gnomad)}</td>
                      <td class="num">${isMissing(c.biallelic_obs) || isMissing(c.carriers_dual) ? MISSING : `${fmtRatio(c.biallelic_obs, c.carriers_dual)} (${fmtFold(c.biallelic_fold, 1)})`}</td>
                      <td class="num">${fmtP(c.biallelic_fdr)}</td>
                    </tr>`
                    )
                    .join("")}
                </tbody>
              </table></div>`
            : `<p class="sub">This gene is outside the ${esc(S("n_primary_genes"))} dominant genes or has 0 qualifying carriers.</p>`
        }
      </div>
    `;

    openDrawer("Hereditary Cancer Panel Gene Profile", g.gene, g.basis_v2 || "", html);
    $("dr-gene-calc").addEventListener("click", () => {
      closeDrawer();
      jumpGeneToCalc(g.gene, focusCancer || gcRows[0]?.cancer || null);
    });
    $("dr-gene-vars").addEventListener("click", () => {
      closeDrawer();
      filterVariantsByGene(g.gene);
    });
  }

  function openVariantDrawer(v) {
    const critBadges = (v.acmg_criteria || "")
      .split(/[&,]/)
      .filter(Boolean)
      .map((c) => `<span class="badge ${c.startsWith("B") ? "b-ben" : "b-plp"}" style="margin-right:0.3rem;margin-bottom:0.25rem;">${esc(c)}</span>`)
      .join("");

    const suppressed = v.carriers_bin === "1-2";
    const evHtml = suppressed
      ? `<p class="sub">Per-variant tumor evidence flags are withheld for alleles carried by 1-2 patients to prevent participant re-identification.</p>`
      : `<div class="kv-grid">
          <div class="kv-item"><div class="k">Carrier Excess Above gnomAD</div><div class="v">${esc(v.E_freq ?? MISSING)}</div></div>
          <div class="kv-item"><div class="k">Tumor LOH Enrichment</div><div class="v">${esc(v.E_loh ?? MISSING)}</div></div>
          <div class="kv-item"><div class="k">Reduced Tumor RNA</div><div class="v">${esc(v.E_expr ?? MISSING)}</div></div>
          <div class="kv-item"><div class="k">Somatic Second Hit</div><div class="v">${esc(v.E_som ?? MISSING)} (Total lines: ${esc(v.n_evidence ?? MISSING)})</div></div>
        </div>`;

    const html = `
      <div style="display:flex;gap:0.5rem;flex-wrap:wrap;margin-bottom:1rem;">
        <button type="button" class="btn btn-sm btn-primary" id="dr-var-calc">Score ${esc(v.gene)} Tumor Evidence in Calculator</button>
        <button type="button" class="btn btn-sm" id="dr-var-gene">View ${esc(v.gene)} Gene Summary</button>
      </div>

      <div class="kv-grid">
        <div class="kv-item"><div class="k">GRCh38 Coordinate</div><div class="v mono">${esc(v.variant_id_grch38 || MISSING)}</div></div>
        <div class="kv-item"><div class="k">GRCh37 (hg19) Coordinate</div><div class="v mono">${esc(v.variant_id_grch37 || MISSING)}</div></div>
        <div class="kv-item"><div class="k">MANE Select Transcript</div><div class="v mono">${esc(v.transcript || MISSING)}</div></div>
        <div class="kv-item"><div class="k">Consequence &amp; NMD Fate</div><div class="v">${esc(cleanLabel(v.consequence) || MISSING)} &bull; <span class="mono">${esc(cleanLabel(v.mane_nmd_class) || MISSING)}</span></div></div>
      </div>

      <div class="drawer-section">
        <h4>Primary Classification (Data S1) vs Updated Points Track (Data S2)</h4>
        <div class="kv-grid">
          <div class="kv-item"><div class="k">Primary Classification &amp; Basis</div><div class="v">${esc(TIER_LABELS[v.tier] || v.tier)}<div style="font-size:0.74rem;color:var(--muted);font-weight:400;">${esc(TIER_BASIS_LABELS[v.tier_basis] || cleanLabel(v.tier_basis) || MISSING)}</div></div></div>
          <div class="kv-item"><div class="k">Updated Track Points &amp; Sub-Tier</div><div class="v">${fmtCount(v.svc_v4_points_vcep_am_mave)} points &bull; ${esc(v.svc_v4_subtier || MISSING)}</div></div>
          <div class="kv-item"><div class="k">ClinVar Status</div><div class="v">${esc(cleanLabel(v.clinvar_sig) || "Not in ClinVar")}<div style="font-size:0.74rem;color:var(--muted);font-weight:400;">${esc(cleanLabel(v.clinvar_review))}</div></div></div>
          <div class="kv-item"><div class="k">TCGA Carrier Bin &amp; 2018 Table</div><div class="v"><strong>${esc(v.carriers_bin)}</strong> carriers &bull; ${v.in_2018_catalog ? `2018: ${esc(v.class_2018)}` : "Added in 2026"}</div></div>
        </div>
        <div style="margin-top:0.4rem;">
          <span style="font-size:0.75rem;color:var(--muted);font-weight:650;margin-right:0.4rem;">Automated ACMG Engine Call (${esc(v.acmg || MISSING)}):</span>
          ${critBadges || '<span class="sub">No pathogenic/benign criteria triggered</span>'}
        </div>
      </div>

      <div class="drawer-section">
        <h4>Population Frequency, Computational AI, Functional Assays &amp; 3D Protein Burial</h4>
        <div class="kv-grid">
          <div class="kv-item"><div class="k">gnomAD v4.1 Max Allele Freq</div><div class="v mono">${esc(fmtAf(v.gnomad_max_af))}</div></div>
          <div class="kv-item"><div class="k">AlphaMissense (PP3/BP4 Weight)</div><div class="v">${fmt(v.alphamissense_score, 3)} (${v.alphamissense_pp3_bp4_pts !== undefined ? signed(v.alphamissense_pp3_bp4_pts) + " pts" : MISSING})</div></div>
          <div class="kv-item"><div class="k">REVEL &amp; SpliceAI Scores</div><div class="v">REVEL ${fmt(v.revel, 3)} &bull; SpliceAI ${fmt(v.spliceai_max, 2)}</div></div>
          <div class="kv-item"><div class="k">MaveDB Experimental Assay</div><div class="v">${v.mave_call ? `${esc(cleanLabel(v.mave_call))} (z = ${fmt(v.mave_damage_z, 2)}; ${isMissing(v.mave_ps3_bs3_pts) ? MISSING : signed(v.mave_ps3_bs3_pts)} pts)` : "Not assayed in MaveDB"}</div></div>
          <div class="kv-item"><div class="k">3D Structural Burial (AlphaFold/PDB)</div><div class="v">${esc(cleanLabel(v.alphafold_burial_class) || MISSING)} ${v.alphafold_contacts_10A !== undefined ? `(${v.alphafold_contacts_10A} Cβ neighbors &lt;10Å)` : ""}</div></div>
          <div class="kv-item"><div class="k">AlphaFold Local Confidence</div><div class="v">${v.alphafold_plddt !== undefined ? `pLDDT ${fmt(v.alphafold_plddt, 1)}` : MISSING}</div></div>
        </div>
      </div>

      <div class="drawer-section">
        <h4>Cohort Tumor Evidence Summary (Recurrent Variants &ge;3 Carriers)</h4>
        ${evHtml}
      </div>
    `;

    openDrawer(
      `Reclassified Germline Allele (${v.gene})`,
      `${v.gene} ${v.hgvsp_one_letter || (v.hgvsc || "").split(":").pop() || v.variant_id_grch38}`,
      v.hgvsc || "",
      html
    );
    $("dr-var-calc").addEventListener("click", async () => {
      closeDrawer();
      const cons = v.consequence || "";
      $("c-conseq").value = cons.includes("missense") && !LOF_CONSEQUENCE.test(cons) ? "missense" : "lof";
      await jumpGeneToCalc(v.gene, null);
    });
    $("dr-var-gene").addEventListener("click", () => openGeneDrawer(v.gene));
  }

  const joinList = (xs) => (xs.length < 3 ? xs.join(" and ") : `${xs.slice(0, -1).join(", ")} and ${xs[xs.length - 1]}`);

  // "+1 pt at <10% and 10-20% background LOH; 0 pt at ..." for one kind of LOH finding ("seg" or "wt")
  function describeBinPoints(kind) {
    const C = CALC();
    const runs = [];
    for (const bin of C.bins) {
      const pts = C.points[bin][kind];
      const last = runs[runs.length - 1];
      if (last && last.pts === pts) last.bins.push(bin);
      else runs.push({ pts, bins: [bin] });
    }
    return runs.map((r) => `${fmtPts(r.pts)} at ${joinList(r.bins)} background LOH`).join("; ");
  }

  function openMethodsDrawer() {
    if (!ATLAS) return;
    const C = CALC();
    const hr = ATLAS.meta.hr_core_genes.join(", ");
    const mmr = ATLAS.meta.mmr_genes.join(", ");
    const epi = ATLAS.meta.epi_genes.join(", ");
    const [capLo, capHi] = C.scheme.cap;
    const html = `
      <div class="drawer-section" style="margin-top:0;padding-top:0;border-top:none;">
        <h4>What Is in This Resource - and What Is Withheld for Privacy</h4>
        <p class="sub" style="color:var(--text-2);font-size:0.86rem;">
          This portal presents aggregate results from the 2026 reanalysis of ${esc(S("n_cases"))} adult cancer cases from The Cancer Genome Atlas
          (originally Huang et al., <em>Cell</em> 173:355, 2018). Individual patient genotypes remain under controlled dbGaP access
          (<code>phs000178</code>). No file here contains a patient barcode. The number of TCGA carriers of a single variant is reported only as a bin
          (<code>1-2</code>, <code>3-4</code> or <code>5+</code>), and per-variant tumor flags are withheld for variants with 1-2 carriers.
          Counts per gene and per gene and cancer type are exact aggregate counts. All scores are for research use only
          and are not clinical diagnostic classifications.
        </p>
      </div>
      <div class="drawer-section">
        <h4>Why gnomAD v4.1 Is a Population Reference, Not a Direct Control Group</h4>
        <p class="sub" style="color:var(--text-2);font-size:0.86rem;">
          TCGA and gnomAD v4.1 were sequenced and variant-called separately. To avoid technical bias, variants on both sides
          are annotated on the single MANE Select transcript per gene, classified by the same ACMG/AMP engine, filtered by each gene's mechanism of action,
          and matched on genetic ancestry. Observed-to-expected carrier ratios in ${esc(S("n_ar_genes"))} autosomal-recessive comparison genes calibrate residual calling sensitivity.
        </p>
      </div>
      <div class="drawer-section">
        <h4>How the Tumor-Evidence Point Scheme Works (${signed(capLo)} to ${signed(capHi)} Points)</h4>
        <p class="sub" style="color:var(--text-2);font-size:0.84rem;">
          The calculator reproduces the point model that was validated in the paper (analysis A10c). Each weight is the ACMG SVC v4.0 point value of a calibrated
          likelihood ratio (Supporting &ge; ${C.thresholds.supporting}, Moderate &ge; ${C.thresholds.moderate}, Strong &ge; ${C.thresholds.strong}; the confidence interval has to support the level).
        </p>
        <ul style="padding-left:1.15rem;font-size:0.84rem;color:var(--text-2);display:flex;flex-direction:column;gap:0.45rem;">
          <li><strong>${esc(fmtPts(C.scheme.pathway_pts))} (Moderate Pathogenic)</strong>: core HR gene (${esc(hr)}) with locus LOH <em>plus</em> an HR mutational signature (ID6/SBS3 &ge; ${esc(S("call_hr_sig_z"))} SD) or a high HRD score (&ge; ${esc(S("call_hrd_z"))} SD); or canonical MMR gene (${esc(mmr)}) with MSI-H (&ge; ${esc(S("call_mmr_hp"))} homopolymer indels) or an MMR substitution signature (&ge; ${esc(S("call_mmr_z"))} SD). This counts as the maximum with the LOH points, not as a sum.</li>
          <li><strong>Background-gated LOH</strong>: unphased segment LOH scores ${esc(describeBinPoints("seg"))}. Allele-specific loss of the normal copy (validated in ${esc(S("n_msk_patients"))} MSK-IMPACT patients) scores ${esc(describeBinPoints("wt"))}.</li>
          <li><strong>${esc(fmtPts(C.scheme.protein_pts))} (Missense Protein Loss)</strong>: copy-number- and purity-adjusted tumor protein reduction (&le; &minus;${esc(S("call_rppa_z"))} SD on RPPA/MS) for missense substitutions (LR = ${fmt(C.criteria.rppa.missense.lr_pos, 2)}).</li>
          <li><strong>0 pt Gate (Promoter Methylation)</strong>: somatic promoter hypermethylation of ${esc(epi)} explains LOH and repair deficiency somatically, resetting the positive LOH and pathway points to 0 without subtracting a point.</li>
          <li><strong>${esc(fmtPts(C.scheme.negative_hr_pts))} (Benign-Leaning Evidence)</strong>: core HR carrier tumor without locus LOH whose HR phenotype was <em>measured low</em> (HRD &lt; ${esc(S("call_hrd_low_z"))} SD and ID6 &lt; ${esc(S("call_id6_low_z"))} SD; missense LR&minus; = ${fmt(C.criteria.hr_loh_sig.missense.lr_neg, 2)}). If the HR phenotype was not assessed, no point is applied.</li>
          <li><strong>Loss of the inherited variant copy</strong> (normal copy retained) is shown for information (MSK-IMPACT pooled LR = ${fmt(C.lr_pooled.mut.lr, 2)}) but carries no points in this scheme.</li>
        </ul>
      </div>
    `;
    openDrawer("Guide & Methodology", "How This Atlas & Calculator Work", "2026 TCGA PanCanAtlas Germline Reanalysis", html);
  }

  // ---------- Initialization ----------
  // Stop with a precise message when the bundle does not match what this file reads
  function validateBundle(b) {
    if (!b || typeof b !== "object" || !b.meta) throw new Error("the bundle is not a data-atlas object");
    const problems = [];
    const need = (obj, keys, where) => {
      for (const k of keys) if (!obj || !(k in obj)) problems.push(`${where}${k}`);
    };
    need(b.meta, BUNDLE_CONTRACT.meta, "meta.");
    need(b, BUNDLE_CONTRACT.top, "");
    if (!problems.length) {
      need(b.meta.schemas, BUNDLE_CONTRACT.schemas, "meta.schemas.");
      need(b.meta.calculator, BUNDLE_CONTRACT.calculator, "meta.calculator.");
      need(b.meta.exome_loh_atlas, BUNDLE_CONTRACT.exome_loh_atlas, "meta.exome_loh_atlas.");
    }
    for (const [name, fields] of Object.entries(BUNDLE_CONTRACT.blocks)) {
      const rows = b[name];
      if (!Array.isArray(rows) || !rows.length) {
        problems.push(`${name} (missing or empty)`);
        continue;
      }
      for (const f of fields) if (!rows.some((r) => Object.hasOwn(r, f))) problems.push(`${name}.${f}`);
    }
    if (!problems.length) {
      const C = b.meta.calculator;
      for (const bin of C.bins) {
        if (!C.points[bin] || !C.lr.seg[bin] || !C.lr.wt[bin] || !C.lr.mut[bin]) problems.push(`meta.calculator (stratum ${bin})`);
      }
      if (C.bin_edges.length !== C.bins.length - 1) problems.push("meta.calculator.bin_edges");
      // A gene with a carrier-excess FDR carries its observed and expected carrier counts too (the heatmap and the gene table subtract them)
      if (!b.genes.filter((g) => g.burden_fdr !== undefined).every((g) => Number.isFinite(g.tcga_carriers) && Number.isFinite(g.gnomad_exp))) {
        problems.push("genes.tcga_carriers or genes.gnomad_exp (a gene with a carrier-excess FDR but no counts)");
      }
      if (!b.gene_cancer_cells.every((c) => Number.isFinite(c.carriers) && Number.isFinite(c.carrier_freq))) problems.push("gene_cancer_cells.carriers or carrier_freq");
    }
    if (problems.length) {
      const shown = problems.slice(0, 6).join(", ");
      throw new Error(`the data bundle does not match this page (missing: ${shown}${problems.length > 6 ? ` and ${problems.length - 6} more` : ""}); rebuild it with portal/build_portal_data.py`);
    }
  }

  function buildIndexes() {
    INDEX.geneBySym.clear();
    INDEX.gcByGene.clear();
    INDEX.varsByGene.clear();
    INDEX.cancerIdx.clear();
    ATLAS.meta.cancers.forEach((c, idx) => INDEX.cancerIdx.set(c, idx));
    INDEX.hrSet = new Set(ATLAS.meta.hr_core_genes);
    INDEX.mmrSet = new Set(ATLAS.meta.mmr_genes);
    INDEX.epiSet = new Set(ATLAS.meta.epi_genes);
    CELL = Object.fromEntries(ATLAS.meta.schemas.loh_lookup_cell.map((name, i) => [name, i]));
    const needed = ["n_tumors", "any_loh_rate", "del_loh_rate", "cn_loh_rate", "amp_loh_rate", "mean_total_cn", "loh_bg_bin"];
    const lacking = needed.filter((n) => !(n in CELL));
    if (lacking.length) throw new Error(`the LOH lookup cells lack the field(s) ${lacking.join(", ")}`);

    for (const g of ATLAS.genes) INDEX.geneBySym.set(g.gene, g);
    for (const c of ATLAS.gene_cancer_cells) {
      let arr = INDEX.gcByGene.get(c.gene);
      if (!arr) {
        arr = [];
        INDEX.gcByGene.set(c.gene, arr);
      }
      arr.push(c);
    }
    for (const v of ATLAS.variants) {
      let arr = INDEX.varsByGene.get(v.gene);
      if (!arr) {
        arr = [];
        INDEX.varsByGene.set(v.gene, arr);
      }
      arr.push(v);
    }
  }

  // Tooltips of the headline cards: they state which comparison each number is (the numbers themselves are in index.html)
  const KPI_TIPS = {
    cases: "{n_pancan_cases} PanCanAtlas germline cases minus {n_excluded_cases} cases whose \"normal\" sample is a primary tumor",
    carriers:
      "{n_carriers} of {n_cases} patients ({carrier_pct}%) carry a P/LP allele in the {n_primary_genes} dominant genes, against {expected_carriers} expected carriers ({expected_pct}%) from ancestry-matched gnomAD v4.1 exomes classified by the same rules. Raw excess {excess_raw_per_100} per 100 patients; {excess_cal_per_100} per 100 after calibrating with the {n_ar_genes} autosomal-recessive comparison genes.",
    variants: "All prioritized P/LP, off-mechanism P/LP and prioritized VUS alleles of the de-identified catalog (Data S2, {n_variants} alleles)",
    genes: "ABSOLUTE copy-number LOH frequencies for {n_exome_pairs} gene and cancer-type pairs",
    msk: "Independent clinical replication of allele-specific LOH likelihood ratios ({n_msk_calls} germline observations from {n_msk_patients} patients)",
    recall:
      "Sensitivity for ClinVar (>=2 star) pathogenic missense variants in the {n_mave_primary_genes} dominant genes with MaveDB assays: {recall_t4_mave16}% with the updated track against {recall_t1_mave16}% ({tp_t1_mave16}/{plp_mave16}) with the baseline engine in the same genes, with {fp_mave16} of {blb_mave16} benign missense variants called pathogenic. Across all {n_primary_genes} dominant genes: {recall_t4_all}% against {recall_t1_all}%.",
  };

  function renderKpiTips() {
    document.querySelectorAll("[data-kpi]").forEach((el) => {
      const tip = KPI_TIPS[el.dataset.kpi];
      if (!tip) throw new Error(`index.html has the unknown headline card '${el.dataset.kpi}'`);
      el.setAttribute("title", renderTemplate(tip));
    });
  }

  function exportDataS3() {
    const schemas = ATLAS.meta.schemas;
    const rows = [];
    for (const g of Object.keys(ATLAS.loh_wgd_lookup).sort()) {
      const locus = ATLAS.gene_loci[g];
      if (!locus) throw new Error(`the bundle has no locus for ${g}`);
      for (const c of ATLAS.meta.cancers) {
        const strata = ATLAS.loh_wgd_lookup[g][c];
        if (!strata) continue;
        for (const w of ["all", "WGD_0", "WGD_ge1"]) {
          const e = strata[w];
          if (!e) continue;
          const row = { gene: g, chrom37: locus[0], pos37_mid: locus[1], cancer: c, wgd_stratum: w };
          for (const name of schemas.loh_lookup_cell) row[name] = e[CELL[name]];
          rows.push(row);
        }
      }
    }
    downloadTSV("DataS3_panel_loh_wgd_lookup_2026.tsv", schemas.data_s3_columns, rows);
  }

  function exportExomeGene() {
    const row = getExomeRow(STATE.exomeSelectedGene);
    if (!row) return;
    const outRows = [];
    EXOME.cancers.forEach((c, idx) => {
      const cell = row.cells[idx];
      if (!cell) return;
      const loc = exomeLocus(cell);
      const p = binPoints(loc.bgBin);
      outRows.push({
        gene: row.gene, chrom37: row.chrom, pos37_mid: row.mid, cancer: c, n_tumors: loc.nTum,
        any_loh_rate: loc.anyRate.toFixed(4), del_loh_rate: loc.delRate.toFixed(4), cn_loh_rate: loc.cnRate.toFixed(4),
        amp_loh_rate: loc.ampRate.toFixed(4), mean_total_cn: loc.meanCn.toFixed(2), loh_bg_bin: loc.bgBin,
        acmg_v4_pts_segment_loh: p.seg, acmg_v4_pts_loss_of_wt: p.wt,
      });
    });
    if (!outRows.length) return;
    downloadTSV(`TCGA_LOH_by_cancer_${row.gene}.tsv`, Object.keys(outRows[0]), outRows);
  }

  async function copyLink() {
    syncUrlHash();
    try {
      await navigator.clipboard.writeText(window.location.href);
      showToast("Copied direct link to clipboard");
    } catch (_e) {
      showToast("Could not copy automatically; the link is in the address bar");
    }
  }

  function bindEvents() {
    document.querySelectorAll(".tab-btn").forEach((btn) => btn.addEventListener("click", () => switchTab(btn.dataset.tab)));

    $("btn-share").addEventListener("click", copyLink);
    $("btn-methods").addEventListener("click", openMethodsDrawer);
    $("drawer-close").addEventListener("click", closeDrawer);
    $("drawer-backdrop").addEventListener("click", closeDrawer);

    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") closeDrawer();
      if (e.key === "/" && !isDrawerOpen() && !["INPUT", "TEXTAREA", "SELECT"].includes(document.activeElement?.tagName)) {
        e.preventDefault();
        if (STATE.tab === "genes") $("g-search").focus();
        else if (STATE.tab === "variants") $("v-search").focus();
        else if (STATE.tab === "exome") $("ex-search").focus();
        else if (STATE.tab === "calc" && STATE.calcScope === "exome") $("c-exome-input").focus();
      }
    });

    // Calculator controls
    $("scope-panel-btn").addEventListener("click", () => setCalcScope("panel"));
    $("scope-exome-btn").addEventListener("click", () => setCalcScope("exome"));
    $("c-exome-input").addEventListener(
      "input",
      debounce((e) => {
        populateExomeDatalist(e.target.value);
        STATE.calcExomeGene = e.target.value.trim().toUpperCase();
        updateCalc();
      }, 80)
    );
    ["c-gene", "c-cancer", "c-wgd", "c-conseq", "c-loh", "c-hr", "c-mmrsig", "c-prot", "c-epi"].forEach((id) => {
      $(id).addEventListener("change", () => {
        document.querySelectorAll("[data-preset]").forEach((p) => p.classList.remove("active"));
        updateCalc();
      });
    });

    document.querySelectorAll("[data-preset]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        const p = PRESETS[btn.dataset.preset];
        if (!p) return;
        document.querySelectorAll("[data-preset]").forEach((b) => b.classList.toggle("active", b === btn));
        await setCalcScope(p.scope);
        $("c-gene").value = p.gene;
        $("c-cancer").value = p.cancer;
        $("c-wgd").value = p.wgd;
        $("c-conseq").value = p.conseq;
        $("c-loh").value = p.loh;
        $("c-hr").value = p.hr;
        $("c-mmrsig").checked = p.mmr;
        $("c-prot").checked = p.prot;
        $("c-epi").checked = p.epi;
        updateCalc();
      });
    });

    $("btn-calc-reset").addEventListener("click", async () => {
      document.querySelectorAll("[data-preset]").forEach((p) => p.classList.remove("active"));
      STATE.tumorQueue = [];
      resetCalcInputs();
      await setCalcScope("panel");
    });

    // Gene Atlas controls
    $("g-search").addEventListener("input", debounce(renderGenes, 80));
    $("g-filter").addEventListener("change", renderGenes);
    $("btn-viz-cancers").addEventListener("click", () => setGeneViz("cancers"));
    $("btn-viz-heatmap").addEventListener("click", () => setGeneViz("heatmap"));
    $("btn-export-genes").addEventListener("click", () => {
      const rows = sortRows(getFilteredGenes(), STATE.geneSort);
      downloadTSV("PanCanGermline2026_genes_filtered.tsv", ATLAS.meta.schemas.gene_columns, rows);
    });

    // Variant Catalog controls
    $("v-search").addEventListener(
      "input",
      debounce(() => {
        STATE.varPage = 1;
        renderVariants();
      }, 80)
    );
    ["v-tier", "v-set", "v-svcv4", "v-extra"].forEach((id) => {
      $(id).addEventListener("change", () => {
        STATE.varPage = 1;
        renderVariants();
      });
    });
    $("v-pagesize").addEventListener("change", (e) => {
      STATE.varPageSize = Number(e.target.value);
      STATE.varPage = 1;
      renderVariants();
    });
    $("v-prev").addEventListener("click", () => {
      if (STATE.varPage > 1) {
        STATE.varPage--;
        renderVariants();
      }
    });
    $("v-next").addEventListener("click", () => {
      STATE.varPage++;
      renderVariants();
    });
    $("btn-var-reset").addEventListener("click", () => {
      resetVariantFilters();
      renderVariants();
    });
    $("btn-export-filtered-vars").addEventListener("click", () =>
      downloadTSV("PanCanGermline2026_variants_filtered.tsv", ATLAS.meta.schemas.data_s2_columns, STATE.varFiltered)
    );
    $("btn-dl-datas2").addEventListener("click", () =>
      downloadTSV("DataS2_variant_atlas_2026_enriched.tsv", ATLAS.meta.schemas.data_s2_columns, ATLAS.variants)
    );

    // All-gene LOH controls
    const resetExomePage = () => {
      STATE.exomePage = 1;
      renderExomeTab();
    };
    $("ex-search").addEventListener("input", debounce(resetExomePage, 80));
    ["ex-chrom", "ex-cancer", "ex-bin"].forEach((id) => $(id).addEventListener("change", resetExomePage));
    $("ex-prev").addEventListener("click", () => {
      if (STATE.exomePage > 1) {
        STATE.exomePage--;
        renderExomeTab();
      }
    });
    $("ex-next").addEventListener("click", () => {
      STATE.exomePage++;
      renderExomeTab();
    });
    $("btn-exome-to-calc").addEventListener("click", () =>
      jumpGeneToCalc(STATE.exomeSelectedGene, $("ex-cancer").value !== "pan" ? $("ex-cancer").value : null)
    );
    $("btn-exome-export").addEventListener("click", exportExomeGene);

    // Benchmarks & Downloads controls
    $("bench-subtable-mode").addEventListener("change", renderBenchSubtable);
    $("dl-btn-s1").addEventListener("click", () => downloadTSV("DataS1_variant_catalog.tsv", ATLAS.meta.schemas.data_s1_columns, ATLAS.variants));
    $("dl-btn-s2").addEventListener("click", () =>
      downloadTSV("DataS2_variant_atlas_2026_enriched.tsv", ATLAS.meta.schemas.data_s2_columns, ATLAS.variants)
    );
    $("dl-btn-s3").addEventListener("click", exportDataS3);
    $("dl-btn-genes").addEventListener("click", () =>
      downloadTSV("PanCanGermline2026_genes.tsv", ATLAS.meta.schemas.gene_columns, ATLAS.genes)
    );
  }

  // Gene-cancer pairs with a significant excess of tumor second hits; the bundle keeps the order of the results table, the page ranks them
  function renderSecondHitTable() {
    renderSortableTable(
      "gc-table",
      [
        { label: "Gene", sortKey: "gene", render: (r) => `<strong>${esc(r.gene)}</strong>` },
        { label: "Cancer Type", sortKey: "cancer", render: (r) => `${esc(r.cancer)} <span style="color:var(--muted);font-size:0.74rem;">${esc(ATLAS.meta.cancer_names[r.cancer] || "")}</span>` },
        { label: "Biallelic Tumors", sortKey: "biallelic_obs", num: true, tip: "Carrier tumors with a second hit (LOH or somatic mutation) over carrier tumors assayed for both", render: (r) => fmtRatio(r.biallelic_obs, r.carriers_dual) },
        { label: "Fold Enrichment", sortKey: "biallelic_fold", num: true, render: (r) => fmtFold(r.biallelic_fold) },
        { label: "FDR", sortKey: "biallelic_fdr", num: true, render: (r) => fmtP(r.biallelic_fdr) },
      ],
      sortRows(ATLAS.lineage_second_hits_fdr10, STATE.secondHitSort),
      STATE.secondHitSort,
      renderSecondHitTable,
      (r) => openGeneDrawer(r.gene, r.cancer)
    );
  }

  // Filter menu of the all-gene tab: one entry per background stratum with the points the bundle assigns to it
  function populateBinFilter() {
    const C = CALC();
    $("ex-bin").innerHTML =
      `<option value="all">All Background LOH Levels</option>` +
      C.bins
        .map((bin) => {
          const p = binPoints(bin);
          const rule = p.seg === 0 && p.wt === 0 ? "Uninformative: 0 pts" : `Segment ${fmtPts(p.seg)} / Wild-Type Loss ${fmtPts(p.wt)}`;
          return `<option value="${esc(bin)}">${esc(bin)} Background LOH (${esc(rule)})</option>`;
        })
        .join("");
    $("exome-points-rule").textContent = `unphased segment LOH scores ${describeBinPoints("seg")}; allele-specific loss of the normal copy scores ${describeBinPoints("wt")}.`;
  }

  function renderStaticTables() {
    renderSecondHitTable();

    renderSortableTable(
      "msk-lin-table",
      [
        { label: "Gene & Cancer Lineage", key: "discovery" },
        { label: "MSK Carriers", num: true, key: "msk_carriers" },
        { label: "Wild-Type Copy Lost", num: true, render: (r) => `${r.loss_wt_n}/${r.msk_carriers} (${(r.loss_wt_rate * 100).toFixed(0)}%)` },
        { label: "Fold Enrichment", num: true, render: (r) => fmtFold(r.loss_wt_fold) },
        { label: "p-value", num: true, render: (r) => fmtP(r.p_loss_wt) },
      ],
      ATLAS.msk_lineage_replication
    );

    renderSortableTable(
      "eng-table",
      [
        { label: "Variant Group", render: (r) => esc(benchConseqLabel(r.consequence)) },
        { label: "Classification Track", render: (r) => esc(TRACK_LABELS[r.track] || cleanLabel(r.track)) },
        { label: "Sensitivity (Recall)", num: true, render: (r) => `<strong>${(r.sensitivity * 100).toFixed(1)}%</strong> (${r.tp}/${r.clinvar_plp})` },
        { label: "Benign False-Pos. Rate", num: true, render: (r) => `${(r.fpr_blb * 100).toFixed(2)}% (${r.fp_blb}/${r.clinvar_blb})` },
        { label: "Precision", num: true, render: (r) => `${(r.precision_vs_blb * 100).toFixed(2)}%` },
      ],
      ATLAS.engine_benchmark
    );

    renderSortableTable(
      "val-table",
      [
        { label: "Validation Benchmark", render: (r) => esc(r.benchmark.replace("In-sample:", "TCGA:").replace("Out-of-time ClinVar 2018->2026:", "Post-2018 ClinVar:")) },
        { label: "Pathogenic / Benign n", num: true, render: (r) => `${r.n_pos} / ${r.n_neg}` },
        { label: "Within-Gene MH LR (≥+2 pts)", num: true, render: (r) => `<strong>${fmt(r.mh_gene_lr_ge2pts, 2)}</strong> (${fmt(r.mh2_lo, 2)}-${fmt(r.mh2_hi, 2)})` },
        { label: "Unadjusted LR", num: true, render: (r) => fmt(r.lr_ge2pts, 2) },
        { label: "ROC AUC", num: true, render: (r) => fmt(r.auc, 3) },
      ],
      ATLAS.acmg_v4_validation
    );

    renderSortableTable(
      "msklr-table",
      [
        {
          label: "Tumor Zygosity Measure",
          render: (r) =>
            r.metric.startsWith("Allele-specific Loss_of_WT")
              ? "Wild-Type Copy Lost (Variant Kept)"
              : r.metric.startsWith("Allele-specific Loss_of_Mut")
              ? "Variant Copy Lost (Wild-Type Kept)"
              : "Unphased Segment LOH (Either Copy)",
        },
        { label: "Background LOH Stratum", render: (r) => esc(r.stratum.replace("bg LOH ", "Background LOH ")) },
        { label: "Likelihood Ratio (95% CI)", num: true, render: (r) => `<strong>${fmt(r.lr, 2)}</strong> (${fmt(r.ci_lo, 2)}-${fmt(r.ci_hi, 2)})` },
        { label: "Rate in P/LP", num: true, render: (r) => fmtPct(r.plp_rate) },
        { label: "Rate in Non-P/LP", num: true, render: (r) => fmtPct(r.ctrl_rate) },
      ],
      ATLAS.msk_lr_replication
    );
  }

  // Everything that needs the bundle; the address-bar permalink is restored last
  async function startApp(initialHash) {
    buildIndexes();
    fillStatText();
    renderKpiTips();
    populateBinFilter();

    $("c-gene").innerHTML = Object.keys(ATLAS.loh_wgd_lookup)
      .sort()
      .map((g) => `<option value="${esc(g)}">${esc(g)}</option>`)
      .join("");
    $("c-cancer").innerHTML = ATLAS.meta.cancers
      .map((c) => `<option value="${esc(c)}">${esc(c)} - ${esc(ATLAS.meta.cancer_names[c] || c)}</option>`)
      .join("");
    resetCalcInputs();
    applyScopeToggle();

    renderStaticTables();
    renderBenchSubtable();
    renderGenes();
    renderVariants();
    updateCalc();

    // Restore the permalink first and only then let the page write the address bar, so a link is never overwritten
    await applyUrlHash(initialHash);
    STATE.hashSync = true;
    window.addEventListener("hashchange", async () => {
      STATE.hashSync = false;
      try {
        await applyUrlHash(window.location.hash);
      } finally {
        STATE.hashSync = true;
      }
    });
    syncUrlHash();
  }

  // <html data-app-state> says where the start-up is: "loading", "ready" or "error" (tests and browser automation wait for it)
  const setAppState = (state) => document.documentElement.setAttribute("data-app-state", state);

  async function init() {
    const initialHash = window.location.hash;
    initTheme();
    bindEvents();
    try {
      const resp = await fetch("data/atlas_bundle.json");
      if (!resp.ok) throw new Error(`HTTP ${resp.status} for data/atlas_bundle.json`);
      const bundle = await resp.json();
      validateBundle(bundle);
      ATLAS = bundle;
    } catch (err) {
      $("calc-out").innerHTML = `<p style="color:var(--rose);font-weight:700;">Unable to load the atlas data bundle (${esc(err.message)}).</p>
        <p class="sub">Serve the <code>portal/</code> folder over HTTP (for example <code>python3 -m http.server -d portal 8080</code>) or deploy directly to Vercel.</p>`;
      setAppState("error");
      return;
    }
    try {
      await startApp(initialHash);
      setAppState("ready");
    } catch (err) {
      console.error(err);
      $("calc-out").innerHTML = `<p style="color:var(--rose);font-weight:700;">The atlas data loaded, but the page could not finish starting (${esc(err.message)}).</p>
        <p class="sub">Reload the page. If this message stays, please report it together with the text above.</p>`;
      setAppState("error");
    }
  }

  init();
})();
