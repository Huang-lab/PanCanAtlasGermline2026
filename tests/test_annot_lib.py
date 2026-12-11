from annot_lib import (clinvar_class, clinvar_parts, final_tier, has_moderate_or_stronger, max_af, review_stars,
                       spliceai_max)


def test_clinvar_class_collapses_combined_values():
    assert clinvar_class("Pathogenic") == "P"
    assert clinvar_class("Pathogenic/Likely_pathogenic") == "P"
    assert clinvar_class("Likely_pathogenic") == "LP"
    assert clinvar_class("Benign/Likely_benign") == "B"
    assert clinvar_class("Likely_benign") == "LB"
    assert clinvar_class("Uncertain_significance") == "VUS"
    assert clinvar_class("Conflicting_classifications_of_pathogenicity") == "conflicting"
    assert clinvar_class("") == ""
    assert clinvar_class("drug_response") == "other"


def test_review_stars():
    assert review_stars("practice_guideline") == 4
    assert review_stars("reviewed_by_expert_panel") == 3
    assert review_stars("criteria_provided%2C_multiple_submitters%2C_no_conflicts") == 2
    assert review_stars("criteria_provided,_single_submitter") == 1
    assert review_stars("no_assertion_criteria_provided") == 0


def test_two_star_clinvar_pathogenic_is_plp_even_if_engine_says_vus():
    assert final_tier("VUS", "PM2_Supporting", "Pathogenic", "reviewed_by_expert_panel") == ("P/LP", "clinvar")


def test_engine_plp_without_clinvar():
    assert final_tier("LP", "PVS1", "", "") == ("P/LP", "engine")


def test_two_star_benign_overrides_engine():
    assert final_tier("LP", "PVS1", "Benign", "criteria_provided,_multiple_submitters,_no_conflicts") == ("B/LB", "clinvar_benign")


def test_one_star_clinvar_alone_is_prioritized_vus():
    assert final_tier("VUS", "PM2_Supporting", "Likely_pathogenic", "criteria_provided,_single_submitter") == ("VUS_PRI", "clinvar_1star")


def test_conflicting_clinvar_does_not_promote():
    assert final_tier("VUS", "PM2_Supporting", "Conflicting_classifications_of_pathogenicity",
                      "criteria_provided,_conflicting_classifications")[0] == "VUS"


def test_moderate_or_stronger_detection_respects_strength_suffix():
    assert not has_moderate_or_stronger("PM2_Supporting")
    assert has_moderate_or_stronger("PM2_Supporting&PP3_Moderate")
    assert has_moderate_or_stronger("PVS1")
    assert not has_moderate_or_stronger("BP4&PP3")
    assert has_moderate_or_stronger("PM1")


def test_max_af_picks_highest_population():
    # ALLELE|ALL_AF|ALL_AC|ALL_AN|ALL_HC|AFR|AMR|ASJ|EAS|FIN|MID|NFE|OTH|REMAINING|SAS
    af, pop = max_af("A|0.001|10|1000|0|0.0001|0|0|0.004|0|0|0.0005||0|0")
    assert (af, pop) == (0.004, "eas")
    assert max_af(".") == (None, "")


def test_spliceai_max_and_clinvar_parts():
    assert spliceai_max("T|GENE|0.01|0.45|0.02|0.10|1|2|3|4") == 0.45
    assert clinvar_parts("A|Pathogenic|reviewed_by_expert_panel|x") == ("Pathogenic", "reviewed_by_expert_panel")


def test_clinvar_class_reads_low_penetrance_and_modifiers():
    from annot_lib import clinvar_class

    # TP53 p.R337H: pathogenic with a low-penetrance term; used to fall to "other"
    assert clinvar_class("Pathogenic/Likely_pathogenic/Pathogenic%2C_low_penetrance") == "P"
    assert clinvar_class("Pathogenic/Likely_pathogenic%2C_low_penetrance") == "P"
    assert clinvar_class("Pathogenic&risk_factor") == "P"
    assert clinvar_class("Pathogenic/Likely_pathogenic&other") == "P"
    assert clinvar_class("Pathogenic&drug_response") == "P"
    assert clinvar_class("Likely_pathogenic&association") == "LP"
    assert clinvar_class("Benign/Likely_benign&drug_response&other") == "B"
    assert clinvar_class("Uncertain_significance/Uncertain_risk_allele") == "VUS"
    assert clinvar_class("Conflicting_classifications_of_pathogenicity&other") == "conflicting"
    # a modifier alone says nothing about pathogenicity
    for only_modifier in ("risk_factor", "other", "Likely_risk_allele", "drug_response", "association"):
        assert clinvar_class(only_modifier) == "other"
    assert clinvar_class("") == ""


def test_two_star_p_with_low_penetrance_is_p_lp():
    from annot_lib import final_tier

    tier, basis = final_tier("VUS", "PM2_Supporting&PM5", "Pathogenic/Likely_pathogenic/Pathogenic%2C_low_penetrance",
                             "criteria_provided%2C_multiple_submitters%2C_no_conflicts")
    assert tier == "P/LP" and basis == "clinvar"


def test_very_strong_suffix_counts_as_strong_evidence():
    from annot_lib import has_moderate_or_stronger

    assert has_moderate_or_stronger("PP3_Very_Strong")
    assert has_moderate_or_stronger("PM2_Supporting&PP3_Moderate")
    assert not has_moderate_or_stronger("PM2_Supporting&PP3_Supporting")


def _entry(gene, cons, acmg="VUS"):
    # fields: Allele, Consequence, SYMBOL, ACMG
    return ["T", cons, gene, acmg]


IDX = {"Allele": 0, "Consequence": 1, "SYMBOL": 2, "ACMG": 3}


def test_choose_entry_prefers_the_panel_gene_over_a_neighbour():
    from annot_lib import choose_entry

    # a splice-donor change in RECQL that is also downstream of PYROXD1; the single --pick entry used to be the neighbour's
    entries = [_entry("PYROXD1", "downstream_gene_variant"), _entry("RECQL", "splice_donor_variant", "LP")]
    assert choose_entry(entries, IDX, {"RECQL"})[IDX["SYMBOL"]] == "RECQL"
    # with no panel gene the most severe consequence wins
    entries = [_entry("A", "intron_variant"), _entry("B", "frameshift_variant")]
    assert choose_entry(entries, IDX, set())[IDX["SYMBOL"]] == "B"
    # a qualifying entry beats a panel entry that does not qualify (a loss-of-function change in a non-panel gene)
    entries = [_entry("PANEL", "upstream_gene_variant"), _entry("OTHER", "stop_gained")]
    assert choose_entry(entries, IDX, {"PANEL"}, qualifies=lambda e: e[IDX["Consequence"]] == "stop_gained")[IDX["SYMBOL"]] == "OTHER"
    # the preferred gene (the 2018 gene of a call) beats everything
    entries = [_entry("TSC2", "frameshift_variant"), _entry("NTHL1", "upstream_gene_variant")]
    assert choose_entry(entries, IDX, {"TSC2", "NTHL1"}, preferred_gene="NTHL1")[IDX["SYMBOL"]] == "NTHL1"
    assert choose_entry([], IDX, set()) is None


def test_csq_entries_drops_malformed_entries_and_missing_values():
    from annot_lib import csq_entries

    assert csq_entries(".", 4) == []
    assert csq_entries("T|x|G|VUS,T|y", 4) == [["T", "x", "G", "VUS"]]


def test_clinvar_2018_modifier_format():
    from annot_lib import clinvar_class

    # the 2018 release separates a modifier with ",_"
    assert clinvar_class("Pathogenic,_risk_factor") == "P"
    assert clinvar_class("Pathogenic/Likely_pathogenic,_other") == "P"
    assert clinvar_class("Benign,_other") == "B"
    assert clinvar_class("Likely_benign,_other") == "LB"
    assert clinvar_class("Uncertain_significance,_other") == "VUS"


def test_gene_entry_returns_the_entry_of_the_chosen_gene_not_the_first():
    from annot_lib import gene_entry

    # fastVEP lists the entries of a gene-level field in alphabetical order, not in the order of the CSQ entries
    value = "BTBD19|0.0006|0.816|1|2,PTCH2|0.0|0.895|3|4"
    assert gene_entry(value, "PTCH2") == "PTCH2|0.0|0.895|3|4"
    assert gene_entry(value, "BTBD19").split("|")[2] == "0.816"
    assert gene_entry(value, "OTHER") == ""
    assert gene_entry(".", "PTCH2") == ""


def test_non_genic_definitions_agree():
    import common
    from annot_lib import NON_GENIC

    assert NON_GENIC == common.NON_GENIC


def _candidates_module():
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location("cand", Path(__file__).resolve().parent.parent / "scripts/04_select_candidates.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_upstream_entry_of_a_panel_gene_does_not_qualify_on_variant_level_evidence():
    cand = _candidates_module()
    # SpliceAI and ClinVar describe the variant; an entry that is only downstream of a panel gene must not qualify on them
    assert cand.site_reasons(True, {"downstream_gene_variant"}, None, 0.9, True) == []
    assert cand.site_reasons(True, {"intron_variant"}, None, 0.9, True) == ["panel_spliceai", "panel_clinvar_plp"]
    assert cand.site_reasons(True, {"missense_variant"}, 0.001, 0.0, False) == ["panel_protein_altering"]
    # a loss-of-function change in a non-panel gene still qualifies
    assert cand.site_reasons(False, {"stop_gained"}, 0.0001, 0.0, False) == ["other_lof"]


IDX_MANE = {"Allele": 0, "Consequence": 1, "SYMBOL": 2, "ACMG": 3, "MANE_SELECT": 4, "MANE_PLUS_CLINICAL": 5}


def _mane_entry(gene, cons, mane="", plus=""):
    return ["T", cons, gene, "VUS", mane, plus]


def test_non_mane_isoform_entry_of_a_gene_with_mane_select_is_dropped():
    from annot_lib import choose_entry

    mane_genes = {"TP53", "ATP1B2"}
    # the variant lies in an exon that only an alternative TP53 isoform has: the MANE transcript of TP53 has no entry, the
    # isoform's entry must not make the variant a TP53 missense variant
    entries = [_mane_entry("TP53", "missense_variant"), _mane_entry("ATP1B2", "downstream_gene_variant", mane="ENST1.9")]
    chosen = choose_entry(entries, IDX_MANE, {"TP53"}, mane_genes=mane_genes)
    assert chosen[IDX_MANE["SYMBOL"]] == "ATP1B2"
    assert choose_entry([entries[0]], IDX_MANE, {"TP53"}, mane_genes=mane_genes) is None
    # the MANE transcript or a MANE Plus Clinical transcript counts
    assert choose_entry([_mane_entry("TP53", "missense_variant", mane="ENST2.1")], IDX_MANE, {"TP53"}, mane_genes=mane_genes) is not None
    assert choose_entry([_mane_entry("TP53", "missense_variant", plus="ENST3.1")], IDX_MANE, {"TP53"}, mane_genes=mane_genes) is not None
    # a gene without a MANE Select transcript keeps its entries; an entry without a symbol (non-coding transcript) too
    assert choose_entry([_mane_entry("NOMANE", "stop_gained")], IDX_MANE, set(), mane_genes=mane_genes) is not None
    assert choose_entry([_mane_entry("", "non_coding_transcript_exon_variant")], IDX_MANE, set(), mane_genes=mane_genes) is not None
    # without the gene list nothing is dropped
    assert choose_entry([entries[0]], IDX_MANE, {"TP53"}) is not None


def test_engine_benign_is_never_promoted_to_vus_pri():
    # Engine B/LB with a moderate pathogenic item must never be promoted to VUS_PRI
    assert final_tier("B", "PM1&BA1", "", "")[0] != "VUS_PRI"
    assert final_tier("LB", "PP3_Moderate&BP4", "", "")[0] != "VUS_PRI"
    assert final_tier("VUS", "PP3_Moderate", "", "") == ("VUS_PRI", "engine_vus_strong_item")


def test_engine_plp_distinguishes_zero_star_from_one_star_clinvar():
    assert final_tier("LP", "PVS1", "Pathogenic", "no_assertion_criteria_provided") == ("P/LP", "engine_clinvar_0star")
    assert final_tier("LP", "PVS1", "Pathogenic", "criteria_provided,_single_submitter") == ("P/LP", "engine_clinvar_1star")


def test_max_af_excludes_remaining_and_oth():
    # ALLELE|ALL_AF|ALL_AC|ALL_AN|ALL_HC|AFR|AMR|ASJ|EAS|FIN|MID|NFE|OTH|REMAINING|SAS
    # OTH=0.05 and REMAINING=0.02 must be ignored so EAS=0.004 wins, matching common.gnomad_plp_alleles
    af, pop = max_af("A|0.001|10|1000|0|0.0001|0|0|0.004|0|0|0.0005|0.05|0.02|0")
    assert (af, pop) == (0.004, "eas")


def test_spliceai_max_iterates_comma_entries_and_skips_missing():
    val = "T|GENE1|.|.|0.02|0.01|1|2|3|4,T|GENE2|0.05|0.78|0.01|0.00|1|2|3|4"
    assert spliceai_max(val) == 0.78
    assert spliceai_max(".") == 0.0
