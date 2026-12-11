#!/usr/bin/env bash
# Fetch gnomAD v4.1 exome sites for the windows of the panel genes, by remote tabix, keeping only the INFO fields needed
# for controls: overall and per-ancestry allele counts and numbers, the non-UK-Biobank subset, and prediction scores.
# gnomAD is public and nothing from the cohort is sent: only genomic windows are requested.
#
# Usage: scripts/05_fetch_gnomad_panel.sh [OUT_DIR]
#   needs analysis/gene_panel/ensembl115_protein_coding_genes.tsv and gene_panel_2026.tsv
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="$(mkdir -p "${1:-$ROOT/data/public/reference/gnomad_v4.1_panel}" && cd "${1:-$ROOT/data/public/reference/gnomad_v4.1_panel}" && pwd)"
BASE="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites"
PAD=25
JOBS="${JOBS:-2}"
mkdir -p "$OUT/regions" "$OUT/vcf"

# Gene windows (GRCh38), with the HGNC renames the 2018 list still uses (annot_lib.PANEL_RENAMES: GBA is now GBA1, TNFRSF6 is FAS).
"$ROOT/.venv/bin/python" -I - "$ROOT" "$OUT" "$PAD" <<'PY'
import sys
from pathlib import Path
import pandas as pd
root, out, pad = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
sys.path.insert(0, str(root / "scripts"))
from annot_lib import PANEL_RENAMES
genes = pd.read_csv(root / "analysis/gene_panel/ensembl115_protein_coding_genes.tsv", sep="\t", header=None,
                    names=["chrom", "start", "end", "strand", "gene"])
panel = pd.read_csv(root / "analysis/gene_panel/gene_panel_2026.tsv", sep="\t")["gene"].replace(PANEL_RENAMES)
g = genes[genes["chrom"].isin([str(i) for i in range(1, 23)] + ["X", "Y"])]
g = g[g["gene"].isin(set(panel))].drop_duplicates("gene")
for chrom, sub in g.groupby("chrom"):
    rows = sub.sort_values("start")
    lines = [f"chr{chrom}\t{max(int(r.start) - pad - 1, 0)}\t{int(r.end) + pad}\t{r.gene}" for r in rows.itertuples()]
    (out / "regions" / f"chr{chrom}.bed").write_text("\n".join(lines) + "\n")
print(f"{len(g)} genes in {g['chrom'].nunique()} chromosomes")
# a panel gene without a protein-coding span on chromosomes 1-22, X or Y gets no window: say which (today only RMRP, a non-coding RNA gene)
dropped = sorted(set(panel) - set(g["gene"]))
if dropped:
    print(f"panel genes without a window (not in ensembl115_protein_coding_genes.tsv), not fetched: {', '.join(dropped)}")
PY

# What the scripts read from these VCFs: the FILTER column, AC and AN, and AC_<group> and AN_<group> of the groups afr, amr, asj, eas, fin, mid,
# nfe, sas, remaining and non_ukb_nfe (stage 7, analysis/A18, A20, A20b; checked with grep over *.py, *.sh and *.md).
# No script reads AF, nhomalt, grpmax, faf95, AC_non_ukb, AN_non_ukb, spliceai_ds_max, revel_max, cadd_phred or phylop.
# They are still extracted, so that a rerun writes the same files as the ones on disk.
KEEP="INFO/AC,INFO/AN,INFO/AF,INFO/nhomalt,INFO/grpmax,INFO/faf95,INFO/AC_afr,INFO/AN_afr,INFO/AC_amr,INFO/AN_amr,INFO/AC_asj,INFO/AN_asj,INFO/AC_eas,INFO/AN_eas,INFO/AC_fin,INFO/AN_fin,INFO/AC_mid,INFO/AN_mid,INFO/AC_nfe,INFO/AN_nfe,INFO/AC_sas,INFO/AN_sas,INFO/AC_remaining,INFO/AN_remaining,INFO/AC_non_ukb,INFO/AN_non_ukb,INFO/AC_non_ukb_nfe,INFO/AN_non_ukb_nfe,INFO/spliceai_ds_max,INFO/revel_max,INFO/cadd_phred,INFO/phylop"

fetch_one() {
  set -o pipefail  # the function runs under `bash -c` and does not inherit the options of this script; a failed transfer must trigger the retry
  bed="$1"; chrom="$(basename "$bed" .bed)"; dest="$OUT/vcf/gnomad.exomes.v4.1.panel.$chrom.vcf.gz"
  [[ -s "$dest.tbi" ]] && { echo "$chrom exists"; return 0; }
  for attempt in 1 2 3 4 5; do
    if tabix -h -R "$bed" "$BASE.$chrom.vcf.bgz" 2>"$OUT/vcf/$chrom.err" \
        | bcftools annotate -x "^$KEEP" -Ou 2>>"$OUT/vcf/$chrom.err" \
        | bcftools view -Oz -o "$dest.part" 2>>"$OUT/vcf/$chrom.err"; then
      if mv "$dest.part" "$dest" && tabix -p vcf "$dest"; then
        echo "$chrom ok $(bcftools index -n "$dest" 2>/dev/null || echo '?')"
        return 0
      fi
    fi
    sleep $((attempt * 10))
  done
  echo "$chrom FAILED" >&2
  return 1
}
export -f fetch_one
export OUT BASE KEEP

# tabix downloads each remote .tbi into the working directory; keep those out of the project root
mkdir -p "$OUT/tbi_cache"
cd "$OUT/tbi_cache"
# shellcheck disable=SC2016  # the inner bash expands $1, the outer shell must not
find "$OUT/regions" -name '*.bed' -print0 | xargs -0 -P "$JOBS" -I{} bash -c 'fetch_one "$1"' _ {}
