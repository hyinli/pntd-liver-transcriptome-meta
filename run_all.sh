#!/usr/bin/env bash
# One-click reproduction of stage 1 (PLOS NTD: Schistosoma & Echinococcus liver transcriptomes)
# Run from Git Bash on Windows. Set DOWNLOAD=1 only to re-fetch public files from GEO/UCSC Xena.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
export PNTD_ROOT="${PNTD_ROOT:-$(cd "$HERE/.." && pwd)}"
export PNTD_BASE="${PNTD_BASE:-$(cd "$HERE/../.." && pwd)}"
PY="${PNTD_PYTHON:-python}"
RS="${PNTD_RSCRIPT:-Rscript}"
CD="$HERE/scripts"
DATASETS="GSE101656 GSE130123 GSE14520 GSE184297 GSE20425 GSE20426 GSE222576 GSE24376 GSE25713 GSE278618 GSE29776 GSE36376 GSE55434 GSE59276 GSE6998 GSE70593 GSE76427 TCGA_LIHC"

if [ "${DOWNLOAD:-0}" = "1" ]; then
  echo "=== [0] Public data acquisition ==="
  "$PY" "$CD/geo_download.py"
  "$PY" "$CD/geo_download_controls.py"
  "$PY" "$CD/download_platforms.py"
  "$PY" "$CD/t3_tcga_xena.py"
  "$PY" "$CD/t6_fetch_chol.py"
fi

echo "=== [1] Gene maps & expression matrices ==="
"$PY" "$CD/build_gene_maps.py"
"$PY" "$CD/t3_map_expression.py"
"$PY" "$CD/t3_ortholog_map.py"
"$PY" "$CD/t2_build_matrices.py"

echo "=== [2] Sample groups & T3 pre-audit ==="
"$PY" "$CD/fix_gse14520_meta.py"
"$PY" "$CD/t3_sample_groups.py"
"$PY" "$CD/t3_group_audit.py"

echo "=== [3] Per-dataset differential expression ==="
"$RS" "$CD/t3_limma.R" $DATASETS

echo "=== [4] Signatures, PHx validation, ssGSEA ==="
"$PY" "$CD/t3_signatures.py"
"$PY" "$CD/t3_phx_validation.py"
"$RS" "$CD/t3_ssgsea.R" $DATASETS

echo "=== [5] T4 Meta, imbalance, gene-level Meta, forest plot ==="
"$PY" "$CD/t4_meta.py"
"$PY" "$CD/t4_imbalance.py"
"$PY" "$CD/t4_gene_meta.py"
"$RS" "$CD/t4_forest.R"
"$PY" "$CD/t5_specificity.py"

echo "=== [6] T6 tumor cohort associations ==="
"$PY" "$CD/t6_prep.py"
"$RS" "$CD/t6_analyze.R"

echo "=== [7] T7 robustness ==="
"$RS" "$CD/t7_limma_alt.R"
"$PY" "$CD/t7_sig_thresh.py"
"$RS" "$CD/t7_sig_thresh.R"
"$PY" "$CD/t7_robustness.py"

echo "=== [8] T8 figures, enrichment, PRISMA ==="
"$PY" "$CD/t8_figures.py"
"$RS" "$CD/t8_enrichment.R"
"$PY" "$CD/t8_prisma.py"
echo "ALL DONE"
