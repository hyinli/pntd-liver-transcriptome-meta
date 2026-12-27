# Reproducible code: Schistosoma & Echinococcus liver transcriptome cross-dataset meta-analysis

Companion to the OSF registration: https://doi.org/10.17605/OSF.IO/FS3HG (frozen analysis plan 2026-12-26; retrospectively registered 2026-12-27). All input data are public (GEO, SRA/BioProject, UCSC Xena / TCGA). No personal or institutional paths are embedded in the scripts.

## Requirements

- Python 3.12 (see `requirements.txt`)
- R 4.3.2 (see `R_packages.txt`)
- `geo_data/` with the public matrices and `data_provenance.csv` in the parent `stage1` directory (`PNTD_ROOT`), or set `DOWNLOAD=1` to re-fetch public files.

## One-click reproduction

From the parent `stage1` directory (or anywhere, by setting `PNTD_ROOT`):

```bash
export PNTD_PYTHON=/path/to/python
export PNTD_RSCRIPT=/path/to/Rscript
bash code/run_all.sh
```

To re-download public source files before analysis:

```bash
DOWNLOAD=1 bash code/run_all.sh
```

Every script resolves its working root from `PNTD_ROOT`, defaulting to the parent of `code/` (i.e. `stage1`). `PNTD_BASE` defaults to the parent of `stage1`. No hardcoded local paths are required. Downloading is subject to NCBI GEO rate limits; `geo_download.py` uses polite backoff, HTTP Range resume, and gzip integrity checks.

## Runtime

- Analysis after download: ~30–45 min; peak memory < 8 GB (dominated by `t3_ssgsea.R` with 1000 expression-matched null gene sets x 18 datasets, and `t8_enrichment.R` online GO/KEGG annotation).
- `t7_limma_alt.R` ~45 s; `t7_sig_thresh.R` ~20 s.

## Pipeline and outputs

| Step | Scripts | Main outputs |
|---|---|---|
| 0 Verification | `t0_verify.py`, `t0_report.py` | `raw/t0_*.json`, `../verification_report.md` |
| 0 Acquisition | `geo_download.py`, `geo_download_controls.py`, `download_platforms.py`, `t3_tcga_xena.py`, `t6_fetch_chol.py` | `geo_data/*`, `_platforms/*`, `data_provenance.csv` |
| 1 Matrices | `build_gene_maps.py`, `t3_map_expression.py`, `t3_ortholog_map.py`, `t2_build_matrices.py` | `probe2symbol_*.tsv`, `matrix_gene.tsv`, `matrix_mouse.tsv`, `qc_summary.csv` |
| 2 Groups | `fix_gse14520_meta.py`, `t3_sample_groups.py`, `t3_group_audit.py` | `sample_groups.tsv`, `sample_group_audit.csv` |
| 3 DE | `t3_limma.R` | `de/*.tsv` (83 comparisons) |
| 3 Signatures | `t3_signatures.py`, `t3_phx_validation.py`, `t3_ssgsea.R` | `signature_sets.json`, `phx_validation.tsv`, `score/*.tsv` |
| 4 Meta | `t4_meta.py`, `t4_imbalance.py`, `t4_gene_meta.py`, `t4_forest.R`, `t5_specificity.py` | `meta_primary.tsv`, `meta_leaveone.tsv`, `meta_null.tsv`, `imbalance_effects.tsv`, `hypothesis_tests.tsv`, `gene_meta.tsv`, `specificity_delta.tsv`, `forest_signatures.png/pdf` |
| 6 Tumour cohorts | `t6_prep.py`, `t6_analyze.R` | `t6_*.tsv`, `t6_clinical/*` |
| 7 Robustness | `t7_limma_alt.R`, `t7_sig_thresh.py`, `t7_sig_thresh.R`, `t7_robustness.py` | `de_t7/*`, `score/signature_effects_t7_*.tsv`, `robustness.csv`, `robustness_signatures.tsv` |
| 8 Figures & checks | `t8_figures.py`, `t8_enrichment.R`, `t8_prisma.py` | `fig2_gene_consensus.png/pdf`, `fig3_robustness.png/pdf`, `enrichment_*.tsv`, `fig4_enrichment_go.png/pdf`, `fig5_enrichment_kegg.png/pdf`, `prisma_flow.png/pdf`, `prisma_checklist.tsv` |

## Fixed parameters

- Primary infection meta (k=5): GSE101656, GSE25713, GSE59276 (Schistosoma); GSE24376, GSE184297 (Echinococcus). GSE94132 and GSE278225 are labelled "not obtained".
- Differential expression: limma / limma-voom (voom for GSE101656 counts; batch covariate for GSE24376 and GSE101656).
- Signature scoring: GSVA `ssgsea` (`kcdf="none"`, `ssgsea.norm=TRUE`); Hedges g; 1000 expression-decile-matched random gene sets.
- Meta-analysis: DerSimonian–Laird random effects, Hedges g, I²/τ², leave-one-out, subgroup analyses.
- All deviations from the frozen plan (fallback signature rule for fibrosis/cancer, GSE55434 log2, GSE24376 structural NAs and reduced coverage) are documented with the manuscript and in the OSF registration record; the frozen plan was never edited.
