# -*- coding: utf-8 -*-
"""T8: PRISMA 2020 flow diagram (dataset-level) and 27-item checklist."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})

boxes = [
    ("IDENTIFICATION", "Database search for infection liver transcriptomes\nGEO 403 + ArrayExpress 1438 + SRA/BioProject 131 = 1,972 records\n(2026-12-26; GSA excluded: SecurityCheck)", "#EAF2F8"),
    ("SCREENING", "Stage-0 inventory: 23 infection + 18 control datasets = 41 records\nT0 metadata verification: 31 accessions (14 infection + 17 control)\nCorrected 15, excluded 0", "#EAF2F8"),
    ("ELIGIBILITY", "Scope restricted to Schistosoma & Echinococcus: 7 target infection datasets\nMatrix availability: 2 excluded (GSE94132, GSE278225 - not obtained)\nSample-level group audit: 162/162 consistent", "#FEF9E7"),
    ("INCLUDED", "Primary Meta: 5 infection datasets (Schistosoma 3 + Echinococcus 2)\nControls: 13 datasets (PHx 6, fibrosis 3, tumor cohorts 4)\nT6 additional cohort: TCGA-CHOL; 1518 samples QC'd", "#E8F8F5"),
]
fig, ax = plt.subplots(figsize=(9.2, 10.2))
ax.set_xlim(0, 10); ax.set_ylim(0, 14); ax.axis("off")
ys = [11.4, 8.4, 5.4, 2.4]
for (stage, txt, fc), y in zip(boxes, ys):
    ax.add_patch(FancyBboxPatch((0.7, y - 1.15), 8.6, 2.3,
                                boxstyle="round,pad=0.12,rounding_size=0.08",
                                facecolor=fc, edgecolor="#2C3E50", linewidth=1.1))
    ax.text(1.0, y + 0.78, stage, fontsize=10, fontweight="bold", color="#1B2631")
    ax.text(1.0, y - 0.05, txt, fontsize=8.6, va="center", color="#1B2631")
for y1, y2 in zip(ys[:-1], ys[1:]):
    ax.add_patch(FancyArrowPatch((5, y1 - 1.18), (5, y2 + 1.18),
                                 arrowstyle="-|>", mutation_scale=14, lw=1.3, color="#2C3E50"))
    ax.text(5.25, (y1 - 1.18 + y2 + 1.18) / 2, "screening / eligibility", fontsize=7.5, color="#566573")
ax.text(0.7, 13.3, "PRISMA 2020 flow diagram - public datasets (Schistosoma & Echinococcus liver transcriptomes)",
        fontsize=11, fontweight="bold", color="#1B2631")
ax.text(0.7, 0.55, "Note: flow counts refer to datasets/accessions, not individual participants. Full search strings and URLs: search_log.md.",
        fontsize=7.5, color="#566573")
fig.tight_layout()
fig.savefig(os.path.join(S1, "prisma_flow.png"), dpi=300)
fig.savefig(os.path.join(S1, "prisma_flow.pdf"))
fig.savefig(os.path.join(S1, "prisma_flow.eps"))
fig.savefig(os.path.join(S1, "prisma_flow.tiff"), dpi=300, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)

items = [
 (1,"Title","Identify the report as a systematic review.","Ready","manuscript_frame.md suggested title (systematic review and meta-analysis)"),
 (2,"Abstract","Structured summary of objectives, methods, results, conclusions.","Ready","manuscript_frame.md structured abstract"),
 (3,"Introduction - Rationale","Describe rationale for review in context of existing evidence.","Ready","manuscript_frame.md Introduction §1; priorart.csv (25 screened, 0 high-overlap)"),
 (4,"Introduction - Objectives","State objectives and research questions / hypotheses.","Ready","prereg.md §1-2; stage1_report.md §1-2"),
 (5,"Methods - Eligibility","Specify inclusion/exclusion criteria and operating definitions.","Ready","prereg.md §3; stage1_report.md §8"),
 (6,"Methods - Information sources","Specify all databases, registers, websites, organisations and search dates.","Ready","search_log.md (PubMed, Europe PMC, GEO, ArrayExpress, SRA, GDC, UCSC Xena)"),
 (7,"Methods - Search strategy","Full reproducible search strategy for all databases and dates.","Ready","search_log.md (Q1-Q6, E1-E4, I1-I6, C1-C4, AE1-AE9, BP1-BP7, X1-X8)"),
 (8,"Methods - Selection process","Number of reviewers, screening and eligibility process.","Ready","verification_report.md; sample_group_audit.csv; stage1_report.md §8"),
 (9,"Methods - Data collection","Methods of data extraction and verification.","Ready","t0_verify.py; t3_group_audit.py; data_provenance.csv"),
 (10,"Methods - Data items","List all variables sought and definitions.","Ready","qc_summary.csv; sample_groups.tsv; prereg.md §5-7"),
 (11,"Methods - Risk of bias","Methods for assessing risk of bias in individual studies.","Partial","QC outlier flags in qc_summary.csv; no formal RoB 2/QUADAS assessment"),
 (12,"Methods - Effect measures","Specify effect measures (e.g. Hedges g, log2FC).","Ready","prereg.md §7; t4_meta.py; t4_gene_meta.py"),
 (13,"Methods - Synthesis","Methods for synthesis, heterogeneity, subgroup and sensitivity analyses.","Ready","prereg.md §5-8; t4_meta.py; t7_robustness.py"),
 (14,"Methods - Reporting bias","Methods for assessing reporting bias across studies.","Partial","meta_null.tsv (1000 expression-matched null sets); no funnel plot/Egger test"),
 (15,"Methods - Certainty","Methods for assessing certainty of evidence.","Not done","No GRADE/CERQual assessment performed"),
 (16,"Results - Study selection","Flow diagram and numbers of records screened/excluded with reasons.","Ready","prisma_flow.png/pdf; verification_report.md"),
 (17,"Results - Study characteristics","Table of characteristics of included datasets.","Ready","verification_report.md; qc_summary.csv; data_provenance.csv"),
 (18,"Results - Risk of bias","Risk-of-bias assessments per study.","Partial","stage1_report.md §7-8 (platform/normalisation-driven heterogeneity, I2 ~90%)"),
 (19,"Results - Individual studies","Results of each individual study and effect estimates.","Ready","de/*.tsv; score/signature_effects.tsv; meta_dataset_effects.tsv"),
 (20,"Results - Syntheses","Pooled estimates, CIs, heterogeneity, prediction intervals, sensitivity.","Ready","meta_primary.tsv; gene_meta.tsv; robustness.csv; robustness_signatures.tsv"),
 (21,"Results - Reporting biases","Results of reporting-bias assessments.","Partial","meta_null.tsv; stage1_report.md §2"),
 (22,"Results - Certainty","Certainty of evidence for each outcome.","Not done","Not performed; disclose in manuscript Limitations"),
 (23,"Discussion - Registration","Registration number, protocol access, deviations.","Ready","10.17605/OSF.IO/FS3HG (retrospective 2026-12-27); prereg_frozen_2026-12-26.md; deviations prereg.md §9"),
 (24,"Other - Support","Sources of funding/support.","Ready","manuscript_frame.md Funding; stage1_report.md §10 (Talent Start-up Fund of Yin Li)"),
 (25,"Other - Competing interests","Competing interests.","Ready","manuscript_frame.md Competing interests; stage1_report.md §11 (none declared)"),
 (26,"Other - Data availability","Data, code and other materials availability.","Ready","public code repository URL in manuscript Data availability; data_provenance.csv; GEO/UCSC Xena; OSF DOI"),
 (27,"Other - Other information","Any other important information.","Ready","stage1_report.md §8 Limitations; prereg.md §9 deviations"),
]
df = pd.DataFrame(items, columns=["Item", "Section", "Checklist_item", "Status", "Evidence_or_target_location"])
df.to_csv(os.path.join(S1, "prisma_checklist.tsv"), sep="\t", index=False, encoding="utf-8-sig")
print("PRISMA DONE", df.Status.value_counts().to_dict(), flush=True)
