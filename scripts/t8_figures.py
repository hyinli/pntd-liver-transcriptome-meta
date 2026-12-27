# -*- coding: utf-8 -*-
"""T8: generate main figures 2 (gene-level consensus) and 3 (T7 robustness)."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 300})

# Fig 2: gene-level random-effects Meta (484 consensus highlighted)
g = pd.read_csv(os.path.join(S1, "gene_meta.tsv"), sep="\t")
cons = (g.q_BH < 0.05) & (g.n_consistent == 5)
fig, ax = plt.subplots(figsize=(8.2, 5.6))
ax.scatter(g.logFC, -np.log10(g.p.clip(lower=1e-300)), s=4, c="#B0B0B0", alpha=0.5, label="All genes")
ax.scatter(g.loc[cons, "logFC"], -np.log10(g.loc[cons, "p"].clip(lower=1e-300)),
           s=8, c=np.where(g.loc[cons, "logFC"] > 0, "#C0392B", "#1E8449"),
           label="FDR<0.05 & 5/5 direction")
top = g[cons].reindex(g[cons].logFC.abs().sort_values(ascending=False).index[:8])
for gene, r in top.iterrows():
    ax.annotate(gene, (r.logFC, -np.log10(max(r.p, 1e-300))), fontsize=7.5,
                xytext=(4, 2), textcoords="offset points")
ax.axvline(0, color="grey", lw=0.8, ls="--")
ax.axhline(-np.log10(0.05), color="grey", lw=0.8, ls=":")
ax.set_xlabel("Pooled log2FC (random-effects DL, k=5)")
ax.set_ylabel("-log10(P)")
ax.set_title("Cross-dataset gene-level consensus (Schistosoma 3 + Echinococcus 2)")
ax.legend(frameon=False, loc="upper left", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(S1, "fig2_gene_consensus.png"), dpi=300)
fig.savefig(os.path.join(S1, "fig2_gene_consensus.pdf"))
fig.savefig(os.path.join(S1, "fig2_gene_consensus.eps"))
fig.savefig(os.path.join(S1, "fig2_gene_consensus.tiff"), dpi=300, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)

# Fig 3: T7 robustness (retained fraction of 484-set + signature pooled g across scenarios)
r = pd.read_csv(os.path.join(S1, "robustness.csv"), sep="\t")
r = r[r.k >= 2].copy()
rs = pd.read_csv(os.path.join(S1, "robustness_signatures.tsv"), sep="\t")
rs = rs[rs.scenario.isin(r.scenario)]
fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
axes[0].barh(r.scenario, r.primary484_retained_pct, color="#2471A3")
for i, v in enumerate(r.primary484_retained_pct):
    axes[0].text(v + 1, i, "%.1f%%" % v, va="center", fontsize=8)
axes[0].set_xlabel("Retention of baseline 484-gene set (%)")
axes[0].set_title("T7 gene-level robustness")
axes[0].set_xlim(0, 112)

sigs = ["PHx_early", "PHx_late", "Fibrosis", "Cancer"]
colors = ["#C0392B", "#E67E22", "#2471A3", "#7D3C98"]
for i, sig in enumerate(sigs):
    d = rs[rs.signature == sig].reset_index(drop=True)
    x = np.arange(len(d)) + i * 0.2
    axes[1].errorbar(x, d.g, yerr=[d.g - d.ci_lo, d.ci_hi - d.g], fmt="o-",
                     color=colors[i], label=sig, lw=1.2, ms=4, capsize=2)
axes[1].axhline(0, color="grey", lw=0.8, ls="--")
axes[1].set_xticks(np.arange(len(rs.scenario.unique())) + 0.3)
axes[1].set_xticklabels(list(rs.scenario.unique()), rotation=40, ha="right", fontsize=7.5)
axes[1].set_ylabel("Pooled Hedges g (95% CI)")
axes[1].set_title("T7 signature-effect robustness")
axes[1].legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(S1, "fig3_robustness.png"), dpi=300)
fig.savefig(os.path.join(S1, "fig3_robustness.pdf"))
fig.savefig(os.path.join(S1, "fig3_robustness.eps"))
fig.savefig(os.path.join(S1, "fig3_robustness.tiff"), dpi=300, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
print("T8 figures DONE", flush=True)
