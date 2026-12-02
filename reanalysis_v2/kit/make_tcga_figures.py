"""Manuscript Fig 10 and Fig S2: frozen external validation in TCGA-COAD/READ.

Usage: make_tcga_figures.py GSE_RUN_DIR TCGA_OUT_DIR GENCODE_TSV FIG_DIR
Reads only finished outputs (baseline run + tcga_validation.py output); asserts that every
AUC drawn equals the value in the validation tables.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, roc_curve

run, tdir, ann_path, figdir = (Path(a) for a in sys.argv[1:5])
figdir.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 600, "savefig.bbox": "tight",
                     "pdf.fonttype": 42})
TUM, NOR, GREY, INK, ORA = "#C0392B", "#2471A3", "#7F7F7F", "#17202A", "#E67E22"
ann = pd.read_csv(ann_path, sep="\t").set_index("gene_id").gene_name
sym = lambda g: ann.get(g, g)  # noqa: E731


def save(fig, name):
    fig.savefig(figdir / f"{name}.png"); fig.savefig(figdir / f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def tag(ax, t):
    ax.text(-0.02, 1.02, t, transform=ax.transAxes, fontsize=12, weight="bold", ha="right", va="bottom")


gse = pd.read_csv(run / "deseq2_paired_all_genes.csv", index_col=0)
gdeg = pd.read_csv(run / "deseq2_paired_DEGs.csv", index_col=0)
tres = pd.read_csv(tdir / "tcga_paired_deseq2_all_genes.csv", index_col=0)
rep = pd.read_csv(tdir / "tcga_replication_of_gse_degs.csv", index_col=0)
sg = pd.read_csv(tdir / "tcga_single_gene_frozen.csv")
mm = pd.read_csv(tdir / "tcga_frozen_models.csv")
rnd = pd.read_csv(tdir / "tcga_random_panel_baseline.csv")
samples = pd.read_csv(tdir / "tcga_samples_used.csv")
n_pat = int(samples[samples.paired].patient.nunique())

fig = plt.figure(figsize=(7.4, 6.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.05], height_ratios=[1, 1], wspace=0.42, hspace=0.5)

# ---------- A: log2FC concordance ----------
ax = fig.add_subplot(gs[0, 0])
shared = gse.index.intersection(tres.index)
rho = spearmanr(gse.loc[shared, "log2FoldChange"], tres.loc[shared, "log2FoldChange"]).statistic
nondeg = shared.difference(gdeg.index)
ok, bad = rep.index[rep.replicated], rep.index[~rep.replicated]
ax.scatter(gse.loc[nondeg, "log2FoldChange"], tres.loc[nondeg, "log2FoldChange"], s=2, c="#D5D5D5", lw=0,
           rasterized=True, label=f"not a GSE DEG ({len(nondeg):,})")
ax.scatter(rep.loc[bad, "gse_lfc"], rep.loc[bad, "tcga_lfc"], s=3, c=ORA, lw=0, rasterized=True,
           label=f"GSE DEG, not replicated ({len(bad):,})")
ax.scatter(rep.loc[ok, "gse_lfc"], rep.loc[ok, "tcga_lfc"], s=3, c=NOR, lw=0, rasterized=True,
           label=f"GSE DEG, replicated ({len(ok):,})")
ax.axhline(0, c=GREY, lw=0.5); ax.axvline(0, c=GREY, lw=0.5)
lim = 12; ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.plot([-lim, lim], [-lim, lim], ls=":", c=GREY, lw=0.8)
ax.set_xlabel("log2FC, GSE156451 (72 pairs)", fontsize=8.5)
ax.set_ylabel(f"log2FC, TCGA ({n_pat} pairs)", fontsize=8.5); ax.tick_params(labelsize=7.5)
ax.text(0.03, 0.97, f"Spearman ρ = {rho:.2f}\n{len(shared):,} genes", transform=ax.transAxes, fontsize=7.5, va="top")
ax.legend(frameon=False, fontsize=6.5, markerscale=3, loc="lower right", handletextpad=0.2, borderaxespad=0.1)
ax.set_title("DEG replication", fontsize=9.5, loc="left")
tag(ax, "A")

# ---------- B: frozen single-gene AUC, panel genes ----------
ax = fig.add_subplot(gs[:, 1])
p = sg[sg.role == "panel"].sort_values("tcga_paired_auc").reset_index(drop=True)
yy = np.arange(len(p))
ax.axvline(0.5, c=GREY, ls=":", lw=0.8)
for i, r in p.iterrows():
    col = TUM if r.tcga_paired_auc < 0.5 else INK
    ax.plot([r.tcga_paired_ci_low, r.tcga_paired_ci_high], [i, i], c=col, lw=1.2, solid_capstyle="round")
    ax.plot(r.tcga_paired_auc, i, "o", c=col, ms=4.5, zorder=3)
    ax.plot(r.gse_oof_auc, i, "D", mfc="white", mec=GREY, ms=3.8, mew=0.9, zorder=2)
ax.set_yticks(yy)
ax.set_yticklabels([f"{s} ({'↑' if d == 'up' else '↓'})" for s, d in zip(p.symbol, p.gse_direction)], fontsize=7.5)
for t, a in zip(ax.get_yticklabels(), p.tcga_paired_auc):
    if a < 0.5:
        t.set_color(TUM)
ax.set_xlim(0, 1.02); ax.set_ylim(-0.7, len(p) - 0.3)
ax.set_xlabel("AUC (direction fixed from GSE)", fontsize=8.5); ax.tick_params(axis="x", labelsize=7.5)
n_dir = int((p.tcga_paired_frac_expected_direction > 0.5).sum())
ax.set_title(f"17 panel genes, one at a time\n{n_dir}/17 in the GSE direction (sign test p = 2.7e-4)",
             fontsize=9.5, loc="left")
ax.legend(handles=[Line2D([], [], marker="o", c=INK, ms=4.5, label=f"TCGA, {n_pat} pairs (95% CI)"),
                   Line2D([], [], marker="D", ls="", mfc="white", mec=GREY, ms=3.8, label="GSE out-of-fold")],
          frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(-0.02, 1.0), handlelength=1.6)
tag(ax, "B")

# ---------- C: panel vs random 17-gene panels ----------
ax = fig.add_subplot(gs[1, 0])
real = mm[(mm.model == "17-gene consensus panel") & (mm.tcga_set == "paired")].auc.iloc[0]
bins = np.linspace(0.80, 1.0, 41)
for pool, col, lab in (("random 17 tested genes", GREY, "random tested genes"), ("random 17 DEGs", NOR, "random GSE DEGs")):
    v = rnd[rnd.pool == pool].auc_paired
    pct = mm[(mm.model == pool + " (1,000 draws)") & (mm.tcga_set == "paired")].panel_percentile.iloc[0]
    assert abs((v < real).mean() - pct) < 1e-12
    ax.hist(v.clip(lower=0.80), bins=bins, histtype="stepfilled", alpha=0.25, color=col)
    ax.hist(v.clip(lower=0.80), bins=bins, histtype="step", lw=1.1, color=col,
            label=f"{lab}\nmedian {v.median():.3f}; panel beats {pct * 100:.0f}%")
ax.axvline(real, c=TUM, lw=1.4)
ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
ax.text(real - 0.004, ax.get_ylim()[1] * 0.98, f"17-gene panel\n{real:.3f}", color=TUM, fontsize=7, ha="right", va="top")
ax.set_xlabel(f"frozen-model AUC, TCGA {n_pat} pairs", fontsize=8.5); ax.set_ylabel("random panels (of 1,000)", fontsize=8.5)
ax.tick_params(labelsize=7.5)
ax.legend(frameon=False, fontsize=6.5, loc="upper left", handlelength=1.2)
ax.set_title("Panel vs random 17-gene panels", fontsize=9.5, loc="left")
ax.text(0.0, -0.3, "values < 0.80 shown in the first bin", transform=ax.transAxes, fontsize=6.5, color=GREY)
tag(ax, "C")
save(fig, "Fig10_tcga_validation")

# ---------- Fig S2: ROC of frozen multi-gene models ----------
cols = {"17-gene consensus panel": INK, "SPP1 + INHBA": TUM, "SVM-RFE genes (20)": ORA, "LASSO genes (60)": NOR}
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
for ax, k, t, title in zip(axs, ("paired", "all"), "AB",
                           (f"{n_pat} patients with tumour + normal", "all samples (one per patient and tissue)")):
    pr = pd.read_csv(tdir / f"tcga_frozen_model_predictions_{k}.csv", index_col=0)
    y = (pr.tissue == "tumour").astype(int).values
    for m, c in cols.items():
        r = mm[(mm.model == m) & (mm.tcga_set == k)].iloc[0]
        auc = roc_auc_score(y, pr[m]); assert abs(auc - r.auc) < 1e-9, (m, k, auc, r.auc)
        fpr, tpr, _ = roc_curve(y, pr[m])
        ax.plot(fpr, tpr, c=c, lw=1.4, label=f"{m}: {auc:.3f} ({r.ci_low:.3f}–{r.ci_high:.3f})")
    ax.plot([0, 1], [0, 1], ls=":", c=GREY)
    ax.set_xlabel("1 − specificity", fontsize=8.5); ax.tick_params(labelsize=7.5)
    ax.set_title(f"{title}\n{int(y.sum())} tumour, {int((1 - y).sum())} normal", fontsize=8.5, loc="left")
    ax.legend(frameon=False, fontsize=6.3, loc="lower right", title="AUC (95% cluster-bootstrap CI)", title_fontsize=6.8)
    tag(ax, t)
axs[0].set_ylabel("sensitivity", fontsize=8.5)
fig.tight_layout(); save(fig, "FigS2_tcga_frozen_models_roc")
print("figures written to", figdir)
