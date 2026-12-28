"""Manuscript Figs 2, 3, 5-9 from a finished run (read-only use of its outputs).

Usage: make_figures.py RUN_DIR COUNTS GENCODE_TSV FIG_DIR
Re-runs the nested CV of the primary (VST) branch with the frozen seeds only to obtain
out-of-fold predictions for the ROC curves, and asserts that every AUC drawn equals
the value in the run's tables.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve

sys.path.insert(0, str(Path(__file__).parent))
import reanalysis_grouped_cv as rg  # noqa: E402

run, counts_path, ann_path, figdir = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
figdir.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 600, "savefig.bbox": "tight"})
TUM, NOR, GREY = "#C0392B", "#2471A3", "#7F7F7F"
ann = pd.read_csv(ann_path, sep="\t").set_index("gene_id").gene_name
sym = lambda g: ann.get(g, g)  # noqa: E731


def save(fig, name):
    fig.savefig(figdir / f"{name}.png"); fig.savefig(figdir / f"{name}.pdf"); plt.close(fig)


# ---------- Fig 2 volcano ----------
res = pd.read_csv(run / "deseq2_paired_all_genes.csv", index_col=0)
deg = res[(res.padj < 0.05) & (res.log2FoldChange.abs() >= 1)]
fig, ax = plt.subplots(figsize=(6.2, 4.6))
y = -np.log10(res.padj.clip(lower=1e-300))
cls = np.where(res.index.isin(deg.index), np.where(res.log2FoldChange > 0, "up", "down"), "ns")
for c, col, lab in (("ns", "#C8C8C8", f"not DE ({(cls == 'ns').sum():,})"),
                    ("down", NOR, f"down in tumour ({(cls == 'down').sum():,})"),
                    ("up", TUM, f"up in tumour ({(cls == 'up').sum():,})")):
    m = cls == c
    ax.scatter(res.log2FoldChange[m], y[m], s=3, c=col, lw=0, label=lab, rasterized=True)
ax.axhline(-np.log10(0.05), ls="--", c="k", lw=0.7); [ax.axvline(v, ls="--", c="k", lw=0.7) for v in (-1, 1)]
for k, g in enumerate(deg.assign(s=deg.stat.abs()).nlargest(12, "s").sort_values("padj").index):
    right = res.log2FoldChange[g] > 0
    ax.annotate(sym(g), (res.log2FoldChange[g], y[g]), fontsize=7, textcoords="offset points",
                xytext=((6 if right else -6), (3, -10, 12)[k % 3]), ha="left" if right else "right",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=GREY))
ax.set_xlabel("log2 fold change (tumour / matched normal)"); ax.set_ylabel("-log10 BH-adjusted P")
ax.set_title(f"Paired DESeq2, 72 tumour vs 72 matched normal; {len(res):,} genes tested", fontsize=10)
ax.legend(frameon=False, markerscale=4, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3)
save(fig, "Fig2_volcano")

# ---------- Fig 3 heatmap ----------
counts = pd.read_csv(counts_path, index_col=0)
sf = pd.read_csv(run / "deseq2_size_factors.csv", index_col=0).iloc[:, 0]
pairs = pd.read_csv(run / "patient_pairs.csv")
order = list(pairs.tumour) + list(pairs.normal)
top = deg.assign(s=deg.stat.abs()).nlargest(50, "s").sort_values("log2FoldChange", ascending=False).index
lg = np.log2(counts.loc[top, order] / sf[order] + 1)
z = lg.sub(lg.mean(1), axis=0).div(lg.std(1), axis=0).clip(-3, 3)
fig, ax = plt.subplots(figsize=(6.2, 7.6))
im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3, interpolation="nearest")
ax.set_yticks(range(len(top))); ax.set_yticklabels([sym(g) for g in top], fontsize=7)
ax.set_xticks([36, 108]); ax.set_xticklabels(["Tumour (n = 72)", "Matched normal (n = 72)"])
ax.axvline(71.5, c="k", lw=1); ax.tick_params(axis="x", length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("row z-score of log2(normalised count + 1)", fontsize=8)
ax.set_title("50 DEGs with the largest |Wald statistic|", fontsize=10)
save(fig, "Fig3_heatmap")

# ---------- Fig 5 Venn of independent selectors (full data) ----------
from matplotlib.patches import Circle  # noqa: E402
fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.9))
for ax, br, title in zip(axes, ("final_strict", "final_lenient"), ("A  VST (primary)", "B  log2 normalised (sensitivity)")):
    f = pd.read_csv(run / br / "full_data_selection.csv")
    L, R, C = f.in_lasso.sum(), f.in_svm_rfe.sum(), f.in_consensus.sum()
    ax.add_patch(Circle((0.38, 0.5), 0.3, color=NOR, alpha=0.35)); ax.add_patch(Circle((0.66, 0.5), 0.22, color=TUM, alpha=0.35))
    for xx, t in ((0.22, L - C), (0.55, C), (0.79, R - C)):
        ax.text(xx, 0.5, str(t), ha="center", va="center", fontsize=13, weight="bold")
    ax.text(0.30, 0.9, f"LASSO ({L})", ha="center", color=NOR, fontsize=9)
    ax.text(0.74, 0.82, f"SVM-RFE ({R})", ha="center", color=TUM, fontsize=9)
    ax.set_title(title, fontsize=10, loc="left"); ax.set_xlim(0, 1); ax.set_ylim(0.1, 1); ax.set_aspect("equal"); ax.axis("off")
save(fig, "Fig5_venn")

# ---------- Fig 6 stability of the panel genes (primary) ----------
sg = pd.read_csv(run / "final_strict" / "gene_stability_and_auc.csv")
p = sg[sg.in_consensus].sort_values("stability")
fig, ax = plt.subplots(figsize=(6.2, 5.6))
yy = np.arange(len(p))
ax.barh(yy + 0.27, p.f_boot, 0.27, color="#A9CCE3", label="bootstrap frequency (B = 200)")
ax.barh(yy, p.f_cv, 0.27, color="#2471A3", label="grouped-CV frequency (50 training sets)")
ax.barh(yy - 0.27, p.stability, 0.27, color="#17202A", label="combined score S")
ax.axvline(0.40, ls="--", c=TUM, lw=1); ax.text(0.405, len(p) - 0.4, "S = 0.40", color=TUM, fontsize=8)
ax.set_yticks(yy); ax.set_yticklabels(p.gene.map(sym)); ax.set_xlim(0, 1); ax.set_xlabel("selection frequency")
ax.legend(frameon=False, fontsize=8, loc="lower right")
save(fig, "Fig6_stability")

# ---------- Supplementary Fig S1: correlation among panel genes (VST) ----------
vst = pd.read_csv(run / "vst_matrix.csv", index_col=0)
pg = list(p.sort_values("stability", ascending=False).gene)
cm = vst.loc[pg].T.corr(method="spearman")
fig, ax = plt.subplots(figsize=(6.2, 5.4))
im = ax.imshow(cm.values, cmap="RdBu_r", vmin=-1, vmax=1)
ax.set_xticks(range(len(pg))); ax.set_xticklabels([sym(g) for g in pg], rotation=90, fontsize=8)
ax.set_yticks(range(len(pg))); ax.set_yticklabels([sym(g) for g in pg], fontsize=8)
for i in range(len(pg)):
    for j in range(len(pg)):
        ax.text(j, i, f"{cm.values[i, j]:.1f}", ha="center", va="center", fontsize=5.5,
                color="white" if abs(cm.values[i, j]) > 0.6 else "black")
fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02).set_label("Spearman correlation (VST, 144 samples)", fontsize=8)
ax.set_title("Correlation among the 17 panel genes (ordered by stability)", fontsize=10)
save(fig, "FigS1_panel_correlation")

# ---------- Fig 7 ROC of nested-CV models (primary) ----------
cfg = json.loads((run / "final_strict" / "config_used.json").read_text())
X, yv, groups, genes = rg.load(run / "vst_matrix.csv", run / "sample_sheet_cv.csv")
splits = rg.outer_splits(X, yv, groups, cfg)
_, _, oof, _ = rg.nested_cv(X, yv, groups, cfg, splits)
perf = pd.read_csv(run / "final_strict" / "performance_summary.csv").set_index("model")
fig, ax = plt.subplots(figsize=(5.0, 4.6))
for name, col, lab in (("lasso", "#2471A3", "LASSO-selected genes"), ("svm_rfe", "#E67E22", "SVM-RFE genes (20)"),
                       ("consensus", "#27AE60", "consensus (LASSO ∩ SVM-RFE)")):
    pm = np.mean(oof[name], axis=0); auc = roc_auc_score(yv, pm); r = perf.loc[name]
    assert abs(auc - r.auc_pooled_oof) < 1e-9, (name, auc, r.auc_pooled_oof)
    fpr, tpr, _ = roc_curve(yv, pm)
    ax.plot(fpr, tpr, c=col, lw=1.6, label=f"{lab}: {auc:.3f} ({r.ci95_low:.3f}–{r.ci95_high:.3f})")
ax.plot([0, 1], [0, 1], ls=":", c=GREY); ax.set_xlabel("1 − specificity"); ax.set_ylabel("sensitivity")
ax.legend(frameon=False, fontsize=7.5, loc="lower right", title="pooled OOF AUC (95% CI)", title_fontsize=8)
save(fig, "Fig7_roc_models")

# ---------- Figs 8, 9 single genes ----------
show = [("final_strict", "ENSG00000118785"), ("final_strict", "ENSG00000122641"), ("final_lenient", "ENSG00000187848")]
mats = {"final_strict": (X, genes), "final_lenient": rg.load(run / "log2norm_lenient.csv", run / "sample_sheet_cv.csv")[::3]}
fig8, ax8 = plt.subplots(1, 3, figsize=(6.6, 2.4))
for ax, (br, g), tag in zip(ax8, show, "ABC"):
    Xb, gb = mats[br]; j = int(np.flatnonzero(gb == g)[0])
    reps = []
    for rep in splits:
        pr = np.zeros(len(yv))
        for tr, te in rep:
            pr[te] = rg.fit_predict(Xb[tr], yv[tr], Xb[te], [j])
        reps.append(pr)
    pm = np.mean(reps, axis=0); auc = roc_auc_score(yv, pm)
    row = pd.read_csv(run / br / "gene_stability_and_auc.csv").set_index("gene").loc[g]
    assert abs(auc - row.auc_oof) < 1e-9, (g, auc, row.auc_oof)
    fpr, tpr, _ = roc_curve(yv, pm)
    ax.plot(fpr, tpr, c="#17202A", lw=1.5); ax.plot([0, 1], [0, 1], ls=":", c=GREY)
    ax.set_title(f"{tag}  {sym(g)}\nAUC {auc:.3f} ({row.auc_ci95_low:.3f}–{row.auc_ci95_high:.3f})", fontsize=8.5, loc="left")
    ax.set_xlabel("1 − specificity", fontsize=8); ax.tick_params(labelsize=7)
ax8[0].set_ylabel("sensitivity", fontsize=8)
fig8.tight_layout(); save(fig8, "Fig8_roc_genes")

norm = np.log2(counts.div(sf[counts.columns], axis=1) + 1)
fig9, ax9 = plt.subplots(1, 3, figsize=(6.6, 2.7))
for ax, (_, g), tag in zip(ax9, show, "ABC"):
    t, n = norm.loc[g, pairs.tumour].values, norm.loc[g, pairs.normal].values
    for a, b in zip(n, t):
        ax.plot([0, 1], [a, b], c=GREY, lw=0.4, alpha=0.5)
    v = ax.violinplot([n, t], positions=[0, 1], showmedians=True, widths=0.7)
    for body, col in zip(v["bodies"], (NOR, TUM)):
        body.set_facecolor(col); body.set_alpha(0.35)
    if g in res.index:
        padj, lfc = res.loc[g, "padj"], res.loc[g, "log2FoldChange"]
        sub = f"log2FC {lfc:.2f}, padj " + ("< 1e-300" if padj == 0 else f"{padj:.1e}")
    else:
        sub = "below DESeq2 expression filter"
    ax.set_xticks([0, 1]); ax.set_xticklabels(["normal", "tumour"], fontsize=8)
    ax.set_title(f"{tag}  {sym(g)}\n{sub}", fontsize=8.5, loc="left"); ax.tick_params(labelsize=7)
ax9[0].set_ylabel("log2(normalised count + 1)", fontsize=8)
fig9.tight_layout(); save(fig9, "Fig9_expression")
print("figures written to", figdir)
