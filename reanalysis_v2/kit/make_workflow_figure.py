"""Fig. 1 workflow diagram for the revised manuscript (v3).

Shows LASSO and SVM-RFE running in parallel on the same candidates inside patient-grouped
nested CV, GEO-title patient pairing, and the frozen TCGA validation step.
Usage: make_workflow_figure.py OUT_PREFIX   (writes OUT_PREFIX.png and OUT_PREFIX.pdf)
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

matplotlib.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                            "pdf.fonttype": 42, "svg.hashsalt": "fig1",
                            "savefig.dpi": 600})
INK, EDGE = "#1f2328", "#5b6b7a"
C_DATA, C_DE, C_ML, C_OUT, C_EXT = "#e8eef6", "#eaf3ea", "#fdf2e3", "#f3eaf6", "#e6f2f2"

fig, ax = plt.subplots(figsize=(11, 6.4))
ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")


def box(x, y, w, h, text, fc, bold=False, fs=8):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.2",
                                fc=fc, ec=EDGE, lw=0.8))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", color=INK, fontsize=fs,
            fontweight="bold" if bold else "normal", linespacing=1.25)


def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=9,
                                 lw=0.9, color=INK, shrinkA=0, shrinkB=0))


# row 1: data and differential expression
box(1, 49, 21, 9, "GSE156451\n72 patients, 144 samples\n(tumour + matched normal)", C_DATA)
box(26, 49, 22, 9, "fastp · HISAT2 · featureCounts\nGENCODE v38 counts\nMultiQC (all 144 kept)", C_DATA)
box(52, 49, 21, 9, "Patient pairing from\nGEO sample titles (checked by\nsex genes and blind matching)", C_DATA)
box(77, 49, 22, 9, "Paired DESeq2\n~ patient + tissue\n4,270 DEGs → GO / KEGG", C_DE)
arrow(22.6, 53.5, 25.4, 53.5); arrow(48.6, 53.5, 51.4, 53.5); arrow(73.6, 53.5, 76.4, 53.5)

# nested CV frame
ax.add_patch(FancyBboxPatch((1, 13), 72, 31, boxstyle="round,pad=0.3,rounding_size=1.5",
                            fc="white", ec=EDGE, lw=0.9, ls=(0, (4, 2))))
ax.text(2.5, 42, "Patient-grouped nested CV: 5 outer folds × 10 repeats; both samples of a patient in one fold.\n"
                 "Every step below is re-run inside each training set (and in 200 patient-level bootstraps).",
        ha="left", va="top", fontsize=7.4, color=INK, style="italic")
box(4, 26, 17, 8.5, "Training set only:\nmean ≥ 1, top 2,000\nby variance, z-score", C_ML)
box(26, 30.5, 19, 7, "LASSO logistic\n(C tuned, inner grouped CV)", C_ML)
box(26, 18.5, 19, 7, "Linear SVM-RFE\n(C = 0.1, to 20 genes)", C_ML)
box(50, 24.5, 20, 9, "Consensus =\nLASSO ∩ SVM-RFE\n→ L2 logistic, predict\nheld-out patients", C_ML)
arrow(21.6, 31.5, 25.4, 34); arrow(21.6, 29, 25.4, 22)
arrow(45.6, 34, 49.4, 31); arrow(45.6, 22, 49.4, 27)
ax.text(35.5, 27.2, "run in parallel,\nindependently", ha="center", va="center", fontsize=7, color=EDGE)
arrow(80, 48.4, 73.6, 42.5)  # DESeq2 VST matrix into the nested CV
ax.text(74.5, 46.2, "VST, 15,791 genes", fontsize=7, color=EDGE, ha="right")

# outputs column
box(77, 33, 22, 11.5, "Out-of-fold ROC-AUC\n(patient-bootstrap 95% CI,\nfold mean ± SD)", C_OUT)
box(77, 18, 22, 11.5, "Stability S = ½ f_CV + ½ f_boot\nprioritise S ≥ 0.40 and\nsingle-gene AUC ≥ 0.70", C_OUT)
arrow(70.6, 31.5, 76.4, 37); arrow(70.6, 27, 76.4, 24)

# external validation
box(1, 1.5, 72, 8.5, "Frozen external validation in TCGA-COAD/READ (675 samples; 50 tumour–normal pairs)\n"
                     "DEG replication · single genes, direction fixed from GSE · GSE-fitted models applied unchanged\n"
                     "1,000 random 17-gene panels · independent re-selection in TCGA", C_EXT, fs=7.4)
box(77, 1.5, 22, 8.5, "Version-locked pipeline\nrun_all.sh\nbyte-identical reruns", C_DATA, fs=7.4)
arrow(61, 24.0, 61, 10.6)

out = sys.argv[1]
fig.savefig(out + ".png", bbox_inches="tight", metadata={"Software": None})
fig.savefig(out + ".pdf", bbox_inches="tight", metadata={"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None})
print("wrote", out + ".png", out + ".pdf")
