"""Frozen external validation of the GSE156451 results in TCGA-COAD/READ.

Nothing is re-selected or re-tuned on TCGA for the frozen tests: genes, directions, scaling of the
classifier and its coefficients all come from GSE156451.  TCGA data enter only as (i) per-gene
standardisation inside TCGA (label-free) and (ii) the test labels.

Usage:
  tcga_validation.py GSE_RUN_DIR GSE_COUNTS GENCODE_TSV TCGA_FILES_JSON TCGA_FILE_DIR OUT_DIR

Tests
  1  paired DESeq2 in TCGA (patients with tumour + normal): replication of GSE DEGs
  2  frozen single-gene tests (direction fixed from GSE; no fitting): AUC, paired sign test
  3  frozen multi-gene models (fitted on GSE VST, applied unchanged): 17-gene panel, SPP1+INHBA,
     LASSO and SVM-RFE gene sets
  4  random-panel baseline: 1,000 random 17-gene sets (all tested genes / DEGs only) through the
     identical frozen procedure, to show how much of the AUC any gene set achieves
  5  independent re-selection in TCGA (not frozen; tests reproducibility of the selection itself)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.stats import binomtest, hypergeom, spearmanr, wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
import reanalysis_grouped_cv as rg  # noqa: E402

run, gse_counts_p, gencode_p, files_json, file_dir, out = (Path(a) for a in sys.argv[1:7])
out.mkdir(parents=True, exist_ok=True)
SEED, NBOOT = 2027, 2000
rng = np.random.default_rng(SEED)
inf = DefaultInference(n_cpus=2)
log = open(out / "tcga_validation_log.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n")


gencode = pd.read_csv(gencode_p, sep="\t", index_col=0)
sym = lambda g: gencode.gene_name.get(g, g)  # noqa: E731

# ---------------- 0. TCGA sample selection and count matrix ----------------
hits = json.load(open(files_json))["data"]["hits"]
rows = []
for h in hits:
    c = h["cases"][0]; s = c["samples"][0]
    rows.append({"file_id": h["file_id"], "file_name": h["file_name"], "md5sum": h["md5sum"],
                 "project": c["project"]["project_id"], "patient": c["submitter_id"],
                 "sample": s["submitter_id"], "sample_type": s["sample_type"],
                 "tissue": "tumour" if s["sample_type"] == "Primary Tumor" else "normal"})
meta = pd.DataFrame(rows).sort_values(["patient", "tissue", "sample", "file_id"])
meta["n_files_same_patient_tissue"] = meta.groupby(["patient", "tissue"]).file_id.transform("size")
meta = meta.drop_duplicates(["patient", "tissue"], keep="first")   # one sample per patient and tissue
both = meta.groupby("patient").tissue.nunique().pipe(lambda s: s[s == 2].index)
meta["paired"] = meta.patient.isin(both)
meta["col"] = meta["sample"] + "|" + meta.file_id.str[:8]
meta.to_csv(out / "tcga_samples_used.csv", index=False)
say(f"TCGA samples used: {len(meta)} ({(meta.tissue == 'tumour').sum()} tumour, {(meta.tissue == 'normal').sum()} normal); "
    f"patients with both: {len(both)}")

cols = {}
for r in meta.itertuples():
    t = pd.read_csv(file_dir / r.file_name, sep="\t", comment="#", usecols=["gene_id", "unstranded"])
    t = t[t.gene_id.str.startswith("ENSG") & ~t.gene_id.str.endswith("_PAR_Y")]
    cols[r.col] = pd.Series(t.unstranded.values, index=t.gene_id.str.split(".").str[0])
tc = pd.DataFrame(cols).astype(int)
say("TCGA genes:", tc.shape[0])

# ---------------- GSE frozen inputs ----------------
gse_res = pd.read_csv(run / "deseq2_paired_all_genes.csv", index_col=0)
gse_deg = pd.read_csv(run / "deseq2_paired_DEGs.csv", index_col=0)
gse_vst = pd.read_csv(run / "vst_matrix.csv", index_col=0)
gse_l2 = pd.read_csv(run / "log2norm_lenient.csv", index_col=0)
sheet = pd.read_csv(run / "sample_sheet_cv.csv").set_index("sample")
y_gse = (sheet.loc[gse_vst.columns, "tissue"] == "tumour").astype(int).values
sel = pd.read_csv(run / "final_strict/full_data_selection.csv")
stab = pd.read_csv(run / "final_strict/gene_stability_and_auc.csv")
stab_l = pd.read_csv(run / "final_lenient/gene_stability_and_auc.csv")
panel = list(sel[sel.in_consensus].gene)
lasso_g, rfe_g = list(sel[sel.in_lasso].gene), list(sel[sel.in_svm_rfe].gene)
SPP1, INHBA = "ENSG00000118785", "ENSG00000122641"
missing = [g for g in panel + lasso_g + rfe_g if g not in tc.index]
say("panel genes missing in TCGA:", [sym(g) for g in missing])


def boot_ci(y, s, groups, n=NBOOT):
    return rg.cluster_bootstrap_auc(y, s, groups, n, rng)


# ---------------- 1. paired DESeq2 in TCGA ----------------
pm = meta[meta.paired].set_index("col")
cts = tc[pm.index]
keep = (cts >= 10).sum(axis=1) >= len(both)          # same rule as GSE: >=10 counts in >= n_patients samples
dds = DeseqDataSet(counts=cts[keep].T, metadata=pm[["patient", "tissue"]], design="~ patient + tissue",
                   refit_cooks=True, inference=inf, quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["tissue", "tumour", "normal"], alpha=0.05, inference=inf, quiet=True)
st.summary()
tres = st.results_df
tres.to_csv(out / "tcga_paired_deseq2_all_genes.csv")
tdeg = tres[(tres.padj < 0.05) & (tres.log2FoldChange.abs() >= 1)]
say(f"TCGA paired DESeq2: {keep.sum()} genes tested, {len(tdeg)} DEGs")
common = gse_deg.index.intersection(tres.index)
d = pd.DataFrame({"gse_lfc": gse_deg.loc[common, "log2FoldChange"], "tcga_lfc": tres.loc[common, "log2FoldChange"],
                  "tcga_padj": tres.loc[common, "padj"]})
d["same_direction"] = np.sign(d.gse_lfc) == np.sign(d.tcga_lfc)
d["replicated"] = d.same_direction & (d.tcga_padj < 0.05)
d["replicated_strict"] = d.replicated & (d.tcga_lfc.abs() >= 1)
d.insert(0, "symbol", [sym(g) for g in d.index])
d.to_csv(out / "tcga_replication_of_gse_degs.csv")
shared = gse_res.index.intersection(tres.index)
rho = spearmanr(gse_res.loc[shared, "log2FoldChange"], tres.loc[shared, "log2FoldChange"]).statistic
deg_rep = {"gse_degs": len(gse_deg), "tested_in_tcga": len(common),
           "same_direction": int(d.same_direction.sum()), "same_direction_padj_lt_0.05": int(d.replicated.sum()),
           "same_direction_padj_lt_0.05_abs_lfc_ge_1": int(d.replicated_strict.sum()),
           "tcga_degs": len(tdeg), "genes_tested_both": len(shared), "spearman_lfc_all_tested": rho}
say("DEG replication:", deg_rep)

# ---------------- expression matrices for the frozen tests ----------------
genes_vst = gse_vst.index.intersection(tc.index)


def tcga_vst(cols_):
    dd = DeseqDataSet(counts=tc.loc[genes_vst, cols_].T, metadata=meta.set_index("col").loc[cols_, ["tissue"]],
                      design="~ tissue", inference=inf, quiet=True)
    dd.vst(use_design=False)
    lognorm = np.log2(tc.loc[:, cols_].T.div(dd.obs["size_factors"], axis=0) + 1).T
    return pd.DataFrame(dd.layers["vst_counts"].T, index=genes_vst, columns=cols_), lognorm


sets = {"paired": list(pm.index), "all": list(meta.col)}
mats = {k: tcga_vst(v) for k, v in sets.items()}
ylab = {k: (meta.set_index("col").loc[v, "tissue"] == "tumour").astype(int).values for k, v in sets.items()}
grp = {k: meta.set_index("col").loc[v, "patient"].values for k, v in sets.items()}

# ---------------- 2. frozen single-gene tests ----------------
gse_norm_cols_t = sheet.index[sheet.tissue == "tumour"]; gse_norm_cols_n = sheet.index[sheet.tissue == "normal"]
direction = np.sign(gse_l2[gse_norm_cols_t].mean(axis=1) - gse_l2[gse_norm_cols_n].mean(axis=1))
report = {**{g: "panel" for g in panel},
          "ENSG00000187848": "prioritised (sensitivity analysis)", "ENSG00000204869": "prioritised (sensitivity analysis)",
          "ENSG00000272620": "earlier submission", "ENSG00000130600": "earlier submission", "ENSG00000172023": "earlier submission"}
pri_primary = set(stab[(stab.stability >= 0.4) & (stab.auc_oof >= 0.7)].gene)
pri_sens = set(stab_l[(stab_l.stability >= 0.4) & (stab_l.auc_oof >= 0.7)].gene)
sg = []
for g, role in report.items():
    if g not in tc.index:
        sg.append({"gene": g, "symbol": sym(g), "role": role, "note": "absent from TCGA annotation"}); continue
    rec = {"gene": g, "symbol": sym(g), "role": role,
           "prioritised_primary": g in pri_primary, "prioritised_sensitivity": g in pri_sens,
           "gse_direction": "up" if direction[g] > 0 else "down",
           "gse_stability_S": stab.set_index("gene").stability.get(g, np.nan),
           "gse_oof_auc": stab.set_index("gene").auc_oof.get(g, np.nan)}
    for k in sets:
        x = mats[k][1].loc[g].values * direction[g]          # frozen direction, no fitting
        a = roc_auc_score(ylab[k], x); lo, hi = boot_ci(ylab[k], x, grp[k])
        rec |= {f"tcga_{k}_auc": a, f"tcga_{k}_ci_low": lo, f"tcga_{k}_ci_high": hi}
    lm = mats["paired"][1].loc[g]
    tv = lm[pm.index[pm.tissue == "tumour"]].groupby(pm.patient[pm.tissue == "tumour"].values).first()
    nv = lm[pm.index[pm.tissue == "normal"]].groupby(pm.patient[pm.tissue == "normal"].values).first()
    diff = (tv - nv.loc[tv.index]) * direction[g]
    rec |= {"tcga_paired_frac_expected_direction": (diff > 0).mean(),
            "tcga_paired_wilcoxon_p": wilcoxon(diff).pvalue if (diff != 0).any() else 1.0,
            "tcga_paired_log2fc": tres.log2FoldChange.get(g, np.nan), "tcga_paired_padj": tres.padj.get(g, np.nan),
            "tcga_tested_in_deseq2": g in tres.index}
    sg.append(rec)
sg = pd.DataFrame(sg)
sg.to_csv(out / "tcga_single_gene_frozen.csv", index=False)
say(sg[["symbol", "role", "gse_direction", "tcga_paired_auc", "tcga_paired_ci_low", "tcga_paired_ci_high",
        "tcga_all_auc", "tcga_paired_frac_expected_direction"]].round(3).to_string(index=False))


# ---------------- 3. frozen multi-gene models ----------------
def frozen_model(genes):
    genes = [g for g in genes if g in genes_vst]
    Xg = gse_vst.loc[genes].T.values
    sc = StandardScaler().fit(Xg)
    clf = LogisticRegression(penalty="l2", C=1.0, max_iter=5000).fit(sc.transform(Xg), y_gse)
    return genes, clf


def apply_frozen(genes, clf, k):
    Xt = mats[k][0].loc[genes].T.values
    Xt = (Xt - Xt.mean(0)) / Xt.std(0)                      # label-free per-gene standardisation inside TCGA
    return clf.predict_proba(Xt)[:, 1]


models = {"17-gene consensus panel": panel, "SPP1 + INHBA": [SPP1, INHBA],
          "SVM-RFE genes (20)": rfe_g, "LASSO genes (60)": lasso_g}
mm, preds = [], {}
for name, genes in models.items():
    gs, clf = frozen_model(genes)
    for k in sets:
        p = apply_frozen(gs, clf, k); preds[(name, k)] = p
        lo, hi = boot_ci(ylab[k], p, grp[k]); yk = ylab[k]; yhat = (p >= 0.5).astype(int)
        mm.append({"model": name, "n_genes": len(gs), "tcga_set": k, "n_tumour": int(yk.sum()),
                   "n_normal": int((1 - yk).sum()), "auc": roc_auc_score(yk, p), "ci_low": lo, "ci_high": hi,
                   "sensitivity_at_0.5": yhat[yk == 1].mean(), "specificity_at_0.5": 1 - yhat[yk == 0].mean()})
mm = pd.DataFrame(mm)
for k in sets:
    pd.DataFrame({m: preds[(m, k)] for m in models} | {"tissue": np.where(ylab[k] == 1, "tumour", "normal"),
                                                     "patient": grp[k]}, index=sets[k]
                 ).to_csv(out / f"tcga_frozen_model_predictions_{k}.csv")

# ---------------- 4. random-panel baseline ----------------
pool_all = [g for g in genes_vst]
pool_deg = [g for g in gse_deg.index if g in genes_vst]
rand = []
for pool_name, pool in (("random 17 tested genes", pool_all), ("random 17 DEGs", pool_deg)):
    for b in range(1000):
        gs = list(rng.choice(pool, size=len(panel), replace=False))
        gs, clf = frozen_model(gs)
        rec = {"pool": pool_name, "draw": b}
        for k in sets:
            rec[f"auc_{k}"] = roc_auc_score(ylab[k], apply_frozen(gs, clf, k))
        rand.append(rec)
rand = pd.DataFrame(rand)
rand.to_csv(out / "tcga_random_panel_baseline.csv", index=False)
for k in sets:
    real = mm[(mm.model == "17-gene consensus panel") & (mm.tcga_set == k)].auc.iloc[0]
    for pool_name, r in rand.groupby("pool"):
        v = r[f"auc_{k}"]
        mm = pd.concat([mm, pd.DataFrame([{
            "model": pool_name + " (1,000 draws)", "n_genes": len(panel), "tcga_set": k,
            "auc": v.median(), "ci_low": v.quantile(0.05), "ci_high": v.quantile(0.95),
            "panel_percentile": (v < real).mean()}])])
mm.to_csv(out / "tcga_frozen_models.csv", index=False)
say(mm.round(3).to_string(index=False))

# ---------------- 5. independent re-selection in TCGA (paired set; not frozen) ----------------
cfg = json.loads((run / "final_strict/config_used.json").read_text())
Xp = mats["paired"][0].T.values
las, rfe, cons = rg.select(Xp, ylab["paired"], grp["paired"], cfg, seed=cfg["seed"])
tg = mats["paired"][0].index.to_numpy()
cons_t = set(tg[list(cons)])
ov = cons_t & set(panel)
N, K, n = len(tg), len(set(panel) & set(tg)), len(cons_t)
reselect = {"tcga_lasso": len(las), "tcga_svm_rfe": len(rfe), "tcga_consensus": n,
            "overlap_with_gse_panel": len(ov), "overlap_genes": ", ".join(sorted(sym(g) for g in ov)),
            "expected_by_chance": K * n / N, "hypergeom_p": hypergeom.sf(len(ov) - 1, N, K, n),
            "spp1_selected": SPP1 in cons_t, "inhba_selected": INHBA in cons_t,
            "tcga_consensus_genes": ", ".join(sorted(sym(g) for g in cons_t))}
pd.DataFrame([reselect]).to_csv(out / "tcga_independent_reselection.csv", index=False)
say("independent re-selection:", reselect)
json.dump({"deg_replication": deg_rep, "reselection": {k: (v if not isinstance(v, (np.floating, np.bool_)) else v.item())
                                                       for k, v in reselect.items()}},
          open(out / "tcga_summary.json", "w"), indent=1, default=float)
say("sign test, panel genes with expected direction in TCGA paired data:",
    binomtest(int((sg[sg.role == 'panel'].tcga_paired_frac_expected_direction > 0.5).sum()), int((sg.role == 'panel').sum())).pvalue)
log.close()
