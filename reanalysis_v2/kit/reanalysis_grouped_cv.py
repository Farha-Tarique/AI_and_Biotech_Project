import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_selection import RFE
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import accuracy_score, f1_score, precision_score, recall_score, roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC


def load(expr_path, sheet_path):
    expr = pd.read_csv(expr_path, index_col=0)
    sheet = pd.read_csv(sheet_path)
    sheet = sheet.set_index("sample").loc[expr.columns]
    X = expr.T.values.astype(float)
    y = (sheet["tissue"].str.lower() == "tumour").astype(int).values
    groups = sheet["patient"].astype(str).values
    return X, y, groups, expr.index.to_numpy()


def prefilter(X_train, n_top, min_mean):
    keep = np.where(X_train.mean(axis=0) >= min_mean)[0]
    var = X_train[:, keep].var(axis=0)
    return keep[np.argsort(var)[::-1][:n_top]]


def select(X, y, groups, cfg, seed):
    idx = prefilter(X, cfg["n_top"], cfg["min_mean"])
    Xs = StandardScaler().fit_transform(X[:, idx])
    inner = list(GroupKFold(n_splits=cfg["inner_k"]).split(Xs, y, groups))

    lasso = LogisticRegressionCV(
        Cs=np.logspace(-3, 1, 20), cv=inner, penalty="l1", solver="liblinear",
        scoring="roc_auc", max_iter=5000, random_state=seed,
    ).fit(Xs, y)
    lasso_set = set(idx[np.flatnonzero(lasso.coef_.ravel())])

    rfe = RFE(LinearSVC(C=cfg["svm_C"], max_iter=20000, dual=True, random_state=seed),
              n_features_to_select=cfg["rfe_k"], step=0.1).fit(Xs, y)
    rfe_set = set(idx[rfe.support_])

    return lasso_set, rfe_set, lasso_set & rfe_set


def fit_predict(X_tr, y_tr, X_te, genes):
    genes = sorted(genes)
    if not genes:
        return np.full(len(X_te), y_tr.mean())
    sc = StandardScaler().fit(X_tr[:, genes])
    clf = LogisticRegression(penalty="l2", C=1.0, max_iter=5000)
    clf.fit(sc.transform(X_tr[:, genes]), y_tr)
    return clf.predict_proba(sc.transform(X_te[:, genes]))[:, 1]


def cluster_bootstrap_auc(y, p, groups, n_boot, rng):
    pats = np.unique(groups)
    by_pat = {g: np.flatnonzero(groups == g) for g in pats}
    aucs = []
    for _ in range(n_boot):
        draw = rng.choice(pats, size=len(pats), replace=True)
        ix = np.concatenate([by_pat[g] for g in draw])
        if len(np.unique(y[ix])) == 2:
            aucs.append(roc_auc_score(y[ix], p[ix]))
    return np.percentile(aucs, [2.5, 97.5])


def metrics(y, p):
    yhat = (p >= 0.5).astype(int)
    return {
        "auc": roc_auc_score(y, p),
        "accuracy": accuracy_score(y, yhat),
        "precision": precision_score(y, yhat, zero_division=0),
        "recall": recall_score(y, yhat),
        "f1": f1_score(y, yhat),
    }


def outer_splits(X, y, groups, cfg):
    return [list(StratifiedGroupKFold(n_splits=cfg["outer_k"], shuffle=True, random_state=rep).split(X, y, groups))
            for rep in range(cfg["repeats"])]


def fast_auc(y, s):
    r = pd.Series(s).rank().values
    n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def single_gene_oof(X, y, groups, splits, gene_idx, n_boot, seed):
    """Out-of-fold AUC of a one-gene logistic regression, same patient-grouped outer folds."""
    pats = np.unique(groups)
    by_pat = {g: np.flatnonzero(groups == g) for g in pats}
    rng = np.random.default_rng(seed)
    draws = [np.concatenate([by_pat[g] for g in rng.choice(pats, size=len(pats), replace=True)])
             for _ in range(n_boot)]
    rows = []
    for g in gene_idx:
        reps = []
        for rep in splits:
            p = np.zeros(len(y))
            for tr, te in rep:
                p[te] = fit_predict(X[tr], y[tr], X[te], [g])
            reps.append(p)
        p = np.mean(reps, axis=0)
        boot = [fast_auc(y[ix], p[ix]) for ix in draws]
        rows.append({"gene_idx": g, "auc_oof": roc_auc_score(y, p),
                     "auc_ci95_low": np.percentile(boot, 2.5), "auc_ci95_high": np.percentile(boot, 97.5)})
    return pd.DataFrame(rows)


def nested_cv(X, y, groups, cfg, splits):
    fold_rows, sel_counts, oof = [], {}, {}
    single_rows = []
    for rep in range(cfg["repeats"]):
        preds = {m: np.zeros(len(y)) for m in ("lasso", "svm_rfe", "consensus")}
        for k, (tr, te) in enumerate(splits[rep]):
            assert not set(groups[tr]) & set(groups[te])
            lasso_set, rfe_set, cons = select(X[tr], y[tr], groups[tr], cfg, seed=rep * 100 + k)
            for g in cons:
                sel_counts[g] = sel_counts.get(g, 0) + 1
            for name, genes in (("lasso", lasso_set), ("svm_rfe", rfe_set), ("consensus", cons)):
                p = fit_predict(X[tr], y[tr], X[te], genes)
                preds[name][te] = p
                fold_rows.append({"repeat": rep, "fold": k, "model": name, "n_genes": len(genes),
                                  **metrics(y[te], p)})
            for g in cons:
                single_rows.append({"repeat": rep, "fold": k, "gene_idx": g,
                                    "auc": roc_auc_score(y[te], X[te, g])})
        for name, p in preds.items():
            oof.setdefault(name, []).append(p)
    return pd.DataFrame(fold_rows), sel_counts, oof, pd.DataFrame(single_rows)


def bootstrap_stability(X, y, groups, cfg):
    rng = np.random.default_rng(cfg["seed"])
    pats = np.unique(groups)
    by_pat = {g: np.flatnonzero(groups == g) for g in pats}
    counts = {}
    for b in range(cfg["n_boot_stab"]):
        draw = rng.choice(pats, size=len(pats), replace=True)
        ix = np.concatenate([by_pat[g] for g in draw])
        # Keep the original patient label: copies of a patient drawn more than once
        # must stay in the same inner fold, otherwise they leak across the LASSO tuning split.
        _, _, cons = select(X[ix], y[ix], groups[ix], cfg, seed=10_000 + b)
        for g in cons:
            counts[g] = counts.get(g, 0) + 1
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expr", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", default="results")
    ap.add_argument("--config", default=None)
    ap.add_argument("--report-genes", nargs="*", default=[],
                    help="extra gene IDs to include in the single-gene AUC table even if never selected")
    args = ap.parse_args()

    cfg = {"repeats": 10, "outer_k": 5, "inner_k": 5, "n_top": 2000, "min_mean": 1.0,
           "rfe_k": 20, "svm_C": 0.1, "n_boot_stab": 200, "n_boot_ci": 2000,
           "stab_threshold": 0.4, "auc_threshold": 0.7, "seed": 2027}
    if args.config:
        cfg.update(json.loads(Path(args.config).read_text()))

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    X, y, groups, genes = load(args.expr, args.samples)
    samples = pd.read_csv(args.expr, index_col=0, nrows=0).columns

    splits = outer_splits(X, y, groups, cfg)
    pd.DataFrame([{"repeat": rep, "fold": k, "sample": samples[i], "patient": groups[i],
                   "tissue": "tumour" if y[i] else "normal"}
                  for rep, rs in enumerate(splits) for k, (_, te) in enumerate(rs) for i in te]
                 ).to_csv(out / "fold_assignments.csv", index=False)

    folds, cv_counts, oof, single = nested_cv(X, y, groups, cfg, splits)
    folds.to_csv(out / "fold_metrics.csv", index=False)

    rng = np.random.default_rng(cfg["seed"])
    summary = []
    for name, reps in oof.items():
        p_mean = np.mean(reps, axis=0)
        lo, hi = cluster_bootstrap_auc(y, p_mean, groups, cfg["n_boot_ci"], rng)
        f = folds[folds.model == name]
        summary.append({"model": name, "auc_fold_mean": f.auc.mean(), "auc_fold_sd": f.auc.std(),
                        "auc_pooled_oof": roc_auc_score(y, p_mean), "ci95_low": lo, "ci95_high": hi,
                        "accuracy": f.accuracy.mean(), "precision": f.precision.mean(),
                        "recall": f.recall.mean(), "f1": f.f1.mean(),
                        "median_n_genes": f.n_genes.median()})
    pd.DataFrame(summary).to_csv(out / "performance_summary.csv", index=False)

    boot_counts = bootstrap_stability(X, y, groups, cfg)
    n_cv = cfg["repeats"] * cfg["outer_k"]
    all_g = sorted(set(cv_counts) | set(boot_counts))
    stab = pd.DataFrame({
        "gene": genes[all_g],
        "f_cv": [cv_counts.get(g, 0) / n_cv for g in all_g],
        "f_boot": [boot_counts.get(g, 0) / cfg["n_boot_stab"] for g in all_g],
    })
    stab["stability"] = (stab.f_cv + stab.f_boot) / 2
    stab.sort_values("stability", ascending=False).to_csv(out / "stability_scores.csv", index=False)

    # Full-data run: defines the reported panel only (descriptive, never used for performance).
    lasso_full, rfe_full, cons_full = select(X, y, groups, cfg, seed=cfg["seed"])
    panel_idx = sorted(lasso_full | rfe_full)
    panel = pd.DataFrame({"gene": genes[panel_idx],
                          "in_lasso": [g in lasso_full for g in panel_idx],
                          "in_svm_rfe": [g in rfe_full for g in panel_idx],
                          "in_consensus": [g in cons_full for g in panel_idx]})
    panel.to_csv(out / "full_data_selection.csv", index=False)

    # Single-gene out-of-fold AUC (one-gene logistic regression, same outer folds) with
    # patient-level bootstrap CI, for every gene ever selected and every full-data gene.
    pos = {g: i for i, g in enumerate(genes)}
    gidx = sorted(set(all_g) | set(panel_idx) | {pos[g] for g in args.report_genes if g in pos})
    sg = single_gene_oof(X, y, groups, splits, gidx, cfg["n_boot_ci"], cfg["seed"] + 1)
    sg.insert(0, "gene", genes[sg.gene_idx]); sg = sg.drop(columns="gene_idx")
    sg = sg.merge(stab, on="gene", how="left").fillna({"f_cv": 0.0, "f_boot": 0.0, "stability": 0.0})
    sg = sg.merge(panel, on="gene", how="left").fillna({"in_lasso": False, "in_svm_rfe": False, "in_consensus": False})
    sg.sort_values(["stability", "auc_oof"], ascending=False).to_csv(out / "gene_stability_and_auc.csv", index=False)

    thr = pd.DataFrame([{"threshold": t, "panel_size": int((stab.stability >= t).sum()),
                         "n_meeting_both_auc070": int(((sg.stability >= t) & (sg.auc_oof >= cfg["auc_threshold"])).sum())}
                        for t in np.round(np.arange(0.2, 0.95, 0.05), 2)])
    thr.to_csv(out / "threshold_sensitivity.csv", index=False)

    if not single.empty:
        single["gene"] = genes[single.gene_idx]
        (single.groupby("gene").auc.agg(["mean", "std", "count"])
         .sort_values("mean", ascending=False).to_csv(out / "single_gene_oof_auc.csv"))

    (out / "config_used.json").write_text(json.dumps(cfg, indent=2))
    print(pd.DataFrame(summary).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
