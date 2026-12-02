import sys
import numpy as np, pandas as pd
from sklearn.feature_selection import RFE
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC, SVC

vst = pd.read_csv(sys.argv[1], index_col=0)
deg = pd.read_csv(sys.argv[2], index_col=0)
sheet = pd.read_csv(sys.argv[3], index_col=0).loc[vst.columns]
y = (sheet.tissue == "tumour").astype(int).values
X = vst.loc[vst.index.intersection(deg.index)].T.values
print("ML input genes (full-data DEGs):", X.shape[1])

Xs = StandardScaler().fit_transform(X)
cv = StratifiedKFold(5, shuffle=True, random_state=42)
lasso = LogisticRegressionCV(Cs=np.logspace(-3, 1, 20), cv=cv, penalty="l1", solver="liblinear",
                             scoring="roc_auc", max_iter=5000, random_state=42).fit(Xs, y)
lasso_idx = np.flatnonzero(lasso.coef_.ravel())
rfe = RFE(LinearSVC(C=0.1, max_iter=20000, random_state=42), n_features_to_select=20, step=1).fit(Xs[:, lasso_idx], y)
core = lasso_idx[rfe.support_]
print("LASSO genes:", len(lasso_idx), "core:", len(core))

# Selection above uses all samples (the earlier, non-nested design). The panel is then
# evaluated with sample-level folds (earlier design) and with patient-grouped folds.
groups = sheet.patient.values
gsplits = list(StratifiedGroupKFold(5, shuffle=True, random_state=42).split(X, y, groups))
rows = []
for name, idx, model in (
    ("lasso_genes_logreg", lasso_idx, LogisticRegression(max_iter=5000, random_state=42)),
    ("core20_logreg", core, LogisticRegression(max_iter=5000, random_state=42)),
    ("core20_svm", core, SVC(kernel="linear", probability=True, random_state=42)),
):
    for folds, splits in (("sample_level", cv), ("patient_grouped", gsplits)):
        p = cross_val_predict(make_pipeline(StandardScaler(), model), X[:, idx], y, cv=splits,
                              method="predict_proba")[:, 1]
        rows.append({"model": name, "folds": folds, "n_genes": len(idx), "auc": roc_auc_score(y, p)})
res = pd.DataFrame(rows)
print(res.round(4).to_string(index=False))
res.to_csv(sys.argv[4], index=False)
pd.DataFrame({"gene": vst.index.intersection(deg.index)[core]}).to_csv(
    sys.argv[4].replace(".csv", "_core20_genes.csv"), index=False)
