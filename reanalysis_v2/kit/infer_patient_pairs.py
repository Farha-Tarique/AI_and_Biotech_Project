import sys
import numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment

counts = pd.read_csv(sys.argv[1], index_col=0)
counts.index = counts.index.str.replace(r"\..*", "", regex=True)
meta = pd.read_csv(sys.argv[2]).set_index("Run").loc[counts.columns]
logc = np.log2(counts / counts.sum() * 1e6 + 1)
T = meta.index[meta.tissue == "Tumor"]; N = meta.index[meta.tissue != "Tumor"]
xist, y = "ENSG00000229807", "ENSG00000129824"
sexmask = ["ENSG00000229807","ENSG00000129824","ENSG00000067048","ENSG00000012817","ENSG00000114374",
           "ENSG00000183878","ENSG00000198692","ENSG00000099725","ENSG00000131002","ENSG00000176728"]
sex = (logc.loc[xist] > logc.loc[y]).map({True: "F", False: "M"})
expr = logc[(logc[T].mean(axis=1) > 1) & (logc[N].mean(axis=1) > 1)].drop(sexmask, errors="ignore")

def resid(m, k):
    x = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1) + 1e-9, axis=0).values.T
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    return x - (u[:, :k] * s[:k]) @ vt[:k]

K = 10
RT, RN = resid(expr[T], K), resid(expr[N], K)
genes = expr.index.to_numpy()

def match(cols):
    a = RT[:, cols]; b = RN[:, cols]
    a = (a - a.mean(1, keepdims=True)) / a.std(1, keepdims=True)
    b = (b - b.mean(1, keepdims=True)) / b.std(1, keepdims=True)
    C = a @ b.T / a.shape[1]
    r, c = linear_sum_assignment(-C)
    mutual = np.array([(C[i].argmax() == c[i]) and (C[:, c[i]].argmax() == i) for i in r])
    sorted_ = np.sort(C, axis=1)
    margin_row = C[r, c] - np.where(sorted_[:, -1] == C[r, c], sorted_[:, -2], sorted_[:, -1])
    return C, c, mutual, margin_row

cols = np.arange(len(genes))
C, c, mutual, _ = match(cols)
for it in range(4):
    seed = np.flatnonzero(mutual & (sex[T].values == sex[N[c]].values))
    a = RT[seed][:, :]; b = RN[c[seed]][:, :]
    a = (a - a.mean(0)) / (a.std(0) + 1e-9); b = (b - b.mean(0)) / (b.std(0) + 1e-9)
    gene_r = (a * b).mean(0)
    cols = np.argsort(gene_r)[::-1][:500]
    C, c, mutual, margin = match(cols)
    sexok = sex[T].values == sex[N[c]].values
    print(f"iter {it}: seeds {len(seed)}  mutual {mutual.sum()}/72  sex-concordant {sexok.sum()}/72  min margin {margin.min():.3f}")

top = pd.Series(gene_r, index=genes).sort_values(ascending=False).head(15)
print("top patient-tracking genes:", list(top.index))

half = np.random.default_rng(0).permutation(np.flatnonzero(mutual))
A, B = half[: len(half)//2], half[len(half)//2 :]
def genes_from(idx):
    a = RT[idx]; b = RN[c[idx]]
    a = (a - a.mean(0)) / (a.std(0) + 1e-9); b = (b - b.mean(0)) / (b.std(0) + 1e-9)
    return np.argsort((a * b).mean(0))[::-1][:500]
for name, train, test in (("A->B", A, B), ("B->A", B, A)):
    Cx, cx, mx, _ = match(genes_from(train))
    agree = (cx[test] == c[test]).mean()
    print(f"cross-fit {name}: held-out pairs reproduced {agree:.2%}")

pairs = pd.DataFrame({"tumour": T, "normal": N[c], "margin": margin, "mutual_best": mutual,
                      "sex_t": sex[T].values, "sex_n": sex[N[c]].values})
pairs["patient"] = [f"P{i+1:02d}" for i in range(72)]
pairs["cv_group"] = np.where(pairs.mutual_best, pairs.patient, "P_uncertain")
pairs.to_csv(sys.argv[3], index=False)
print(pairs.sort_values("margin").head(6).round(3).to_string())
