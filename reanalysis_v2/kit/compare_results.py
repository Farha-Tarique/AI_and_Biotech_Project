import sys
from pathlib import Path
import numpy as np
import pandas as pd

ref, new = Path(sys.argv[1]), Path(sys.argv[2])
tol = 1e-6
files = [
    "patient_pairs.csv", "inferred_patient_pairs.csv", "pairing_check.csv", "sample_sheet_cv.csv",
    "deseq2_paired_DEGs.csv", "deseq2_paired_all_genes.csv", "deseq2_size_factors.csv",
    "original_protocol_auc.csv", "original_protocol_auc_core20_genes.csv",
    *[f"{d}/{f}" for d in ("final_strict", "final_lenient") for f in (
        "performance_summary.csv", "fold_metrics.csv", "fold_assignments.csv", "stability_scores.csv",
        "threshold_sensitivity.csv", "single_gene_oof_auc.csv", "full_data_selection.csv",
        "gene_stability_and_auc.csv")],
]
ok_all = True
for f in files:
    if not (ref / f).exists() or not (new / f).exists():
        print(f"FAIL  {f}: missing in {'reference' if not (ref / f).exists() else 'new run'}"); ok_all = False; continue
    a, b = pd.read_csv(ref / f), pd.read_csv(new / f)
    if a.shape != b.shape or list(a.columns) != list(b.columns):
        print(f"FAIL  {f}: shape {a.shape} vs {b.shape}"); ok_all = False; continue
    txt = a.select_dtypes(exclude="number").columns
    num = a.select_dtypes(include="number").columns
    same_txt = a[txt].astype(str).equals(b[txt].astype(str))
    diff = np.nanmax(np.abs(a[num].values - b[num].values)) if len(num) else 0.0
    nan_ok = (a[num].isna().values == b[num].isna().values).all() if len(num) else True
    ok = same_txt and nan_ok and diff <= tol
    ok_all &= ok
    print(f"{'PASS' if ok else 'FAIL'}  {f}: text identical={same_txt}, max numeric diff={diff:.2e}")
print("\nALL IDENTICAL (within 1e-6)" if ok_all else "\nDIFFERENCES FOUND - see FAIL lines")
sys.exit(0 if ok_all else 1)
