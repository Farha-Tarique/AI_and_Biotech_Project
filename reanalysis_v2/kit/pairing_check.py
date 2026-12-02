"""Independent checks of the GEO-title pairing.

Compares GEO pairs with (a) the blind expression-based matching from
infer_patient_pairs.py and (b) sex inferred from XIST vs RPS4Y1.
Usage: pairing_check.py COUNTS GEO_PAIRS INFERRED_PAIRS OUT_CSV
"""
import sys
import numpy as np
import pandas as pd

counts_path, geo_path, inf_path, out_path = sys.argv[1:5]
counts = pd.read_csv(counts_path, index_col=0)
logc = np.log2(counts / counts.sum() * 1e6 + 1)
sex = (logc.loc["ENSG00000229807"] > logc.loc["ENSG00000129824"]).map({True: "F", False: "M"})

geo = pd.read_csv(geo_path)
inf = pd.read_csv(inf_path).set_index("tumour")
geo["sex_tumour"] = sex[geo.tumour].values
geo["sex_normal"] = sex[geo.normal].values
geo["sex_concordant"] = geo.sex_tumour == geo.sex_normal
geo["expr_inferred_normal"] = inf.loc[geo.tumour, "normal"].values
geo["expr_mutual_best"] = inf.loc[geo.tumour, "mutual_best"].values
geo["expr_margin"] = inf.loc[geo.tumour, "margin"].values
geo["expr_agrees_with_geo"] = geo.normal == geo.expr_inferred_normal
geo.to_csv(out_path, index=False)

n = len(geo)
print(f"sex concordant (XIST vs RPS4Y1): {geo.sex_concordant.sum()}/{n}; "
      f"females {(geo.sex_tumour == 'F').sum()}, males {(geo.sex_tumour == 'M').sum()}")
print(f"blind expression matching agrees with GEO: {geo.expr_agrees_with_geo.sum()}/{n}")
for flag, sub in geo.groupby("expr_mutual_best"):
    print(f"  mutual_best={flag}: {sub.expr_agrees_with_geo.sum()}/{len(sub)}")
