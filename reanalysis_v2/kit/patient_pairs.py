"""Patient pairing taken from the GEO sample titles of GSE156451.

GEO titles are 'T<k>-RNA' (tumour) and 'N<k>-RNA' (native tissue); <k> is the
submitter's patient number, so T<k> and N<k> come from the same patient.
Usage: patient_pairs.py METADATA GEO_TITLES OUT_CSV
"""
import sys
import pandas as pd

meta_path, titles_path, out_path = sys.argv[1:4]
meta = (pd.read_csv(meta_path)[["Run", "GEO_Accession (exp)", "tissue"]]
        .rename(columns={"GEO_Accession (exp)": "gsm"}))
titles = pd.read_csv(titles_path)
m = meta.merge(titles, on="gsm", how="left", validate="one_to_one")
assert m.title.notna().all(), "metadata sample missing from GEO title table"

parsed = m.title.str.extract(r"^(?P<kind>[TN])(?P<pid>\d+)-RNA$")
assert parsed.notna().all().all(), "unexpected GEO title format"
m = m.join(parsed)
m["pid"] = m.pid.astype(int)
assert ((m.kind == "T") == (m.tissue == "Tumor")).all(), "GEO title prefix disagrees with SRA tissue"

T = m[m.kind == "T"].set_index("pid")
N = m[m.kind == "N"].set_index("pid")
assert not T.index.duplicated().any() and not N.index.duplicated().any()
assert set(T.index) == set(N.index) and len(T) == 72, "every patient must have exactly one T and one N"

pids = sorted(T.index)
pairs = pd.DataFrame({
    "patient": [f"P{p:02d}" for p in pids],
    "tumour": T.loc[pids, "Run"].values,
    "normal": N.loc[pids, "Run"].values,
    "gsm_tumour": T.loc[pids, "gsm"].values,
    "gsm_normal": N.loc[pids, "gsm"].values,
    "geo_title_tumour": T.loc[pids, "title"].values,
    "geo_title_normal": N.loc[pids, "title"].values,
})
pairs["cv_group"] = pairs.patient
pairs.to_csv(out_path, index=False)
print(f"patients: {len(pairs)} (GEO patient numbers {pids[0]}-{pids[-1]}, {80 - len(pairs)} numbers unused)")
