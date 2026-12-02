import sys
import pandas as pd

p = pd.read_csv(sys.argv[1])
s = pd.concat([
    pd.DataFrame({"sample": p.tumour, "patient": p.cv_group, "tissue": "tumour"}),
    pd.DataFrame({"sample": p.normal, "patient": p.cv_group, "tissue": "normal"}),
])
s.to_csv(sys.argv[2], index=False)
