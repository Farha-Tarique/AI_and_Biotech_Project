import sys
import numpy as np
import pandas as pd

c = pd.read_csv(sys.argv[1], index_col=0)
c = c[c.sum(axis=1) > 10]
expressed = c[(c > 0).all(axis=1)]
geo = np.exp(np.log(expressed).mean(axis=1))
sf = expressed.div(geo, axis=0).median()
np.log2(c.div(sf, axis=1) + 1).to_csv(sys.argv[2])
