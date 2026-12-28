import sys
import numpy as np, pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference

counts_path, pairs_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
counts = pd.read_csv(counts_path, index_col=0)
pairs = pd.read_csv(pairs_path)
sheet = pd.concat([
    pd.DataFrame({"sample": pairs.tumour, "patient": pairs.patient, "tissue": "tumour"}),
    pd.DataFrame({"sample": pairs.normal, "patient": pairs.patient, "tissue": "normal"}),
]).set_index("sample").loc[counts.columns]
sheet.to_csv(f"{out}/sample_sheet.csv")

keep = (counts >= 10).sum(axis=1) >= 72
cts = counts[keep].T.round().astype(int)
print("genes after filter:", cts.shape[1])

inf = DefaultInference(n_cpus=2)
dds = DeseqDataSet(counts=cts, metadata=sheet, design="~ patient + tissue",
                   refit_cooks=True, inference=inf, quiet=True)
dds.deseq2()
dds.obs["size_factors"].rename("size_factor").to_csv(f"{out}/deseq2_size_factors.csv")
st = DeseqStats(dds, contrast=["tissue", "tumour", "normal"], alpha=0.05, inference=inf, quiet=True)
st.summary()
res = st.results_df
res.to_csv(f"{out}/deseq2_paired_all_genes.csv")
deg = res[(res.padj < 0.05) & (res.log2FoldChange.abs() >= 1)]
deg.to_csv(f"{out}/deseq2_paired_DEGs.csv")
print("DEGs:", len(deg), "up:", (deg.log2FoldChange > 0).sum(), "down:", (deg.log2FoldChange < 0).sum())

dds.vst(use_design=False)
vst = pd.DataFrame(dds.layers["vst_counts"].T, index=cts.columns, columns=cts.index)
vst.to_csv(f"{out}/vst_matrix.csv")
