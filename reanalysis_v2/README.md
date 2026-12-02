# Manuscript 1181: revised reanalysis (v2 pipeline, December 2026)

This folder holds the version-locked pipeline and results behind the revised manuscript
*"A Stability-Aware Bioinformatics and Machine Learning Workflow for RNA-Seq Biomarker Discovery in Colorectal Cancer"*
(Int. J. BIOautomation, manuscript 1181). It supersedes the scripts and results in `../Scripts` and `../Results`.
Those were produced by the first-submission analysis, which used sample-level CV, selection on all samples and an unpaired DESeq2 model.

| Folder | Contents |
|---|---|
| `kit/` | All scripts. `run_all.sh` is the single entry point (steps 0–9). It also holds pinned environments (`requirements.txt`, `requirements.lock.txt`, `environment_enrichment.yml`), the environment and input check (`check_env.py`), frozen reference data (`reference_data/`: GEO sample titles, GENCODE v38 gene table and KEGG snapshot, with `MD5SUMS`), the TCGA download query and file list (`tcga/`) and figure scripts. See `kit/README_RUN.md` for the full instructions. |
| `results/gse156451/` | Frozen baseline output for GSE156451: patient pairing, paired DESeq2, enrichment, nested CV (`final_strict`, `final_lenient`), supplementary tables (`supplement/`) and `manuscript_numbers.md`, which lists every number in the paper. `MANIFEST.md5` gives the checksums. The two large expression matrices (`vst_matrix.csv`, `log2norm_lenient.csv`) are not stored here; `run_all.sh` regenerates them. |
| `results/tcga_validation/` | Frozen external validation in TCGA-COAD/READ (step 9), with its own `MANIFEST.md5`. |
| `figures/` | Figures 1–10 and S1–S2 as PDF and PNG. |

## Reproduce

```bash
# inputs: ../Data/gene_counts_cleaned.csv and ../Data/metadata.csv (md5 checked by check_env.py)
bash kit/run_all.sh kit/config.sh                                               # edit paths in config.sh first
REFERENCE=<this folder>/results/gse156451 bash kit/run_all.sh kit/config.sh     # compare against the frozen baseline
(cd <output>/tcga_validation && md5sum -c <this folder>/results/tcga_validation/MANIFEST.md5)
```

Four complete reruns reproduced every CSV, PNG and supplementary table byte-for-byte; PDFs differ only in their embedded creation time.
`compare_results.py` checks the main result tables. The enrichment tables, `supplement/` and `manuscript_numbers.md` are not covered by it, so compare them with `diff -r` or `md5sum -c`.

## Data sources

- GSE156451 (GEO; Li et al., 2021, *Nat Commun* 12:6407). Gene-level counts are in `../Data/`.
- TCGA-COAD/READ open-access STAR gene counts from the NCI GDC (downloaded 26 Nov 2026; 698 files). Recreate the download with `kit/tcga/download.py` and the file list in `kit/tcga/files.json`. The TCGA count files are not redistributed here.
