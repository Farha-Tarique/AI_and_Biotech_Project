# Stability-aware RNA-seq biomarker discovery in colorectal cancer (GSE156451)

![status](https://img.shields.io/badge/status-manuscript%20under%20revision-orange)
![pipeline](https://img.shields.io/badge/reanalysis-v2%20(frozen)-blue)
![R](https://img.shields.io/badge/R-4.4-276DC3?logo=r)
![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![Galaxy](https://img.shields.io/badge/Galaxy-usegalaxy.eu-2C3143)
![data](https://img.shields.io/badge/GEO-GSE156451-lightgrey)

This repository holds the analysis behind a manuscript on RNA-seq biomarkers that separate colorectal tumour from matched adjacent normal tissue (GSE156451: 72 patients, 144 samples). Reads were processed in Galaxy (fastp → HISAT2 → featureCounts). Downstream analysis is a paired differential-expression model, GO/KEGG enrichment and patient-grouped nested cross-validation with LASSO and SVM-RFE feature selection and a selection-stability score. The selected genes were also checked in an external cohort (TCGA-COAD/READ). The revised, version-locked pipeline (`reanalysis_v2/`) supersedes the first-submission scripts in `Scripts/` and `Results/`.

> `[TODO: reanalysis_v2/ is on branch reanalysis-v2 (PR #1, open). Merge it before linking this README from a CV or manuscript, or point readers to the branch.]`

---

## 1. Two analysis versions

| | First submission (`Scripts/`, `Results/`) | Revised reanalysis v2 (`reanalysis_v2/`) |
|---|---|---|
| DE model | DESeq2, `~ condition` (unpaired) | PyDESeq2, `~ patient + tissue` (paired; pairing from GEO sample titles) |
| Gene filter | row sum > 10 | ≥ 10 counts in ≥ 72 of 144 samples (15,791 genes tested) |
| Feature selection | LASSO, SVM-RFE, ROC on **all samples** | inside each training fold only |
| Cross-validation | sample-level | 5-fold `StratifiedGroupKFold` by patient × 10 repeats, inner patient-grouped CV for LASSO tuning |
| Uncertainty | – | patient-level bootstrap 95 % CIs; stability score over CV and 200 bootstrap resamples |
| External validation | – | TCGA-COAD/READ (frozen GDC file list) |
| Reproducibility | scripts with absolute local paths | `run_all.sh`, pinned envs, md5-checked inputs, frozen KEGG/GENCODE snapshots, `MANIFEST.md5` |
| Status | **superseded** (kept as the record of the first submission) | **current** |

Why v2: the first-submission protocol selected features on all samples and split tumour/normal samples of the same patient across folds, so its cross-validated AUCs were optimistic (patient leakage). v2 was written in response to reviewer comments 1, 2, 4 and 5 (see `reanalysis_v2/kit/README_RUN.md`).

---

## 2. Workflow

```
SRA (144 runs, PE, NovaSeq 6000)
  → Galaxy (usegalaxy.eu): fasterq-dump 3.1.1 → fastp 1.0.1 → MultiQC 1.27 → HISAT2 2.2.1 (GRCh38/hg38)
     → samtools flagstat 2.0.7 → featureCounts 2.1.1 (GENCODE v38 GTF)          [Results/QC/*.ga]
  → gene_counts_cleaned.csv (60,605 genes × 144 samples) + metadata.csv
  → reanalysis_v2/kit/run_all.sh
       0  check_env.py: package versions + input md5
       1  patient pairing from GEO titles (expression-based matching kept as a check)
       2  paired DESeq2 (PyDESeq2) → 4,270 DEGs (padj < 0.05, |log2FC| ≥ 1)
       3  earlier (non-nested) protocol re-run, for comparison
       4–7 nested patient-grouped CV: LASSO + SVM-RFE (+ consensus), two input branches
           (final_strict: VST of DESeq2-filtered genes; final_lenient: log2 median-of-ratios, minimal filter)
       8  figures, supplementary tables, manuscript_numbers.md, MANIFEST.md5
       9  TCGA-COAD/READ external validation (optional)
  → enrichment.R (clusterProfiler 4.14, frozen KEGG snapshot) → GO / KEGG on up, down and all DEGs
```

---

## 3. Key methodological features (v2)

- **Paired design** with patient pairing taken from GEO sample titles. A sex-gene check (XIST vs RPS4Y1) agrees for 72/72 pairs.
- **Leakage-free evaluation:** all filtering, scaling, variance selection and feature selection happen inside each outer training fold, and both samples of a patient always fall in the same fold.
- **Two independent selectors** (L1 logistic regression, linear SVM-RFE) and their consensus. A gene's stability is S = 0.5·f_CV + 0.5·f_boot. Genes are prioritised by stability and single-gene out-of-fold AUC, and a threshold sensitivity table is reported.
- **Two preprocessing branches** (strict vs lenient filtering), to show how much the selected panel depends on the input filter.
- **Byte-level reproducibility:** four complete reruns reproduced every CSV, PNG and supplementary table (PDFs differ only in embedded timestamps). Step 9 is reproducible with the thread pinning in `run_all.sh`.
- **Every number in the manuscript** is listed with its source file in `results/gse156451/manuscript_numbers.md`.

---

## 4. Repository structure

```
AI_and_Biotech_Project/
├── Data/                        gene_counts_cleaned.csv, metadata.csv (SRA run table), all_enrichment_results.rds, Readme
├── References/Tool References   tool citations (Galaxy steps)
├── Scripts/                     FIRST SUBMISSION (superseded)
│   ├── DESeq2_Normalization_and_Plots.R
│   ├── GO and KEGG.R
│   ├── biomarker_figures_script.Rmd
│   ├── to_merge_featurecounts.py
│   └── ML_script.ipynb          (empty file: 2 bytes)
├── Results/                     FIRST SUBMISSION outputs: QC/ (MultiQC, flagstat, Galaxy .ga workflow),
│                                DEG/, Enrichment analysis/, ML/
├── crc_reanalysis_v2_2026-11-25.rar   packed v2 figures, results and supplementary tables
└── reanalysis_v2/               REVISED ANALYSIS (branch reanalysis-v2)
    ├── README.md
    ├── kit/                     run_all.sh, scripts, check_env.py, compare_results.py, requirements(.lock).txt,
    │                            environment_enrichment.yml, reference_data/ (+ MD5SUMS), tcga/
    ├── results/gse156451/       frozen baseline + supplement/ + manuscript_numbers.md + MANIFEST.md5
    ├── results/tcga_validation/ frozen external validation + MANIFEST.md5
    └── figures/                 Fig 1–10, S1–S2 (PDF + PNG)
```

---

## 5. Requirements and installation

**Python pipeline** (pinned in `kit/requirements.txt`: numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, scikit-learn 1.9.1, pydeseq2 0.6.0, …; full lock in `requirements.lock.txt`):
```bash
curl -LsSf https://astral.sh/uv/install.sh | sh && source ~/.local/bin/env
uv venv --python 3.13 ~/envs/crc_repro
uv pip install --python ~/envs/crc_repro/bin/python -r reanalysis_v2/kit/requirements.txt
```
**R enrichment** (R 4.4.3, clusterProfiler 4.14.0):
```bash
conda env create -p ~/envs/crc_enrich -f reanalysis_v2/kit/environment_enrichment.yml
```
**Inputs:** `Data/gene_counts_cleaned.csv` (md5 `adafe40f2d70b3f19d07a559464a7d83`) and `Data/metadata.csv` (md5 `b5404ae4621b6961c8c469235baeabd0`). `check_env.py` stops the run if either differs.
**Optional TCGA data** (2.8 GB, 698 open-access GDC STAR count files): `kit/tcga/download.py`, using the frozen list in `kit/tcga/files.json`.
**Resources:** a laptop is enough. Steps 0–8 take about 30 min. Use a WSL/Linux path without spaces. No HPC scheduler is needed.

---

## 6. Quick start

```bash
mkdir -p ~/crc_repro/input
cp -r reanalysis_v2/kit ~/crc_repro/kit_v2
cp Data/gene_counts_cleaned.csv Data/metadata.csv ~/crc_repro/input/
cd ~/crc_repro/kit_v2                               # edit paths in config.sh first
./run_all.sh 2>&1 | tee run.log                     # steps 0–8 (+ 9 if TCGA is set in config.sh)
~/envs/crc_enrich/bin/Rscript enrichment.R ~/crc_repro/output_v2 reference_data

# verify against the frozen baseline (last line must read: ALL IDENTICAL (within 1e-6))
REFERENCE=<repo>/reanalysis_v2/results/gse156451 OUT=~/crc_repro/rerun ./run_all.sh
(cd ~/crc_repro/rerun/tcga_validation && md5sum -c <repo>/reanalysis_v2/results/tcga_validation/MANIFEST.md5)
```

| Input | Format |
|---|---|
| `gene_counts_cleaned.csv` | CSV, Ensembl gene IDs (GENCODE v38) × 144 SRR runs, raw integer counts |
| `metadata.csv` | SRA run table (`Run`, `tissue` = `Tumor` / `Native tissue`, …) |

---

## 7. Outputs and validation summary

All numbers below come from `reanalysis_v2/results/` (frozen v2 run).

| Result | Value |
|---|---|
| Paired DEGs (padj < 0.05, \|log2FC\| ≥ 1) | 4,270 (1,814 up, 2,456 down in tumour) of 15,791 tested |
| Nested CV, `final_strict`: pooled out-of-fold AUC (95 % CI) | LASSO 0.974 (0.937–1.000); SVM-RFE 0.983 (0.955–1.000); consensus 0.976 (0.941–1.000) |
| Nested CV, `final_lenient` | LASSO 0.982; SVM-RFE 0.986; consensus 0.991 (0.976–1.000) |
| Full-data consensus panel (strict) | 17 genes; prioritised by stability and AUC: **SPP1**, **INHBA** |
| TCGA: replication of GSE DEGs | 3,859 of 4,182 tested DEGs in the same direction with padj < 0.05; Spearman ρ of log2FC = 0.78 |
| TCGA: frozen 17-gene panel, 50 paired patients | AUC 0.996 (0.986–1.000); random 17-DEG panels median AUC 0.984, so the panel sits at the 78th percentile |
| TCGA: independent re-selection | consensus CA7, CDH3; **0 overlap** with the GSE panel |

**How to read this.** Tumour and normal colon tissue are very easy to separate: almost any set of DEGs gives AUC > 0.95. The tissue-level classification therefore replicates in TCGA, but the *specific* panel does not beat random DEG panels clearly, and independent selection in TCGA picks different genes. The panel should be read as one of many near-equivalent classifiers, not as a unique biomarker set. Nothing here has been tested on blood, stool or any other non-invasive sample, or for early detection.

**First-submission outputs** (`Results/`): unpaired DESeq2 found 8,914 DEGs (`DEG_significant_log2FC1.csv`), and LASSO/SVM-RFE/ROC outputs and biomarker plots are in `Results/ML/`. They are kept for the record but are superseded. Their AUCs were computed after selection on all samples.

---

## 8. Known limitations and issues

- **Gene label error in first-submission figures:** `ENSG00000172023` is labelled `ENSG72023` in `biomarker_figures_script.Rmd` and `Results/ML/ENSG72023_*.png`. In GENCODE v38 this ID is **REG1B**.
- AFAP1-AS1, H19 and REG1B (the genes prioritised in the first submission) do not pass the v2 expression filter in the strict branch.
- `Scripts/ML_script.ipynb` is empty (2 bytes). The ML code for the first submission is not in the repository. `[TODO: add it or say it is lost]`
- First-submission scripts use absolute Windows paths (`C:/Users/Dell/Downloads/...`).
- One cohort for discovery (single centre, `[Verify]`). TCGA normals are fewer (51) than tumours (624), so most TCGA results use the 50 paired patients.
- `legacy/deseq2_paired.R` is not part of the pipeline; the manuscript reports PyDESeq2.
- Galaxy preprocessing can't be rerun from this repository. Only the workflow export (`Results/QC/*.ga`) and MultiQC reports are provided. `[TODO: Galaxy history link]`

---

## 9. Citation, acknowledgments and license

**Team:** Yusuf Munir Aliyu, Saniya Khurshid, Fahad Sajjad, Farha Tarique.
**Manuscript:** *A Stability-Aware Bioinformatics and Machine Learning Workflow for RNA-Seq Biomarker Discovery in Colorectal Cancer.* Int. J. BIOautomation, manuscript 1181, under revision. `[TODO: update with DOI on acceptance]`
**Cite this repository:** `[TODO: Zenodo DOI for the reanalysis-v2 release]`
**Data:** GSE156451 (Li et al. 2021, *Nat Commun* 12:6407 `[Verify DOI]`); TCGA-COAD/READ via the NCI GDC (downloaded 26 Nov 2026).
**Contact:** tariquefarha@gmail.com
**License:** MIT (stated in the previous README). `[TODO: add a LICENSE file; none is in the repository]`

### [Verify] tool references
fasterq-dump / SRA Toolkit (NCBI); fastp (Chen et al. 2018, Bioinformatics, doi:10.1093/bioinformatics/bty560; the current `References/Tool References` cites the bioRxiv version); MultiQC (doi:10.1093/bioinformatics/btw354); HISAT2 (Kim et al. 2019, Nat Biotechnol, doi:10.1038/s41587-019-0201-4; the current list cites HISAT 2015); samtools (doi:10.1093/gigascience/giab008); featureCounts (doi:10.1093/bioinformatics/btt656); DESeq2 (Love et al. 2014, doi:10.1186/s13059-014-0550-8); PyDESeq2 (Muzellec et al. 2023, Bioinformatics) [Verify DOI]; scikit-learn (Pedregosa et al. 2011, JMLR); clusterProfiler 4.0 (Wu et al. 2021) [Verify DOI]; GENCODE v38; KEGG (snapshot date in `kit/reference_data/kegg_download_date.txt`); Galaxy (The Galaxy Community 2024, NAR) [Verify DOI].

---

*The previous version of this README is preserved verbatim in [`docs/README_previous.md`](docs/README_previous.md).*
