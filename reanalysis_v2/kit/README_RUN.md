# Manuscript 1181 reanalysis: frozen pipeline (v2)

Every number in the revised manuscript, the response letter and the supplementary tables comes from one run of this kit. `manuscript_numbers.md` in the output folder lists them all.

## What changed from v1 (23 Nov 2026) and why

| Change | Reason |
|---|---|
| Patient pairing taken from GEO sample titles (`T<k>-RNA` / `N<k>-RNA`) instead of being inferred from expression | Expression matching was wrong for 5/72 patients, two of them marked "confident", so three real patients had their tumour and normal samples in different CV groups (patient leakage, reviewer comment 1). Inference is kept as an independent check (`pairing_check.csv`). |
| Patient-level bootstrap keeps the original patient label for duplicated draws | v1 gave each copy of a re-drawn patient its own group, letting copies fall on both sides of the inner LASSO tuning split. |
| New outputs: fold assignments, full-data selection (independent LASSO / SVM-RFE membership), single-gene out-of-fold AUCs with patient-bootstrap CIs, threshold sensitivity for both criteria, earlier protocol with sample-level and patient-grouped folds | Requested by reviewer comments 1, 2 and 4. |
| GENCODE v38 symbols and biotypes on every gene table | Reviewer comment 5. All 60,605 count-matrix gene IDs match GENCODE v38 exactly. |
| GO/KEGG enrichment on the paired DEG list, KEGG from a frozen snapshot | Fig. 4 was still from the old unpaired 8,914-gene list. |
| `check_env.py` stops the run if package versions or input checksums differ | The v1 reference was produced in an unrecorded environment and could not be reproduced. |

The v1 reference results (`reanalysis_2026-11-23`) are superseded. Note: in that bundle, `original_protocol_auc.csv` was overwritten at 13:31 on 23 Nov with values from a different run (the original values were 0.9988 / 1.000 / 1.000).

## 1. Folders (WSL home, no spaces in paths)

```bash
mkdir -p ~/crc_repro/input ~/envs
cp -r <this repository>/reanalysis_v2/kit ~/crc_repro/kit_v2
cp <repo>/Data/gene_counts_cleaned.csv <repo>/Data/metadata.csv ~/crc_repro/input/
```

Expected md5 (checked automatically by `check_env.py`):

```
adafe40f2d70b3f19d07a559464a7d83  gene_counts_cleaned.csv
b5404ae4621b6961c8c469235baeabd0  metadata.csv
```

`reference_data/` (frozen, checksums in `reference_data/MD5SUMS`):

- `geo_GSE156451_sample_titles.csv`: GSM accession and GEO title for the 144 samples (from the GEO GSE156451 brief text view).
- `gencode_v38_genes.tsv`: gene ID, symbol and biotype from `gencode.v38.annotation.gtf.gz` (md5 `16fcae8ca8e488cd8056cf317d963407`), the annotation used for counting.
- `kegg_hsa_*.tsv`: KEGG REST human gene-to-pathway links and pathway names; download date in `kegg_download_date.txt`.

## 2. Python environment (pinned)

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
source ~/.local/bin/env
uv venv --python 3.13 ~/envs/crc_repro
uv pip install --python ~/envs/crc_repro/bin/python -r ~/crc_repro/kit_v2/requirements.txt
```

`requirements.lock.txt` lists every installed package with its exact version.

## 3. R environment for enrichment (pinned)

```bash
conda env create -p ~/envs/crc_enrich -f ~/crc_repro/kit_v2/environment_enrichment.yml
```

## 4. TCGA data for external validation (optional, 2.8 GB)

Step 9 of `run_all.sh` validates the frozen GSE156451 results in TCGA-COAD/READ. It needs the open-access GDC STAR gene-count files; without them step 9 is skipped and steps 0–8 run as before.

```bash
mkdir -p ~/crc_repro/tcga/files
cp ~/crc_repro/kit_v2/tcga/files.json ~/crc_repro/tcga/
~/envs/crc_repro/bin/python ~/crc_repro/kit_v2/tcga/download.py      # resumable; ends with "md5 mismatches: 0"
```

- `tcga/q.json`: the GDC API query (TCGA-COAD + TCGA-READ, STAR - Counts, open access, primary tumour and solid-tissue normal).
- `tcga/files.json`: the frozen result of that query, 698 files with md5 checksums (md5 of this file `28e7608cf9391db94b24a4ea278a5ae9`). The downloader fetches exactly these files, so a later GDC data release does not change the input.
- `config.sh` sets `TCGA=$HOME/crc_repro/tcga`; set `TCGA=` to skip step 9.

## 5. Run

```bash
cd ~/crc_repro/kit_v2
./run_all.sh 2>&1 | tee run.log                     # Python pipeline, about 30 min (+ step 9 if TCGA is set)
~/envs/crc_enrich/bin/Rscript enrichment.R ~/crc_repro/output_v2 reference_data
```

To verify a rerun against the frozen baseline:

```bash
REFERENCE=~/crc_repro/baseline_v2 OUT=~/crc_repro/rerun ./run_all.sh
```

The last line must read `ALL IDENTICAL (within 1e-6)`. This covers steps 0–8; `baseline_v2` predates step 9.

To verify step 9, check the rerun's TCGA outputs against the TCGA reference run `rerun_v6` (1 Dec 2026); every line must end in `OK`:

```bash
cd ~/crc_repro/rerun/tcga_validation && md5sum -c ~/crc_repro/rerun_v6/tcga_validation/MANIFEST.md5
```

Step 9 is byte-reproducible only with the thread pinning set in `run_all.sh`. Running `tcga_validation.py` by hand without it changes the TCGA DESeq2 statistics slightly (padj by up to 4e-4) and gives non-identical files, although no reported number changes.

Fig. 10 and Fig. S2 (TCGA) are drawn from a finished run by:

```bash
~/envs/crc_repro/bin/python make_tcga_figures.py ~/crc_repro/rerun_v6 ~/crc_repro/rerun_v6/tcga_validation reference_data/gencode_v38_genes.tsv ~/crc_repro/figures_v2
```

## Rules for keeping results unchanged

- Do not upgrade packages in `~/envs/crc_repro` or `~/envs/crc_enrich`.
- Do not edit the scripts, seeds, configuration values or files in `reference_data/`.
- Do not change the input count matrix or metadata.
- `legacy/deseq2_paired.R` is not part of the pipeline; the manuscript reports PyDESeq2.
