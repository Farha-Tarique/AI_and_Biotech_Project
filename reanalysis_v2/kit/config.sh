# Paths for run_all.sh. Edit if your WSL user or folders differ (check with: echo $HOME).
PYTHON=$HOME/envs/crc_repro/bin/python
COUNTS=$HOME/crc_repro/input/gene_counts_cleaned.csv
METADATA=$HOME/crc_repro/input/metadata.csv
OUT=${OUT:-$HOME/crc_repro/output_v2}
# Leave REFERENCE empty for the first (baseline) run; afterwards point it at the frozen baseline.
REFERENCE=${REFERENCE:-}
# TCGA-COAD/READ download (files.json + files/) for step 9; leave empty to skip the external validation.
TCGA=${TCGA:-$HOME/crc_repro/tcga}
