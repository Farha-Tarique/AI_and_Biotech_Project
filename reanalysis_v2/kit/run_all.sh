#!/usr/bin/env bash
# Full reanalysis for Manuscript 1181. Usage: ./run_all.sh [config.sh]
set -euo pipefail
KIT="$(cd "$(dirname "$0")" && pwd)"
source "${1:-$KIT/config.sh}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
PY="$PYTHON -W ignore"
REF="$KIT/reference_data"
EARLIER_GENES="ENSG00000272620 ENSG00000130600 ENSG00000172023"   # AFAP1-AS1, H19, REG1B

echo "[0/9] check environment and inputs"; $PY "$KIT/check_env.py" "$KIT" "$COUNTS" "$METADATA"
mkdir -p "$OUT"
echo "[1/9] patient pairing (GEO titles)";  $PY "$KIT/patient_pairs.py" "$METADATA" "$REF/geo_GSE156451_sample_titles.csv" "$OUT/patient_pairs.csv"
echo "[2/9] pairing checks";                $PY "$KIT/infer_patient_pairs.py" "$COUNTS" "$METADATA" "$OUT/inferred_patient_pairs.csv"
                                            $PY "$KIT/pairing_check.py" "$COUNTS" "$OUT/patient_pairs.csv" "$OUT/inferred_patient_pairs.csv" "$OUT/pairing_check.csv"
echo "[3/9] CV sample sheet";               $PY "$KIT/make_cv_sheet.py" "$OUT/patient_pairs.csv" "$OUT/sample_sheet_cv.csv"
echo "[4/9] paired DESeq2 + VST";           $PY "$KIT/paired_deseq2.py" "$COUNTS" "$OUT/patient_pairs.csv" "$OUT"
echo "[5/9] lenient matrix";                $PY "$KIT/make_lenient_matrix.py" "$COUNTS" "$OUT/log2norm_lenient.csv"
echo "[6/9] earlier protocol";              $PY "$KIT/original_protocol.py" "$OUT/vst_matrix.csv" "$OUT/deseq2_paired_DEGs.csv" "$OUT/sample_sheet_cv.csv" "$OUT/original_protocol_auc.csv"
echo "[7/9] grouped nested CV";             $PY "$KIT/reanalysis_grouped_cv.py" --expr "$OUT/vst_matrix.csv" --samples "$OUT/sample_sheet_cv.csv" --out "$OUT/final_strict" --report-genes $EARLIER_GENES
                                            $PY "$KIT/reanalysis_grouped_cv.py" --expr "$OUT/log2norm_lenient.csv" --samples "$OUT/sample_sheet_cv.csv" --out "$OUT/final_lenient" --report-genes $EARLIER_GENES
echo "[8/9] supplementary tables";          $PY "$KIT/make_supplement.py" "$OUT" "$REF/gencode_v38_genes.tsv" "$METADATA" "$COUNTS"
(cd "$OUT" && find . -name "*.csv" ! -name "vst_matrix.csv" ! -name "log2norm_lenient.csv" | sort | xargs md5sum > MANIFEST.md5)

# Step 9 runs after MANIFEST.md5 so the GSE manifest and the baseline comparison are unchanged.
if [[ -n "${TCGA:-}" && -f "$TCGA/files.json" && -d "$TCGA/files" ]]; then
  echo "[9/9] TCGA external validation (frozen)"
  $PY "$KIT/tcga_validation.py" "$OUT" "$COUNTS" "$REF/gencode_v38_genes.tsv" "$TCGA/files.json" "$TCGA/files" "$OUT/tcga_validation"
  (cd "$OUT/tcga_validation" && find . -name "*.csv" | sort | xargs md5sum > MANIFEST.md5)
else
  echo "[9/9] TCGA external validation skipped: set TCGA in config.sh to a folder with files.json and files/"
fi

if [[ -n "${REFERENCE:-}" && -d "$REFERENCE" ]]; then
  echo "[check] compare with reference $REFERENCE"
  $PY "$KIT/compare_results.py" "$REFERENCE" "$OUT"
else
  echo "[check] no REFERENCE set: this run is not compared with anything"
fi
