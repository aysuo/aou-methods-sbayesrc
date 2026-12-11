#!/usr/bin/env bash
# =============================================================================
# prep/run_full_sbayes.sh -- INSTRUCTOR, once, before class.
#
# The two full-length runs participants score in step 05:
#   height_sbrc_full   SBayesRC, GCTB's default chain (3000 iterations,
#                      1000 burn-in), with the 96 annotations
#   height_sbr_full    SBayesR: the same model and chain WITHOUT annotations,
#                      so step 06 can show what the annotations add
# and posts every output file to $INPUTS/weights_full/.
#
# Each run takes about 50 minutes with 4 threads (the SBayesRC authors'
# figure for HapMap3); with GCTB_THREADS=8 on a 16-CPU VM, less. Set
# autostop to 3 hours (GCTB keeps the CPUs busy, but the copies do not).
#
# Run after steps 00-02 (01 with SKIP_WEIGHTS=1, since these weights do
# not exist yet):
#     bash scripts/00_setup.sh
#     SKIP_WEIGHTS=1 bash scripts/01_fetch_inputs.sh
#     bash scripts/02_format_sumstats.sh
#     GCTB_THREADS=8 bash scripts/prep/run_full_sbayes.sh
# Write down: the wall-clock time of each run, and hsq from each .parRes.
# =============================================================================
source "$(dirname "$0")/../common.sh"
: "${INPUTS:?Set WORKSHOP_BUCKET in config.sh}"
mkdir -p work/full
FULL_CHAIN="${FULL_CHAIN:-3000}"
FULL_BURN="${FULL_BURN:-1000}"

if [[ ! -s work/height.imputed.ma ]]; then
  echo "== impute  ($(date +%H:%M:%S))"
  g --ldm-eigen "lab_data/$LD_NAME" --gwas-summary work/height.ma --impute-summary --out work/height
fi

echo "== SBayesRC, $FULL_CHAIN iterations  ($(date +%H:%M:%S))"
g --ldm-eigen "lab_data/$LD_NAME" --gwas-summary work/height.imputed.ma \
  --annot lab_data/annot_hm3.txt --sbayes RC \
  --chain-length "$FULL_CHAIN" --burn-in "$FULL_BURN" --seed "$SEED" \
  --out work/full/height_sbrc_full

echo "== SBayesR (no annotations), $FULL_CHAIN iterations  ($(date +%H:%M:%S))"
g --ldm-eigen "lab_data/$LD_NAME" --gwas-summary work/height.imputed.ma \
  --sbayes R \
  --chain-length "$FULL_CHAIN" --burn-in "$FULL_BURN" --seed "$SEED" \
  --out work/full/height_sbr_full
echo "== done  ($(date +%H:%M:%S))"

ls -lh work/full/
for f in work/full/height_sbrc_full.parRes work/full/height_sbr_full.parRes; do
  echo "-- $f"; cat "$f"
done
# Summary-data outputs only (SNP effects, model parameters): no participant
# data, so they may sit in the bucket and be shown in class.
gcloud "${gflags[@]}" storage cp work/full/height_sbrc_full.* work/full/height_sbr_full.* "$INPUTS/weights_full/"
gcloud "${gflags[@]}" storage ls -l "$INPUTS/weights_full/"
