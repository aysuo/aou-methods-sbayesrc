#!/usr/bin/env bash
# =============================================================================
# 06_evaluate.sh -- how well does each PGI predict height, and does that
# depend on genetic ancestry?
#
# For every weight set from step 05, and every genetic-ancestry group in
# All of Us (plus everyone together), the incremental R-squared of the PGI
# beyond age, sex, and 10 genetic PCs, with a 95% bootstrap interval.
# Closely related people are dropped first. The model, and why each piece
# is there, are in scripts/evaluate_pgi.py; this wrapper checks the inputs.
#
# Three comparisons to read off the table:
#   SBayesRC vs SBayesR        what the functional annotations add
#   full vs short chain        what a too-short MCMC chain costs
#   eur vs the other groups    portability of a European-ancestry PGI
# =============================================================================
source "$(dirname "$0")/common.sh"
for f in work/aou_pgi.sscore work/aou_pheno.tsv lab_data/ancestry_preds.tsv lab_data/relatedness_flagged_samples.tsv; do
  if [[ ! -s "$f" ]]; then
    echo "Missing $f. Run the earlier steps first (01, 04, 05)." >&2
    exit 1
  fi
done
python3 scripts/evaluate_pgi.py

# TRY IT (after class):
#   * N_PCS=0 bash scripts/06_evaluate.sh     no PCs at all: watch "all" change most
#   * BOOT_REPS=500 bash scripts/06_evaluate.sh   steadier intervals (slower)
#   * Let your short chain run longer (CHAIN_LENGTH=1000 in step 03), re-run
#     steps 05 and 06, and see how close it gets to the full chain.
