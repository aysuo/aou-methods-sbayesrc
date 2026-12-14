#!/usr/bin/env bash
# =============================================================================
# 05_score_pgi.sh -- look at the SBayesRC weights, then score them on All of
# Us genotypes: one PGI per person per weight set.
#
# Session 1 scored one chromosome with published weights. Today the weights
# are our own (SBayesRC's joint effects) and cover all 22 chromosomes. The
# arithmetic is the same: for each person, the sum over SNPs of
# (copies of the effect allele, 0/1/2) x (weight).
#
# Up to three weight sets, scored in ONE pass over the genotypes:
#   sbayesrc_full    the instructor's full-length SBayesRC run
#   sbayesr_full     the same, without annotations (SBayesR)
#   sbayesrc_short   your short chain from step 03 (if it has finished)
# =============================================================================
source "$(dirname "$0")/common.sh"
if [[ ! -s "$INPUTS/genotypes/$GENO_STEM.pgen" ]]; then
  echo 'No genotypes found. Run: bash scripts/01_check_inputs.sh' >&2
  exit 1
fi

# ---- 1. Look at the weights; write one merged weight file -------------------------
Rscript scripts/prepare_weights.R

# ---- 2. Score ----------------------------------------------------------------------
# How many weight columns are there? The header names them after SNP and A1,
# so: (number of header fields) - 2. awk's NF is the field count of a line.
n_scores=$(head -n 1 work/weights_merged.tsv | awk '{ print NF - 2 }')
#   --pfile PREFIX          read PREFIX.pgen/.pvar/.psam (PLINK 2 format)
#   --score FILE 1 2        weights in FILE: SNP ID in column 1, effect
#                           allele in column 2 ...
#   header-read             ... and the first line names the columns
#   --score-col-nums 3-N    ... and the weights are in columns 3 to N:
#                           one score per column, all in one pass
#   cols=+scoresums         also report each person's SUM, not only the
#                           average per allele
#   list-variants           write the variants actually used (provenance)
p2 --pfile "$INPUTS/genotypes/$GENO_STEM" \
  --score work/weights_merged.tsv 1 2 header-read cols=+scoresums list-variants \
  --score-col-nums 3-$((n_scores + 2)) \
  --out work/aou_pgi

# ---- 3. The match count: read it every time ----------------------------------------
# SNPs in the weight file but not in our genotypes are skipped silently;
# the log is the only place that says how many.
echo
grep -E 'variants processed|skipped|--score:' work/aou_pgi.log || true
echo "Weight file rows: $(( $(wc -l < work/weights_merged.tsv) - 1 ))"
echo "Wrote work/aou_pgi.sscore (one row per person: person-level, stays in work/)."
printf 'Next: bash scripts/06_evaluate.sh\n'

# Worth knowing: PLINK fills a missing genotype with the variant's average
# allele count. Fine at the low missingness of the All of Us WGS calls;
# a published analysis states it.
