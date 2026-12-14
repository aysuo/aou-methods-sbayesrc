#!/usr/bin/env bash
# =============================================================================
# 02_format_sumstats.sh -- turn the published GWAS summary statistics into
# the file GCTB reads, and check them on the way.
#
# GCTB reads the "COJO .ma" format: one line per SNP, eight columns,
#     SNP  A1  A2  freq  b  se  p  N
# (rsID, effect allele, other allele, effect-allele frequency, per-allele
# effect, its standard error, p-value, per-SNP sample size). Every GWAS
# consortium publishes its own layout, so the first job with any summary
# statistics is this conversion. scripts/format_sumstats.R does it, then
# QCs the result exactly as the SBayesRC authors' own tidy() step does
# (same checks, same order, same default thresholds). Each check is
# reported with the number of SNPs it removes:
#
#   1. invalid rows: a missing number, or a p-value outside 0-1
#   2. SNPs not in the LD reference
#   3. SNPs whose two alleles differ from the LD reference's
#   4. SNPs whose allele frequency is more than 0.2 from the LD reference's
#      (usually a strand or allele-coding error, or a population mismatch)
#   5. SNPs whose sample size is outside mean +/- 3 SD. In a meta-analysis
#      some SNPs were measured in only some cohorts; SBayesRC fits all SNPs
#      jointly and is sensitive to SNPs whose N differs a lot from the rest.
#   6. "rate2pq": SNPs whose b, se, N and frequency do not fit together
#      (they imply a phenotypic variance far from everyone else's)
# Before the checks, rsIDs that appear more than once are dropped.
#
# Output: work/height.ma, and results/sumstats_qc.txt (SNP counts only;
# no participant data, so safe to download).
# =============================================================================
source "$(dirname "$0")/common.sh"
if [[ ! -s "$INPUTS/sumstats/$SUMSTATS_FILE" ]]; then
  echo 'No summary statistics found. Run: bash scripts/01_check_inputs.sh' >&2
  exit 1
fi

# Arguments: the summary statistics, the LD reference's SNP list, the .ma
# file to write, the QC report to write. The thresholds (FREQ_THRESH,
# N_SD_RANGE, RATE2PQ) come
# from scripts/analysis_settings.sh.
Rscript scripts/format_sumstats.R "$INPUTS/sumstats/$SUMSTATS_FILE" \
  "$INPUTS/ld/$LD_NAME/snp.info" work/height.ma results/sumstats_qc.txt

echo
head -n 3 work/height.ma
printf '\nNext: bash scripts/03_run_sbayesrc.sh\n'

# TRY IT (after class): how many SNPs does each check remove if you loosen it?
#     N_SD_RANGE=100 bash scripts/02_format_sumstats.sh
# Then think about what SBayesRC would do with SNPs whose N is a sixth of
# everyone else's (see the third line of the summary statistics file).
