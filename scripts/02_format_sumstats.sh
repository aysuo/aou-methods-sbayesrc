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
# statistics is this conversion. scripts/format_sumstats.py does it, with
# five checks, each reported with a count of SNPs it removes:
#
#   1. unreadable rows (missing or non-numeric values)
#   2. alleles that are not single A/C/G/T letters (indels, odd codes)
#   3. rare SNPs: minor allele frequency below MIN_MAF (config.sh)
#   4. SNPs with a small sample size: N below MIN_N_FRACTION x the median N.
#      In a meta-analysis some SNPs were measured in only some cohorts.
#      SBayesRC models all SNPs jointly and is sensitive to SNPs whose N
#      differs a lot from the rest (Zheng et al. 2024, Supplementary Note).
#   5. agreement with the LD reference: the SNP must be in it, with the
#      same two alleles, and an allele frequency within 0.2 of the
#      reference's (a large gap usually means a strand or allele-coding
#      error, or a population mismatch).
#
# Output: work/height.ma, and results/sumstats_qc.txt (SNP counts only;
# no participant data, so safe to download).
# =============================================================================
source "$(dirname "$0")/common.sh"
if [[ ! -s "lab_data/$SUMSTATS_FILE" ]]; then
  echo 'No summary statistics yet. Run: bash scripts/01_fetch_inputs.sh' >&2
  exit 1
fi

python3 scripts/format_sumstats.py \
  --sumstats "lab_data/$SUMSTATS_FILE" \
  --ld-snps "lab_data/$LD_NAME/snp.info" \
  --min-maf "$MIN_MAF" --min-n-fraction "$MIN_N_FRACTION" \
  --out work/height.ma --report results/sumstats_qc.txt

echo
head -n 3 work/height.ma
printf '\nNext: bash scripts/03_run_sbayesrc.sh\n'

# TRY IT (after class): how many SNPs does each check remove if you loosen it?
#     MIN_N_FRACTION=0 bash scripts/02_format_sumstats.sh
# Then think about what SBayesRC would do with SNPs whose N is a sixth of
# everyone else's (see the third line of the summary statistics file).
