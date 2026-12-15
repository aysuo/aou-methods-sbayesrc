#!/usr/bin/env bash
# =============================================================================
# 01_check_inputs.sh -- check that every input is there, and look at each one.
#
# SBayesRC needs no individual-level data at all: it works from GWAS
# SUMMARY STATISTICS plus an LD REFERENCE plus functional ANNOTATIONS, all
# public. The All of Us data come in only when we score the PGI and test it.
#
# Nothing is copied. The Workbench shows the workspace's buckets as folders
# under ~/workspace/ ("mounted"), and the steps read the files there. (Only
# step 05 copies one input, the genotypes; it says why.)
#
# In the workshop bucket ($INPUTS; the instructor staged these, and
# INSTRUCTOR.md says how each was made):
#   sumstats/GIANT_HEIGHT_..._EUR.gz   height GWAS summary statistics (public)
#   ld/ukbEUR_HM3/                     the LD reference: for each of ~600
#                                      blocks of the genome, the eigen-
#                                      decomposition of the SNP correlation
#                                      matrix (public; ~1M SNPs)
#   annot/annot_hm3.txt                96 functional annotations for each of
#                                      those SNPs (public; BaselineLD v2.2)
#   genotypes/hm3_autosomes.pgen/.pvar/.psam
#                                      All of Us genotypes: HapMap3 SNPs on
#                                      chromosomes 1-22, named by rsID; up
#                                      to 3,000 unrelated people per
#                                      ancestry group
#   weights_full/                      the instructor's full-length runs
#                                      (3000 iterations): SBayesRC, and SBayesR
#                                      (the same model without annotations)
#
# In the All of Us data ($AOU_V9):
#   ancestry_preds.tsv                 genetic-ancestry group and 16 PCs per person
#   relatedness_flagged_samples.tsv    people to drop so that no two remaining
#                                      people are closely related
# =============================================================================
source "$(dirname "$0")/common.sh"

# ---- 1. Is every input there? --------------------------------------------------
# -e: the file or folder exists. Every missing one is listed before stopping.
missing=0
for f in "$INPUTS/sumstats/$SUMSTATS_FILE" "$INPUTS/ld/$LD_NAME/snp.info" \
         "$INPUTS/annot/annot_hm3.txt" \
         "$INPUTS/genotypes/$GENO_STEM.pgen" "$INPUTS/genotypes/$GENO_STEM.pvar" \
         "$INPUTS/genotypes/$GENO_STEM.psam" \
         "$INPUTS/weights_full/height_sbrc_full.snpRes" "$INPUTS/weights_full/height_sbr_full.snpRes" \
         "$ANC_FILE" "$REL_FILE"; do
  if [[ -e "$f" ]]; then
    echo "  ok       $f"
  else
    echo "  MISSING  $f" >&2
    missing=1
  fi
done
if (( missing )); then
  echo 'Missing inputs: run bash scripts/00_setup.sh (it checks the mounted folder), or ask the instructor.' >&2
  exit 1
fi

# ---- 2. What do they look like? ---------------------------------------------------
# du -sh: the size of each file or folder (s = one total each, h = human units)
echo
du -sh "$INPUTS/sumstats" "$INPUTS/ld/$LD_NAME" "$INPUTS/annot" "$INPUTS/genotypes" | sed 's/^/  /'
echo "LD reference blocks: $(ls "$INPUTS/ld/$LD_NAME" | grep -c 'eigen.bin') files"
echo "Genotype variants:   $(grep -vc '^#' "$INPUTS/genotypes/$GENO_STEM.pvar")"
# Look at the first lines of each text file before using it. (Only column
# names and SNP rows here; no person-level rows on the shared screen.)
echo; echo 'Summary statistics, first 3 lines:'
# (|| true: head stops reading after 3 lines, zcat is told to stop
# early, and pipefail would count that as a failure. Session 1 met the
# same thing with grep | head.)
zcat "$INPUTS/sumstats/$SUMSTATS_FILE" | head -n 3 || true
echo; echo 'LD reference SNP list (snp.info), first 3 lines:'
head -n 3 "$INPUTS/ld/$LD_NAME/snp.info"
echo; echo 'Annotations: number of columns, and the first 6 column names:'
head -n 1 "$INPUTS/annot/annot_hm3.txt" | awk '{ print NF; for (i = 1; i <= 6; i++) printf "  %s", $i; print "" }'
printf '\nAll inputs in place. Next: bash scripts/02_format_sumstats.sh\n'
