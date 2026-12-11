#!/usr/bin/env bash
# =============================================================================
# 01_fetch_inputs.sh -- put everything today's steps read onto this VM's disk.
#
# SBayesRC needs no individual-level data at all: it works from GWAS
# SUMMARY STATISTICS plus an LD REFERENCE plus functional ANNOTATIONS, all
# public. The All of Us data come in only when we score the PGI and test it.
#
# What ends up in lab_data/ (git ignores this folder):
#
#   From the workshop bucket (the instructor staged these; INSTRUCTOR.md
#   says how each was made):
#     GIANT_HEIGHT_..._EUR.gz   height GWAS summary statistics (public)
#     ukbEUR_HM3/               the LD reference: for each of ~600 blocks of
#                               the genome, the eigen-decomposition of the
#                               SNP correlation matrix (public; ~1M SNPs)
#     annot_hm3.txt             96 functional annotations for each of those
#                               SNPs (public; BaselineLD v2.2)
#     hm3_autosomes.pgen/.pvar/.psam
#                               All of Us genotypes: HapMap3 SNPs on
#                               chromosomes 1-22, named by rsID, 1 person in 10
#     weights_full/             the instructor's full-length runs (3000
#                               iterations): SBayesRC, and SBayesR (the same
#                               model without annotations), for comparison
#
#   From the All of Us controlled bucket (requester pays):
#     ancestry_preds.tsv        genetic-ancestry group and 16 PCs per person
#     relatedness_flagged_samples.tsv
#                               people to drop so that no two remaining
#                               people are closely related
# =============================================================================
source "$(dirname "$0")/common.sh"
: "${INPUTS:?Set WORKSHOP_BUCKET in config.sh}"

# A small function for "copy, or stop with a clear message". -r copies a
# whole folder. The billing flag goes BEFORE "storage" (it is a setting for
# gcloud as a whole).
fetch() {
  local src="$1" dest="$2"
  if ! gcloud "${gflags[@]}" storage cp -r "$src" "$dest"; then
    echo "Copy failed: $src" >&2
    echo 'Check WORKSHOP_BUCKET and BILLING_PROJECT in config.sh, or ask the instructor.' >&2
    exit 1
  fi
}

echo "Copying from $INPUTS ..."
echo "  (the LD reference is the big one: several GB; a minute or two inside Google Cloud)"
echo "Started $(date +%H:%M:%S)"
fetch "$INPUTS/sumstats/$SUMSTATS_FILE" lab_data/
fetch "$INPUTS/ld/$LD_NAME" lab_data/
fetch "$INPUTS/annot/annot_hm3.txt" lab_data/
# (SKIP_GENO=1 and SKIP_WEIGHTS=1 are for the instructor's prep, which
# runs this step before the genotypes and full-length weights exist.)
if [[ "${SKIP_GENO:-}" != 1 ]]; then
  for ext in pgen pvar psam; do
    fetch "$INPUTS/genotypes/$GENO_STEM.$ext" lab_data/
  done
fi
if [[ "${SKIP_WEIGHTS:-}" != 1 ]]; then
  fetch "$INPUTS/weights_full" lab_data/
fi
echo "Finished $(date +%H:%M:%S)"

echo "Copying ancestry predictions and the relatedness list from All of Us ..."
fetch "$ANC_SRC" lab_data/ancestry_preds.tsv
if ! gcloud "${gflags[@]}" storage cp "$REL_SRC" lab_data/relatedness_flagged_samples.tsv; then
  # File names in the auxiliary folder have changed between releases. If
  # the copy failed, show what IS there, so the right name can go in
  # config.sh (REL_SRC).
  echo "Could not copy $REL_SRC. The folder holds:" >&2
  gcloud "${gflags[@]}" storage ls "$(dirname "$REL_SRC")/" >&2 || true
  exit 1
fi

# ---- Check what arrived --------------------------------------------------------
# du -sh: the size of each file or folder (s = one total each, h = human units)
du -sh lab_data/* | sed 's/^/  /'
echo "LD reference blocks: $(ls lab_data/$LD_NAME | grep -c 'eigen.bin') files"
if [[ -s "lab_data/$GENO_STEM.pvar" ]]; then echo "Genotype variants:   $(grep -vc '^#' "lab_data/$GENO_STEM.pvar")"; fi
# Look at the first lines of each text file before using it. (Only column
# names and SNP rows here; no person-level rows on the shared screen.)
echo; echo 'Summary statistics, first 3 lines:'
# (|| true: head stops reading after 3 lines, zcat is told to stop
# early, and pipefail would count that as a failure. Session 1 met the
# same thing with grep | head.)
zcat "lab_data/$SUMSTATS_FILE" | head -n 3 || true
echo; echo 'LD reference SNP list (snp.info), first 3 lines:'
head -n 3 "lab_data/$LD_NAME/snp.info"
echo; echo 'Annotations: number of columns, and the first 6 column names:'
head -n 1 lab_data/annot_hm3.txt | awk '{ print NF; for (i = 1; i <= 6; i++) printf "  %s", $i; print "" }'
printf '\nStaged. Next: bash scripts/02_format_sumstats.sh\n'
