#!/usr/bin/env bash
# =============================================================================
# prep/stage_resources.sh -- INSTRUCTOR, once, before class.
#
# Downloads the public inputs, checks them, and puts them in the workshop
# bucket under $INPUTS (config.sh), where step 01 copies them from:
#
#   $INPUTS/tools/gctb                 GCTB 2.5.5, Linux build
#   $INPUTS/tools/plink2               PLINK 2 (only used if a VM lacks one)
#   $INPUTS/ld/ukbEUR_HM3/             SBayesRC LD reference (eigen-decomposed)
#   $INPUTS/annot/annot_hm3.txt        BaselineLD v2.2 annotations, cut down
#                                      to the LD reference's SNPs
#   $INPUTS/sumstats/GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR.gz
#
# Sources (cite them on the slides and in the README):
#   GCTB / SBayesRC: Zheng et al. (2024) Nat Genet 56:767-777,
#     doi:10.1038/s41588-024-01704-y; https://gctbhub.cloud.edu.au/software/gctb/
#   Height GWAS: Yengo et al. (2022) Nature 610:704-712,
#     doi:10.1038/s41586-022-05275-y; GIANT consortium data files page.
#
# Run on a Workbench VM (JupyterLab terminal), from the repo root, after
# filling in config.sh:
#     bash scripts/prep/stage_resources.sh
# Needs ~40 GB free disk while it runs (the full annotation file is large
# before it is cut down). Each piece is skipped if it is already in the
# bucket, so the script can be re-run after an interruption.
#
# IF THE VM CANNOT REACH THESE SITES (curl fails with a network error):
# download the same files on your own computer and upload them to the
# workspace bucket with the Workbench's upload button, into
# $INPUTS/download/, then run this script with FROM_BUCKET=1.
# =============================================================================
source "$(dirname "$0")/../common.sh"
: "${INPUTS:?Set WORKSHOP_BUCKET in config.sh}"

GCTB_URL=https://gctbhub.cloud.edu.au/software/gctb/download/gctb_2.5.5_Linux.zip
PLINK2_URL=https://s3.amazonaws.com/plink2-assets/alpha6/plink2_linux_x86_64_20260918.zip
SBRC=https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0
LD_URL=$SBRC/LD/HapMap3/$LD_NAME.zip
ANNOT_URL=$SBRC/Annotation/annot_baseline2.2.zip
SUMSTATS_URL=https://giant-consortium.web.broadinstitute.org/images/f/f7/GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR.gz

dl=lab_data/prep_download
mkdir -p "$dl"

# in_bucket PATH: true if PATH exists in the bucket (ls succeeds quietly).
in_bucket() { gcloud "${gflags[@]}" storage ls "$1" >/dev/null 2>&1; }

# get URL: download URL into $dl/ (or copy it from $INPUTS/download/ with
# FROM_BUCKET=1), unless it is already there.
get() {
  local url="$1" name
  name=$(basename "$url")
  if [[ -s "$dl/$name" ]]; then return 0; fi
  echo "Downloading $name ..."
  if [[ "${FROM_BUCKET:-}" == 1 ]]; then
    gcloud "${gflags[@]}" storage cp "$INPUTS/download/$name" "$dl/$name"
  else
    curl --fail --location --retry 2 -o "$dl/$name" "$url"
  fi
  ls -lh "$dl/$name"
}

# ---- Programs -----------------------------------------------------------------------
if ! in_bucket "$INPUTS/tools/gctb"; then
  get "$GCTB_URL"
  unzip -o -q "$dl/$(basename "$GCTB_URL")" -d "$dl/gctb"
  gctb_bin=$(find "$dl/gctb" -type f -name gctb | head -n 1)
  chmod +x "$gctb_bin"
  "$gctb_bin" 2>&1 | head -n 5 || true      # its banner names the version
  gcloud "${gflags[@]}" storage cp "$gctb_bin" "$INPUTS/tools/gctb"
fi
if ! in_bucket "$INPUTS/tools/plink2"; then
  get "$PLINK2_URL"
  unzip -o -q "$dl/$(basename "$PLINK2_URL")" -d "$dl/plink2"
  gcloud "${gflags[@]}" storage cp "$dl/plink2/plink2" "$INPUTS/tools/plink2"
fi

# ---- LD reference ------------------------------------------------------------------
if ! in_bucket "$INPUTS/ld/$LD_NAME/snp.info"; then
  get "$LD_URL"
  unzip -o -q "$dl/$LD_NAME.zip" -d "$dl"
  # The zip holds one folder: ldm.info, snp.info, and one .eigen.bin file per block.
  ls "$dl/$LD_NAME" | head -n 5
  echo "SNPs: $(( $(wc -l < "$dl/$LD_NAME/snp.info") - 1 ))   blocks: $(ls "$dl/$LD_NAME" | grep -c eigen.bin)"
  gcloud "${gflags[@]}" storage cp -r "$dl/$LD_NAME" "$INPUTS/ld/"
else
  # The annotation step below needs snp.info locally.
  mkdir -p "$dl/$LD_NAME"
  gcloud "${gflags[@]}" storage cp "$INPUTS/ld/$LD_NAME/snp.info" "$dl/$LD_NAME/snp.info"
fi

# ---- Annotations, cut down to the LD reference's SNPs -------------------------------
# The published file covers ~7 million SNPs. GCTB needs every LD-reference
# SNP to be in it (extra SNPs are allowed), so we keep exactly those rows:
# a much smaller file for everyone to copy.
if ! in_bucket "$INPUTS/annot/annot_hm3.txt"; then
  get "$ANNOT_URL"
  unzip -o -q "$dl/annot_baseline2.2.zip" -d "$dl/annot"
  annot_txt=$(find "$dl/annot" -type f -name '*.txt' | head -n 1)
  # awk reads two files in turn. While reading the FIRST (snp.info),
  # NR == FNR (the overall line number equals the line number within the
  # file): find the SNP-ID column in its header, then remember every ID in
  # the array "want". In the SECOND file (the annotations), print the
  # header line, then every row whose first field is a wanted SNP, once.
  awk 'NR == FNR && FNR == 1 { for (i = 1; i <= NF; i++) if ($i == "ID" || $i == "SNP") c = i; next }
       NR == FNR { want[$c] = 1; next }
       FNR == 1 { print; next }
       ($1 in want) && !($1 in seen) { seen[$1] = 1; print }' \
    "$dl/$LD_NAME/snp.info" "$annot_txt" > "$dl/annot_hm3.txt"
  # GCTB needs an annotation row for EVERY LD-reference SNP: check.
  n_ref=$(( $(wc -l < "$dl/$LD_NAME/snp.info") - 1 ))
  n_annot=$(( $(wc -l < "$dl/annot_hm3.txt") - 1 ))
  echo "LD-reference SNPs: $n_ref   annotation rows kept: $n_annot   columns: $(head -n 1 "$dl/annot_hm3.txt" | wc -w)"
  if (( n_annot != n_ref )); then
    echo "Some LD-reference SNPs have no annotation row. Is this the annotation file that goes with $LD_NAME?" >&2
    exit 1
  fi
  gcloud "${gflags[@]}" storage cp "$dl/annot_hm3.txt" "$INPUTS/annot/annot_hm3.txt"
fi

# ---- Summary statistics ----------------------------------------------------------------
if ! in_bucket "$INPUTS/sumstats/$SUMSTATS_FILE"; then
  get "$SUMSTATS_URL"
  zcat "$dl/$SUMSTATS_FILE" | head -n 3 || true
  gcloud "${gflags[@]}" storage cp "$dl/$SUMSTATS_FILE" "$INPUTS/sumstats/"
fi

echo; echo "Staged under $INPUTS:"
gcloud "${gflags[@]}" storage du -s -r "$INPUTS/" 2>/dev/null || gcloud "${gflags[@]}" storage ls -r "$INPUTS/" | head -n 30
echo "Done. Delete the local downloads when finished:  rm -rf $dl"
echo "Next (instructor): the genotype subset, INSTRUCTOR.md step 11."
