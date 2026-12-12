#!/usr/bin/env bash
# =============================================================================
# prep/make_genome_subset.sh -- Run once, before class. The longest
# prep job: plan for it to run overnight.
#
# Builds the genotype file set participants score in step 05, and posts it:
#     $INPUTS/genotypes/hm3_autosomes.pgen / .pvar / .psam
# = All of Us v9 srWGS genotypes (ACAF threshold callset), HapMap3 variants
#   only, chromosomes 1-22, variants named by rsID, 1 person in
#   GENO_SAMPLE_MOD (default 10: about 50,000 people).
#
# Why 1 in 10: the full cohort at ~1 million variants is ~130 GB in PLINK 1
# format; too much for thirty people to copy in class. One in ten keeps
# thousands of people in every large ancestry group, enough for the step-06
# comparison, at about a tenth of the size.
#
# How: Session 1's scripts/prep/subset_aou_genotypes.sh, once per
# chromosome, then one PLINK 2 merge. Each chromosome reads only the
# HapMap3 variants out of All of Us's file. That is fast if the dataset is
# MOUNTED on the VM (ACAF_DIR = the mounted pgen folder; find it with
# scripts/prep/check_genotype_access.sh) and slow if every chromosome file
# must be copied first (chromosome 1's file is several hundred GB).
#
# Before running:
#   1. scripts/prep/stage_resources.sh, which puts LDpred2's HapMap3 map
#      (map_hm3.rds) in the bucket; this script copies it from there
#   2. a VM with 8+ CPUs, 500 GB disk, and AUTOSTOP OFF or longer than the
#      job (reading through a mount looks idle to autostop).
# Test on one chromosome first, and time it:
#     time CHROMS=22 bash scripts/prep/make_genome_subset.sh
# Then all 22 (re-running skips chromosomes already built):
#     bash scripts/prep/make_genome_subset.sh
#
# The mounted dataset is found automatically (see "Where the All of Us
# files are" below). To point at a folder yourself, set ACAF_DIR to the
# full path, in quotes, WITHOUT angle brackets (in bash, < and > redirect
# input and output):
#     ACAF_DIR="$HOME/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen" \
#       bash scripts/prep/make_genome_subset.sh
# =============================================================================
source "$(dirname "$0")/../common.sh"
: "${INPUTS:?Set WORKSHOP_BUCKET in config.sh}"
export HM3_MAP="${HM3_MAP:-lab_data/map_hm3.rds}"
GENO_SAMPLE_MOD="${GENO_SAMPLE_MOD:-10}"
CHROMS="${CHROMS:-$(seq 1 22)}"

# ---- Where the All of Us files are ------------------------------------------------
# The Workbench mounts the workspace's data under ~/workspace/. If ACAF_DIR is
# not set, look there for the v9 ACAF pgen folder. Reading through the mount
# fetches only the parts PLINK needs; without it, subset_aou_genotypes.sh
# would copy each chromosome's whole file from the bucket (hundreds of GB).
if [[ -z "${ACAF_DIR:-}" ]]; then
  # compgen -G lists the paths a wildcard pattern matches (nothing if none).
  mapfile -t found < <(compgen -G "$HOME/workspace/*/v9/wgs/short_read/snpindel/acaf_threshold/pgen" || true)
  if (( ${#found[@]} == 1 )); then
    export ACAF_DIR="${found[0]}"
    echo "Using the mounted All of Us folder: $ACAF_DIR"
  elif (( ${#found[@]} > 1 )); then
    echo "More than one mounted ACAF folder; set ACAF_DIR to one of:" >&2
    printf '  %s\n' "${found[@]}" >&2
    exit 1
  else
    echo "No mounted ACAF folder under ~/workspace/: every chromosome file will be" >&2
    echo "COPIED from the bucket (slow, needs lots of disk). Check with:" >&2
    echo "  bash scripts/prep/check_genotype_access.sh" >&2
  fi
fi
if [[ ! -s "$HM3_MAP" ]]; then
  echo "Copying the HapMap3 map from $INPUTS/hm3/ ..."
  mkdir -p "$(dirname "$HM3_MAP")"
  if ! gcloud "${gflags[@]}" storage cp "$INPUTS/hm3/map_hm3.rds" "$HM3_MAP"; then
    echo "No HapMap3 map in the bucket. Run scripts/prep/stage_resources.sh first." >&2
    exit 1
  fi
fi

# ---- One chromosome at a time ---------------------------------------------------------
for c in $CHROMS; do
  if [[ -s "lab_data/chr${c}_hm3.pgen" ]]; then
    echo "chr$c: already built, skipping."
    continue
  fi
  echo "===== chr$c  (started $(date +%H:%M:%S))"
  CHROM=$c SAMPLE_MOD=$GENO_SAMPLE_MOD bash scripts/prep/subset_aou_genotypes.sh
done

# ---- Merge, only when all 22 are there -------------------------------------------------
missing=""
for c in $(seq 1 22); do
  [[ -s "lab_data/chr${c}_hm3.pgen" ]] || missing="$missing $c"
done
if [[ -n "$missing" ]]; then
  echo "Not merging yet; chromosomes still to build:$missing"
  exit 0
fi
# --pmerge-list FILE pfile   merge the PLINK 2 file sets named in FILE (one
#                            prefix per line) into one .pgen/.pvar/.psam set
#                            at --out. Every chromosome has the same people
#                            (the same keep list), so this only stacks the
#                            chromosomes' variants.
for c in $(seq 1 22); do echo "lab_data/chr${c}_hm3"; done > lab_data/merge_list.txt
p2 --pmerge-list lab_data/merge_list.txt pfile --out "lab_data/$GENO_STEM"
echo "Variants: $(grep -vc '^#' "lab_data/$GENO_STEM.pvar")"
ls -lh "lab_data/$GENO_STEM".*

for ext in pgen pvar psam; do
  gcloud "${gflags[@]}" storage cp "lab_data/$GENO_STEM.$ext" "$INPUTS/genotypes/"
done
gcloud "${gflags[@]}" storage ls -l "$INPUTS/genotypes/"
echo "Done. The per-chromosome files in lab_data/ can be deleted:  rm lab_data/chr*_hm3.*"
