#!/usr/bin/env bash
# =============================================================================
# prep/make_genome_subset.sh -- Run once, before class. The longest
# prep job: plan for it to run overnight.
#
# Builds the genotype file set participants score in step 05, and posts it:
#     $INPUTS/genotypes/hm3_autosomes.pgen / .pvar / .psam
# = All of Us v9 srWGS genotypes (ACAF threshold callset), HapMap3 variants
#   only, chromosomes 1-22, variants named by rsID, and up to
#   GENO_N_PER_GROUP (3,000) unrelated people from each ancestry group in
#   GENO_GROUPS (afr, amr, eas, eur, mid, sas), chosen at random by
#   scripts/prep/choose_people.R.
#
# Why so few people: step 05 reads all of the file, on every VM, through
# the mounted bucket. With 1 person in 10 (~9 GB) that took 2.5 hours; with
# 3,000 per group it takes about 2 minutes, and it is enough for the
# step-06 comparison across groups.
#
# How: Session 1's scripts/prep/subset_aou_genotypes.sh, once per
# chromosome, then one PLINK 2 merge. Each chromosome reads only the
# HapMap3 variants out of All of Us's file, in the mounted dataset
# (ACAF_DIR in config.sh): the mount fetches only the parts PLINK reads.
# The per-chromosome files are built in prep_work/ on the VM's disk; the
# merged set is then uploaded into the workshop bucket (gcloud, to the
# gs:// address in WORKSHOP_BUCKET).
#
# Before running:
#   1. scripts/prep/stage_resources.sh, which puts LDpred2's HapMap3 map
#      (map_hm3.rds) in the bucket; this script reads it there
#   2. a VM with 8+ CPUs, 200 GB disk, and AUTOSTOP OFF or longer than the
#      job (reading through a mount looks idle to autostop).
# Test on one chromosome first, and time it:
#     time CHROMS=22 bash scripts/prep/make_genome_subset.sh
# Then all 22 (re-running skips chromosomes already built):
#     bash scripts/prep/make_genome_subset.sh
#
# Two checks keep it from redoing work:
#   * if the merged genotypes are already in the bucket, it stops at once
#     (to build them again anyway: FORCE=1 bash scripts/prep/make_genome_subset.sh)
#   * a chromosome already built in prep_work/ is skipped, but only if it is
#     complete (see built() below)
# =============================================================================
source "$(dirname "$0")/../common.sh"
: "${WORKSHOP_BUCKET:?Set WORKSHOP_BUCKET in config.sh}"
GENO_N_PER_GROUP="${GENO_N_PER_GROUP:-3000}"
GENO_GROUPS="${GENO_GROUPS:-afr,amr,eas,eur,mid,sas}"
CHROMS="${CHROMS:-$(seq 1 22)}"
mkdir -p prep_work
if [[ ! -d "$ACAF_DIR" ]]; then
  echo "No folder $ACAF_DIR: check ACAF_DIR in config.sh." >&2
  exit 1
fi

# ---- Already in the bucket? -----------------------------------------------------------
# Looked up through the bucket's mounted folder ($INPUTS). If the merged
# genotypes are there, there is nothing to do, unless FORCE=1.
if [[ -e "$INPUTS/genotypes/$GENO_STEM.pgen" && "${FORCE:-}" != 1 ]]; then
  echo "The genotypes are already in the bucket:"
  ls -lh "$INPUTS/genotypes/"
  echo "Nothing to do. To build them again anyway:"
  echo "  FORCE=1 bash scripts/prep/make_genome_subset.sh"
  exit 0
fi
echo "Reading All of Us genotypes in: $ACAF_DIR"

# ---- The people, chosen once for all chromosomes --------------------------------------
if [[ "${ACAF_FORMAT:-pgen}" == bed ]]; then sample_ext=fam; else sample_ext=psam; fi
matches=("$ACAF_DIR"/*chr1.$sample_ext)
Rscript scripts/prep/choose_people.R "${matches[0]}" "$ANC_FILE" "$REL_FILE" \
  "$GENO_N_PER_GROUP" "$GENO_GROUPS" "$SEED" prep_work/keep.txt

# built C: true if chromosome C is already complete in prep_work/: its three
# files exist and PLINK can read the whole .pgen (--validate checks every
# variant record). PLINK writes the .pgen last, so a run stopped while
# writing leaves a .pgen that is cut short; --validate fails on it, and the
# chromosome is built again. It must also have exactly the people in
# keep.txt, so a chromosome built for another choice of people is rebuilt.
built() {
  local f="prep_work/chr$1_hm3"
  [[ -s "$f.pgen" && -s "$f.pvar" && -s "$f.psam" ]] &&
    cmp -s <(tail -n +2 "$f.psam" | cut -f 1 | sort) <(tail -n +2 prep_work/keep.txt | sort) &&
    "$PLINK2" --pfile "$f" --validate --out prep_work/validate >/dev/null 2>&1
}

# ---- One chromosome at a time ---------------------------------------------------------
for c in $CHROMS; do
  if built "$c"; then
    echo "chr$c: already built, skipping."
    continue
  fi
  echo "===== chr$c  (started $(date +%H:%M:%S))"
  CHROM=$c KEEP_FILE=prep_work/keep.txt bash scripts/prep/subset_aou_genotypes.sh
done

# ---- Merge, only when all 22 are there -------------------------------------------------
missing=""
for c in $(seq 1 22); do
  built "$c" || missing="$missing $c"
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
for c in $(seq 1 22); do echo "prep_work/chr${c}_hm3"; done > prep_work/merge_list.txt
p2 --pmerge-list prep_work/merge_list.txt pfile --out "prep_work/$GENO_STEM"
echo "Variants: $(grep -vc '^#' "prep_work/$GENO_STEM.pvar")"

# Upload into the workshop bucket, then list what is there.
dest="${WORKSHOP_BUCKET%/}/sbayesrc_workshop/genotypes/"
gcloud "${gflags[@]}" storage cp "prep_work/$GENO_STEM".{pgen,pvar,psam} "$dest"
gcloud "${gflags[@]}" storage ls -l "$dest"
echo "Done. prep_work/ can now be deleted:  rm -r prep_work"
