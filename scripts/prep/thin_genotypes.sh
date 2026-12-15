#!/usr/bin/env bash
# =============================================================================
# thin_genotypes.sh -- make the workshop's genotype file smaller, by
# ancestry group (INSTRUCTOR, once, after make_genome_subset.sh).
#
# Why: step 05 copies the genotype file to each participant's VM and scores
# it; both take time in proportion to the number of people. With 1 person
# in 10 of All of Us the file is about 9 GB. Europeans are about half of
# All of Us, and SBayesRC's accuracy in Europeans is precise with far fewer
# of them, so most of the saving comes from them. Every other group stays
# whole: they are the groups whose accuracy is least precise already.
#
# Who stays in the file:
#   * every person in the afr, eas, mid and sas groups
#   * 1 European (eur) in EUR_MOD of All of Us: people whose ID divides
#     evenly by EUR_MOD (40: about 5,000 Europeans). EUR_MOD must be a
#     multiple of the 1-in-N the file was built with (10), so that it picks
#     a fixed share of the people in it.
#   * NOT the amr (Admixed American) group: the workshop does not analyse
#     it (All of Us rules), so it does not need to be in the file
#   * NOT people with no ancestry prediction (step 06 could not group them)
#
# Run on a Workbench VM, from the repo root:
#     bash scripts/prep/thin_genotypes.sh
# It reads the current genotypes from step 05's copy in work/geno/ (or
# copies them there first), writes the smaller set in prep_work/, and
# uploads it to the bucket in place of the current one. A participant's
# step 05 then sees a file of a different size and copies it again.
# =============================================================================
source "$(dirname "$0")/../common.sh"
: "${WORKSHOP_BUCKET:?Set WORKSHOP_BUCKET in config.sh}"
EUR_MOD="${EUR_MOD:-40}"
geno="work/geno/$GENO_STEM"
mkdir -p prep_work work/geno

# ---- 1. The current file, on this VM's disk ---------------------------------------
# (Reading it through the mount is slow: see step 05.)
for ext in pgen pvar psam; do
  src="$INPUTS/genotypes/$GENO_STEM.$ext"
  if [[ -s "$geno.$ext" && $(stat -c %s "$src") == $(stat -c %s "$geno.$ext") ]]; then
    continue
  fi
  echo "Copying $GENO_STEM.$ext to this VM ..."
  cp "$src" "$geno.$ext.part"
  mv "$geno.$ext.part" "$geno.$ext"
done

# ---- 2. The keep list -----------------------------------------------------------
# awk reads two files: first the ancestry file (remember each person's
# group), then the .psam (decide for each person in the genotype file).
# Columns are found by their names in the header lines, not by position.
#   FNR == NR      true while awk reads the first file
awk -F'\t' -v mod="$EUR_MOD" '
  FNR == NR && FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "research_id") id = i; if ($i == "ancestry_pred") a = i }; next }
  FNR == NR             { group[$id] = $a; next }
  FNR == 1              { for (i = 1; i <= NF; i++) if ($i == "#IID" || $i == "IID") iid = i; next }
  {
    g = group[$iid]
    if (g == "" || g == "amr") next
    if (g == "eur" && $iid % mod != 0) next
    print $iid
  }' "$ANC_FILE" "$geno.psam" > prep_work/keep_thin.txt

# How many people per group: before and after. These counts stay on the
# instructor's screen (person counts of All of Us groups are aggregate,
# but do not paste any count of 1-20 anywhere outside the Workbench).
echo "People per ancestry group, before -> after:"
awk -F'\t' '
  FILENAME == ARGV[1] && FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "research_id") id = i; if ($i == "ancestry_pred") a = i }; next }
  FILENAME == ARGV[1] { group[$id] = $a; next }
  FILENAME == ARGV[2] && FNR == 1 { for (i = 1; i <= NF; i++) if ($i == "#IID" || $i == "IID") iid = i; next }
  FILENAME == ARGV[2] { g = group[$iid]; if (g == "") g = "(none)"; before[g]++; next }
  { after[group[$1]]++ }
  END { for (g in before) printf "  %-8s %8d -> %8d\n", g, before[g], after[g] }
' "$ANC_FILE" "$geno.psam" prep_work/keep_thin.txt | sort

# ---- 3. The smaller file -----------------------------------------------------------
#   --keep FILE     keep only the people listed (one ID per line)
p2 --pfile "$geno" --keep prep_work/keep_thin.txt --make-pgen --out "prep_work/$GENO_STEM"
ls -lh "prep_work/$GENO_STEM".*

# ---- 4. Into the bucket, in place of the current file ----------------------------------
dest="${WORKSHOP_BUCKET%/}/sbayesrc_workshop/genotypes/"
gcloud "${gflags[@]}" storage cp "prep_work/$GENO_STEM".{pgen,pvar,psam} "$dest"
gcloud "${gflags[@]}" storage ls -l "$dest"
# This VM's copy in work/geno/ is now the old file; remove it, so step 05
# copies the new one.
rm -f "$geno".pgen "$geno".pvar "$geno".psam
echo "Done. prep_work/ can now be deleted:  rm -r prep_work"
