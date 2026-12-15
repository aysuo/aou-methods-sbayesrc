#!/usr/bin/env bash
# =============================================================================
# subset_aou_genotypes.sh -- from All of Us's whole-genome files, make a
# small PLINK file set: one chromosome, HapMap3 variants only, the chosen
# people, variants named by rsID.
#
# Session 1's script, reused. In Session 2 it is run once per chromosome
# by scripts/prep/make_genome_subset.sh (INSTRUCTOR, before class).
#
# Why this exists: All of Us publishes its genotypes as one huge file set
# per chromosome (the "ACAF threshold" callset: every variant that passed
# an allele-frequency filter, for every sequenced person), which will take 
# a long time to read. We do not need to all variants for this workshop, 
# our PGI weights are for HapMap3 variants. Moreover, The SNP id's in SBayesRC 
# output are rsID (since rsID's are used in the LD reference data, 
# and All of Us variants are named chr:pos:ref. So here we subset the data to 
# HapMap3 and the chosen individuals, and convert the SNP id's to rsID.
#
# Inputs (settings from config.sh, each can be overridden for one run):
#   CHROM         which chromosome (22)
#   ACAF_DIR      the folder with All of Us's files: the mounted ACAF
#                 dataset on this VM. The files are read where they are;
#                 the mount fetches only the parts PLINK reads.
#   ACAF_FORMAT   pgen (PLINK 2, the default) or bed (PLINK 1; then
#                 ACAF_DIR must be the plink_bed folder)
#   HM3_MAP       LDpred2's HapMap3 map, map_hm3.rds (GRCh38 positions in
#                 its pos_hg38 column), as staged in the workshop bucket
#   KEEP_FILE     the people to keep, one ID per line (made by
#                 scripts/prep/choose_people.R, run by make_genome_subset.sh)
#
# Output: prep_work/chr${CHROM}_hm3.pgen / .pvar / .psam (PLINK 2 format)
#
# Steps, in order (each is marked below):
#   a. find All of Us's files for this chromosome
#   b. match the HapMap3 list against the variant file: which All of Us
#      variants to keep, and what rsID each gets (scripts/prep/match_hm3_to_aou.R)
#   c. PLINK: keep the listed variants and people, split multiallelics
#   d. PLINK: rename the variants to rsIDs
#   e. clean up
# =============================================================================
source "$(dirname "$0")/../common.sh"

# ---- Settings and their defaults -------------------------------------------
CHROM="${CHROM:-22}"
ACAF_FORMAT="${ACAF_FORMAT:-pgen}"
HM3_MAP="${HM3_MAP:-$INPUTS/hm3/map_hm3.rds}"
KEEP_FILE="${KEEP_FILE:-prep_work/keep.txt}"
# The two formats use different file extensions and a different PLINK flag
# to load them. Setting them once here keeps every command below free of
# if/else. (case is bash's "which of these values is it".)
case "$ACAF_FORMAT" in
  pgen) var_ext=pvar; sample_ext=psam; geno_ext=pgen; load=(--pgen --pvar --psam) ;;
  bed)  var_ext=bim;  sample_ext=fam;  geno_ext=bed;  load=(--bed --bim --fam) ;;
  *)    echo "ACAF_FORMAT must be pgen or bed (got '$ACAF_FORMAT')" >&2; exit 1 ;;
esac
out_prefix="prep_work/chr${CHROM}_hm3"
tmp=prep_work/aou_tmp                # scratch folder for the pieces
# Start with an empty scratch folder (-r: the folder and its contents,
# -f: without asking, and without complaint if it is not there).
rm -rf "$tmp"
mkdir -p "$tmp"

if [[ ! -s "$HM3_MAP" ]]; then             # -s: exists and is not empty
  echo "No $HM3_MAP. Run scripts/prep/stage_resources.sh first." >&2
  exit 1
fi
if [[ ! -s "$KEEP_FILE" ]]; then
  echo "No $KEEP_FILE. Run scripts/prep/make_genome_subset.sh, which makes it." >&2
  exit 1
fi

# ---- a. find All of Us's files for this chromosome -------------------------
# The file names have differed between releases (chr22.pvar in one,
# acaf_threshold.chr22.pvar in another), so match any name that ENDS in
# chr22.pvar (* = anything before it). If nothing matches, bash leaves the
# pattern itself in the list, which then fails the -e (exists) test.
matches=("$ACAF_DIR"/*chr"$CHROM".$var_ext)
var_path="${matches[0]}"
if [[ ! -e "$var_path" ]]; then
  echo "No file ending in chr${CHROM}.${var_ext} in $ACAF_DIR" >&2
  echo "Check ACAF_DIR in config.sh (and ACAF_FORMAT)." >&2
  exit 1
fi
stem="${var_path%.$var_ext}"         # the name without its extension
sample_path="$stem.$sample_ext"
geno_path="$stem.$geno_ext"
echo "All of Us files:"
ls -lh "$geno_path" "$var_path" "$sample_path"
# Look at both text files before using them, but print only what is safe
# to show on a shared screen: the sample file's column names (its rows are
# person IDs), and the first five columns of the first variants (a .pvar's
# sixth column, INFO, holds allele counts, some of them small).
# awk does the job of "grep | head" in one program: skip the ## comment
# lines, print three lines, stop. (With "grep ... | head -n 3" on a big
# file, head quits after three lines while grep is still writing, and
# "set -o pipefail" in common.sh treats that as a failure.)
head -n 1 "$sample_path"
awk -F'\t' -v OFS='\t' '!/^##/ { print $1, $2, $3, $4, $5; if (++n == 3) exit }' "$var_path"

# ---- b. the lists: which variants, and their names --------------------------
# An R script does the matching (it is easier to read than the same
# logic in awk). It writes three files into $tmp:
#   positions.txt the positions of the HapMap3 matches (for PLINK pass 1)
#   extract.txt   the IDs (chr22:pos:REF:ALT) of the matched variants, as
#                 they are named after multiallelic records are split
#   rename.txt    two columns: that ID, and the rsID it becomes
Rscript scripts/prep/match_hm3_to_aou.R "$HM3_MAP" "$var_path" "$CHROM" "$tmp"

# ---- c. PLINK: keep the HapMap3 positions and people; split; select --------
# PLINK 2 is told each of the three input files by name (--pgen/--pvar/--psam,
# or --bed/--bim/--fam), and reads them in the mounted folder. Two passes:
#
# Pass 1 reads the full All of Us file once:
#   --extract bed1 FILE                keep every record at the positions in
#                                      positions.txt (chromosome, start, end)
#   --keep FILE                        keep only the people listed
#   --make-pgen multiallelics=-        write PLINK 2 files, SPLITTING each
#                                      multiallelic record (REF G, ALT A,T)
#                                      into one variant per ALT allele (G>A,
#                                      G>T). In a split variant, a person
#                                      carrying the OTHER alt allele (T, in
#                                      G>A) is coded as carrying REF; such
#                                      alleles are rare at HapMap3 SNPs, so
#                                      this barely moves anyone's score.
#   --set-all-var-ids 'chr@:#:$r:$a'   name every (split) variant
#                                      chr22:pos:REF:ALT (@ = chromosome,
#                                      # = position, $r/$a = REF and ALT).
#                                      The file's own IDs (chr22:pos:REF in
#                                      v9) omit ALT, so they are not unique.
#   --new-id-max-allele-len 1000       do not refuse long indel alleles
#
# Pass 2 works on that small result:
#   --extract FILE                     keep exactly the matched variants
#                                      (extract.txt: chr22:pos:REF:ALT IDs).
#                                      Selecting by ID is only possible AFTER
#                                      the split, which is why there are two
#                                      passes: before it, a multiallelic
#                                      record has one ID for all its alleles.
#
# PLINK 2 format (.pgen/.pvar/.psam) throughout: the format the merge and
# step 05 use, so there is no conversion on the way.
echo "PLINK subset started $(date +%H:%M:%S)"
p2 "${load[0]}" "$geno_path" "${load[1]}" "$var_path" "${load[2]}" "$sample_path" \
   --extract bed1 "$tmp/positions.txt" --keep "$KEEP_FILE" \
   --set-all-var-ids 'chr@:#:$r:$a' --new-id-max-allele-len 1000 \
   --make-pgen multiallelics=- --out "$tmp/hm3_positions"
p2 --pfile "$tmp/hm3_positions" --extract "$tmp/extract.txt" \
   --make-pgen --out "$tmp/hm3_aouids"

# ---- d. PLINK: rename the variants to rsIDs ---------------------------------
#   --update-name FILE   two columns per line: old ID, new ID
# (A separate pass: PLINK applies --update-name BEFORE --extract, so the two
# cannot share a command; the extract list would no longer match.)
# After this the .pvar carries rsIDs, so an rsID-keyed weights file matches.
p2 --pfile "$tmp/hm3_aouids" --update-name "$tmp/rename.txt" \
   --make-pgen --out "$out_prefix"
echo "PLINK finished $(date +%H:%M:%S)"

# ---- e. clean up -------------------------------------------------------------
# Remove the intermediate file sets. The small lists stay in $tmp so you
# can look at them. (Nothing in the All of Us folder is ever written to.)
rm -f "$tmp"/hm3_positions.* "$tmp"/hm3_aouids.*
# grep -vc '^#': count the lines that are not header lines (variants).
echo "Wrote $out_prefix.pgen/.pvar/.psam: $(grep -vc '^#' "$out_prefix.pvar") variants."
grep -m 3 -v '^##' "$out_prefix.pvar"        # the header and the first two variants
