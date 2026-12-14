#!/usr/bin/env bash
# =============================================================================
# prep/stage_resources.sh -- INSTRUCTOR, once, before class.
#
# Downloads the public inputs, checks them, and uploads them into the
# workshop bucket (WORKSHOP_BUCKET in config.sh, a gs:// address), in the
# folder sbayesrc_workshop/. The lab's steps read them there, through the
# bucket's mounted folder on each VM ($INPUTS):
#
#   $INPUTS/tools/gctb                 GCTB 2.5.5, Linux build
#   $INPUTS/tools/plink2               PLINK 2 (only used if a VM lacks one)
#   $INPUTS/ld/ukbEUR_HM3/             SBayesRC LD reference (eigen-decomposed)
#   $INPUTS/annot/annot_hm3.txt        BaselineLD v2.2 annotations, cut down
#                                      to the LD reference's SNPs
#   $INPUTS/sumstats/GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR.gz
#   $INPUTS/hm3/map_hm3.rds            LDpred2's HapMap3 map (GRCh38 positions in
#                                      pos_hg38), for the genotype subset
#
# Sources (cite them on the slides and in the README):
#   GCTB / SBayesRC: Zheng et al. (2024) Nat Genet 56:767-777,
#     doi:10.1038/s41588-024-01704-y; https://gctbhub.cloud.edu.au/software/gctb/
#   Height GWAS: Yengo et al. (2022) Nature 610:704-712,
#     doi:10.1038/s41586-022-05275-y; GIANT consortium data files page.
#   HapMap3 map: LDpred2's map_hm3.rds (Prive et al.), figshare file
#     36360900, as linked in https://privefl.github.io/bigsnpr/articles/LDpred2
#
# Run on a Workbench VM (JupyterLab terminal), from the repo root, after
# filling in config.sh:
#     bash scripts/prep/stage_resources.sh
# Needs ~40 GB free disk while it runs (the full annotation file is large
# before it is cut down). Each piece is skipped if it is already in the
# bucket, so the script can be re-run after an interruption.
#
# Clean-up: each download, and everything unzipped from it, is deleted as
# soon as that piece is in the bucket. Deleting comes AFTER the upload, and
# the script stops at the first failing command (set -e in common.sh), so
# a failed upload keeps its download and a re-run reuses it instead of
# downloading again. When everything is staged, prep_download/
# itself is removed.
#
# IF THE VM CANNOT REACH THESE SITES (curl fails with a network error):
# download the same files on your own computer and upload them to the
# workspace bucket with the Workbench's upload button, into
# sbayesrc_workshop/download/, then run this script with FROM_BUCKET=1.
# =============================================================================
source "$(dirname "$0")/../common.sh"
: "${WORKSHOP_BUCKET:?Set WORKSHOP_BUCKET in config.sh}"
# Where the uploads go: the bucket's gs:// address. (The same folder as
# $INPUTS, which is its mounted view on the VM.)
dest="${WORKSHOP_BUCKET%/}/sbayesrc_workshop"

GCTB_URL=https://gctbhub.cloud.edu.au/software/gctb/download/gctb_2.5.5_Linux.zip
PLINK2_URL=https://s3.amazonaws.com/plink2-assets/alpha6/plink2_linux_x86_64_20260918.zip
SBRC=https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0
LD_URL=$SBRC/LD/HapMap3/$LD_NAME.zip
ANNOT_URL=$SBRC/Annotation/annot_baseline2.2.zip
SUMSTATS_URL=https://giant-consortium.web.broadinstitute.org/images/f/f7/GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR.gz
HM3_MAP_URL=https://figshare.com/ndownloader/files/36360900

dl=prep_download        # a temporary folder in the repo; removed at the end
mkdir -p "$dl"

# in_bucket PATH: true if PATH exists in the bucket (ls succeeds quietly).
in_bucket() { gcloud "${gflags[@]}" storage ls "$1" >/dev/null 2>&1; }

# get URL [NAME]: download URL into $dl/NAME (or copy it from
# $dest/download/NAME with FROM_BUCKET=1), unless it is already there.
# NAME defaults to the last part of the URL; give it when the URL does not
# end in a file name (figshare's links end in a number).
#
# A file you put in prep_download/ yourself (for example, downloaded in your
# browser and uploaded through the JupyterLab file browser) counts as
# "already there": get() uses it and downloads nothing.
get() {
  local url="$1" name code=""
  name="${2:-$(basename "$url")}"
  if [[ -s "$dl/$name" ]]; then return 0; fi
  echo "Downloading $name ..."
  if [[ "${FROM_BUCKET:-}" == 1 ]]; then
    gcloud "${gflags[@]}" storage cp "$dest/download/$name" "$dl/$name"
  else
    # -w '%{http_code}': report the server's status code (200 = OK).
    code=$(curl --fail --location --retry 2 -o "$dl/$name" -w '%{http_code}' "$url")
  fi
  # Some sites (figshare is one) can answer a scripted download with an
  # empty page instead of the file, without an error code. curl then
  # "succeeds" with a 0-byte file. Catch that here, not in a later step.
  if [[ ! -s "$dl/$name" ]]; then
    rm -f "${dl:?}/$name"
    echo "The download of $name is EMPTY (server status ${code:-n/a}): the site sent no file." >&2
    echo "Download it in your browser instead:" >&2
    echo "  $url" >&2
    echo "then upload it in JupyterLab (file browser, Upload button) into the folder" >&2
    echo "  $PWD/$dl/   as   $name" >&2
    echo "and run this script again; it will use your copy." >&2
    exit 1
  fi
  ls -lh "$dl/$name"
}

# ---- Programs -----------------------------------------------------------------------
if ! in_bucket "$dest/tools/gctb"; then
  get "$GCTB_URL"
  unzip -o -q "$dl/$(basename "$GCTB_URL")" -d "$dl/gctb"
  # -print -quit: print the first match and stop (no pipe to head; see below).
  gctb_bin=$(find "$dl/gctb" -type f -name gctb -print -quit)
  chmod +x "$gctb_bin"
  "$gctb_bin" 2>&1 | head -n 5 || true      # its banner names the version
  gcloud "${gflags[@]}" storage cp "$gctb_bin" "$dest/tools/gctb"
  rm -rf "${dl:?}/gctb" "${dl:?}/$(basename "$GCTB_URL")"
fi
if ! in_bucket "$dest/tools/plink2"; then
  get "$PLINK2_URL"
  unzip -o -q "$dl/$(basename "$PLINK2_URL")" -d "$dl/plink2"
  gcloud "${gflags[@]}" storage cp "$dl/plink2/plink2" "$dest/tools/plink2"
  rm -rf "${dl:?}/plink2" "${dl:?}/$(basename "$PLINK2_URL")"
fi

# ---- LD reference ------------------------------------------------------------------
if ! in_bucket "$dest/ld/$LD_NAME/snp.info"; then
  get "$LD_URL"
  unzip -o -q "$dl/$LD_NAME.zip" -d "$dl"
  # The zip holds one folder: ldm.info, snp.info, and one .eigen.bin file per block.
  # A pipe into head needs "|| true": head quits after 5 lines while ls is
  # still writing the other ~600 names, ls is stopped by a "broken pipe"
  # signal, and with pipefail (common.sh) that would stop the whole script.
  ls "$dl/$LD_NAME" | head -n 5 || true
  echo "SNPs: $(( $(wc -l < "$dl/$LD_NAME/snp.info") - 1 ))   blocks: $(ls "$dl/$LD_NAME" | grep -c eigen.bin)"
  gcloud "${gflags[@]}" storage cp -r "$dl/$LD_NAME" "$dest/ld/"
  # Uploaded: delete the zip and the LD blocks. Keep snp.info, which the
  # annotation step below reads.
  rm -f "${dl:?}/$LD_NAME.zip"
  find "${dl:?}/$LD_NAME" -type f ! -name snp.info -delete
else
  # The annotation step below needs snp.info locally.
  mkdir -p "$dl/$LD_NAME"
  gcloud "${gflags[@]}" storage cp "$dest/ld/$LD_NAME/snp.info" "$dl/$LD_NAME/snp.info"
fi

# ---- Annotations, cut down to the LD reference's SNPs -------------------------------
# The published file covers about 8 million SNPs (the authors' README).
# SBayesRC looks up each SNP's annotations by SNP ID and ignores rows it
# does not need, so keeping only the LD reference's SNPs changes nothing in
# the analysis; it just makes a much smaller file for everyone to copy.
# (In the SBayesRC R package, R/sbr_eigen.r: annotations are matched with
# match(SNP IDs) and a SNP without a row gets 0 for every annotation, i.e.
# only the intercept. GCTB is by the same authors; we assume it does the
# same, which the rehearsal should confirm from GCTB's log.)
if ! in_bucket "$dest/annot/annot_hm3.txt"; then
  get "$ANNOT_URL"
  unzip -o -q "$dl/annot_baseline2.2.zip" -d "$dl/annot"
  annot_txt=$(find "$dl/annot" -type f -name '*.txt' -print -quit)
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
  # How many LD-reference SNPs have an annotation row? A SNP without one is
  # not an error: SBayesRC gives it 0 for every annotation. But many missing
  # SNPs would mean the wrong annotation file (or different SNP IDs), and
  # the annotations would then do little: so report it, and warn if more
  # than 1% are missing.
  n_ref=$(( $(wc -l < "$dl/$LD_NAME/snp.info") - 1 ))
  n_annot=$(( $(wc -l < "$dl/annot_hm3.txt") - 1 ))
  echo "LD-reference SNPs: $n_ref   with an annotation row: $n_annot   columns: $(head -n 1 "$dl/annot_hm3.txt" | wc -w)"
  if (( (n_ref - n_annot) * 100 > n_ref )); then
    echo "WARNING: $((n_ref - n_annot)) LD-reference SNPs (over 1%) have no annotation row; they get" >&2
    echo "all-zero annotations. Is this the annotation file that goes with $LD_NAME?" >&2
  fi
  gcloud "${gflags[@]}" storage cp "$dl/annot_hm3.txt" "$dest/annot/annot_hm3.txt"
  rm -rf "${dl:?}/annot" "${dl:?}/annot_baseline2.2.zip" "${dl:?}/annot_hm3.txt"
fi

# ---- Summary statistics ----------------------------------------------------------------
if ! in_bucket "$dest/sumstats/$SUMSTATS_FILE"; then
  get "$SUMSTATS_URL"
  zcat "$dl/$SUMSTATS_FILE" | head -n 3 || true
  gcloud "${gflags[@]}" storage cp "$dl/$SUMSTATS_FILE" "$dest/sumstats/"
  rm -f "${dl:?}/$SUMSTATS_FILE"
fi

# ---- HapMap3 map (GRCh38 positions) -------------------------------------------------------
# Uploaded unchanged. The genotype subset (prep/match_hm3_to_aou.R) reads
# its pos_hg38 column, since All of Us positions are on GRCh38. Check now,
# rather than in the overnight job, that the file has that column: this
# prints its size and columns, and stops if pos_hg38 is missing.
if ! in_bucket "$dest/hm3/map_hm3.rds"; then
  get "$HM3_MAP_URL" map_hm3.rds
  Rscript -e 'm <- readRDS(commandArgs(TRUE)[1]);
              cat("HapMap3 map:", nrow(m), "variants; columns:", names(m), "\n");
              if (!"pos_hg38" %in% names(m)) stop("no pos_hg38 column: not the map with GRCh38 positions")' \
    "$dl/map_hm3.rds"
  gcloud "${gflags[@]}" storage cp "$dl/map_hm3.rds" "$dest/hm3/map_hm3.rds"
  rm -f "${dl:?}/map_hm3.rds"
fi

echo; echo "Staged under $dest:"
# (|| true at the end: the listing is for reading only, and a pipe into head
# can fail as explained in the LD section; it must not stop the clean-up below.)
{ gcloud "${gflags[@]}" storage du -s -r "$dest/" 2>/dev/null || gcloud "${gflags[@]}" storage ls -r "$dest/" | head -n 30; } || true
# Everything is in the bucket now (the listing above), so the local
# download folder goes too: what is left is only the LD reference's snp.info.
rm -rf "${dl:?}"
echo "Done. Local downloads deleted; everything is in $dest/."
echo "Next (instructor): the genotype subset, INSTRUCTOR.md step 11."
