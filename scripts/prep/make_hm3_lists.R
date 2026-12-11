#!/usr/bin/env Rscript
# =============================================================================
# make_hm3_lists.R -- match a HapMap3 variant list against an All of Us
# variant file, and pick the people to keep. Writes three small text files
# for PLINK. (Session 1's make_hm3_lists.py, translated to R.)
#
# Run by scripts/prep/subset_aou_genotypes.sh. Usage:
#     Rscript scripts/prep/make_hm3_lists.R HM3_LIST VARIANTS SAMPLES CHROM SAMPLE_MOD OUT_DIR
# for example
#     Rscript scripts/prep/make_hm3_lists.R lab_data/hm3_hg38.tsv \
#         acaf.pvar acaf.psam 22 10 lab_data/aou_tmp
#
# Inputs
#   HM3_LIST    the HapMap3 list: tab-separated, with a header line naming
#               the columns rsid, chr, pos, a1, a2. Positions on GRCh38.
#   VARIANTS    All of Us's variant file for one chromosome: a .pvar
#               (columns #CHROM POS ID REF ALT, after any ## comment lines)
#               or a .bim (columns chr id cM pos a1 a2, no header)
#   SAMPLES     All of Us's sample file: a .psam (header line starts with #,
#               has an IID column) or a .fam (no header; IID is column 2)
#   CHROM       which chromosome the variant file holds (22)
#   SAMPLE_MOD  keep people whose ID divides evenly by this (1 = everyone)
#
# Outputs, in OUT_DIR
#   extract.txt  one All of Us variant ID per line (chr22:pos:ref:alt) that
#                matches a HapMap3 variant; PLINK's --extract reads it
#   rename.txt   two columns: that ID, then the rsID; PLINK's --update-name
#   keep.txt     one person ID per line (header #IID); PLINK's --keep
#
# How the matching works. All of Us names variants chr22:pos:ref:alt, and
# the HapMap3 list names them by rsID. The two can only be matched on what
# they share: the position and the pair of alleles. We build the same KEY
# for both, "position:allele:allele" with the two alleles in alphabetical
# order, so that A/G and G/A give the same key (which allele a list calls
# "a1" is a convention that differs between sources), and merge on it.
# =============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) stop("Usage: Rscript make_hm3_lists.R HM3_LIST VARIANTS SAMPLES CHROM SAMPLE_MOD OUT_DIR")
hm3_file <- args[1]; variants_file <- args[2]; samples_file <- args[3]
chrom <- sub("^chr", "", args[4]); sample_mod <- as.integer(args[5]); out_dir <- args[6]

# The key: position, then the two alleles in alphabetical order.
# pmin/pmax compare text alphabetically, element by element.
allele_key <- function(pos, x, y) {
  x <- toupper(x); y <- toupper(y)
  paste(pos, pmin(x, y), pmax(x, y), sep = ":")
}

# ---- 1. The HapMap3 variants on this chromosome ----------------------------------
hm3 <- fread(hm3_file, colClasses = "character")
hm3 <- hm3[sub("^chr", "", chr) == chrom]
hm3[, key := allele_key(pos, a1, a2)]
cat(sprintf("HapMap3 variants on chr%s in the list: %d\n", chrom, nrow(hm3)))

# ---- 2. The All of Us variants -----------------------------------------------------
if (grepl("\\.bim$", variants_file)) {
  # .bim columns: chr, id, cM, pos, allele1 (alt), allele2 (ref)
  v <- fread(variants_file, header = FALSE, colClasses = "character",
             col.names = c("CHROM", "ID", "CM", "POS", "ALT", "REF"))
} else {
  # .pvar: skip the ## comment lines; the header line starts with #CHROM.
  v <- fread(variants_file, skip = "#CHROM", colClasses = "character", select = 1:5)
  setnames(v, c("CHROM", "POS", "ID", "REF", "ALT"))
}
# More than one alternate allele at a position (multiallelic): PGI weights
# assume two alleles, so these are skipped.
n_multiallelic <- v[grepl(",", ALT), .N]
v <- v[!grepl(",", ALT)]
v[, key := allele_key(POS, REF, ALT)]

# ---- 3. Match on the key -------------------------------------------------------------
m <- merge(v, hm3[, .(key, rsid)], by = "key")
# If two All of Us variants match the same rsID, keep only the first: one
# rsID must never name two variants.
m <- m[!duplicated(rsid)]
cat(sprintf("Matched in the All of Us file: %d  (multiallelic sites skipped: %d)\n",
            nrow(m), n_multiallelic))
if (nrow(m) == 0) {
  stop("No matches. Are the HapMap3 positions on GRCh38, and are the columns named rsid chr pos a1 a2?")
}
# The ID PLINK will give each variant (--set-all-var-ids 'chr@:#:$r:$a').
m[, variant_id := paste0("chr", chrom, ":", POS, ":", REF, ":", ALT)]
writeLines(m$variant_id, file.path(out_dir, "extract.txt"))
fwrite(m[, .(variant_id, rsid)], file.path(out_dir, "rename.txt"), sep = "\t", col.names = FALSE)

# ---- 4. The people to keep -------------------------------------------------------------
if (grepl("\\.fam$", samples_file)) {
  ids <- fread(samples_file, header = FALSE, colClasses = "character")[[2]]   # IID: column 2
} else {
  s <- fread(samples_file, skip = "#", colClasses = "character")             # header: #FID IID or #IID
  setnames(s, sub("^#", "", names(s)))
  ids <- s$IID
}
# The same 1-in-N rule as the phenotype query: MOD(person_id, N) = 0.
# %% is R's remainder after division, like SQL's MOD.
keep <- ids[as.numeric(ids) %% sample_mod == 0]
writeLines(c("#IID", keep), file.path(out_dir, "keep.txt"))

# Printed counts are exact unless COUNTS=rounded (scripts/analysis_settings.sh),
# which rounds them to the nearest hundred: these are participant counts,
# and this printout could end up in a shared terminal log.
about <- function(n) {
  if (Sys.getenv("COUNTS", "exact") == "exact" && n > 20) return(format(n, big.mark = ","))
  if (round(n, -2) == 0) return("under 100")
  paste("about", format(round(n, -2), big.mark = ","))
}
cat(sprintf("People in the file: %s; kept (1 in %d): %s\n",
            about(length(ids)), sample_mod, about(length(keep))))
