#!/usr/bin/env Rscript
# =============================================================================
# match_hm3_to_aou.R -- find the HapMap3 SNPs among one chromosome's All of
# Us variants, and pick the people to keep. Writes three small text files
# for PLINK.
#
# Run by scripts/prep/subset_aou_genotypes.sh, once per chromosome. Usage:
#     Rscript scripts/prep/match_hm3_to_aou.R HM3_MAP VARIANTS SAMPLES CHROM SAMPLE_MOD OUT_DIR
# for example
#     Rscript scripts/prep/match_hm3_to_aou.R lab_data/map_hm3.rds \
#         acaf.pvar acaf.psam 22 10 lab_data/aou_tmp
#
# Inputs
#   HM3_MAP     LDpred2's HapMap3 map, map_hm3.rds (Prive et al.; figshare
#               file 36360900, linked from the LDpred2 tutorial,
#               https://privefl.github.io/bigsnpr/articles/LDpred2). An .rds
#               file is R's own format for one saved table: 1,054,330
#               HapMap3 variants, with columns chr, rsid, a0, a1, and
#               pos_hg38 (GRCh38 positions, which All of Us uses).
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
# How the matching works. All of Us names variants chr22:pos:REF:ALT, and
# the HapMap3 map names them by rsID. The two can only be matched on what
# they share: the GRCh38 position and the pair of alleles. Which allele a
# source calls "a1" (or REF) is a convention that differs between sources,
# so we build the same KEY for both, "position:allele:allele" with the two
# alleles in alphabetical order (A/G and G/A both give "pos:A:G"), and
# merge on it.
#
# (This replaces Session 1's make_hm3_lists.py, which read a text list made
# from the map beforehand; reading the map directly saves that step.)
# =============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop("Usage: Rscript match_hm3_to_aou.R HM3_MAP VARIANTS SAMPLES CHROM SAMPLE_MOD OUT_DIR")
}
map_file <- args[1]; variants_file <- args[2]; samples_file <- args[3]
chrom <- sub("^chr", "", args[4]); sample_mod <- as.integer(args[5]); out_dir <- args[6]

# The key: position, then the two alleles in alphabetical order.
# pmin/pmax compare text alphabetically, element by element.
allele_key <- function(pos, x, y) {
  x <- toupper(x); y <- toupper(y)
  paste(pos, pmin(x, y), pmax(x, y), sep = ":")
}

# ---- 1. The HapMap3 variants on this chromosome ----------------------------------
map <- as.data.table(readRDS(map_file))
# Stop if the map has no GRCh38 positions: without this check the merge
# below would silently find no matches.
missing_cols <- setdiff(c("chr", "rsid", "a0", "a1", "pos_hg38"), names(map))
if (length(missing_cols) > 0) {
  stop(map_file, " has no column(s) ", paste(missing_cols, collapse = ", "),
       " (columns: ", paste(names(map), collapse = ", "), ").\n",
       "Use LDpred2's map_hm3.rds (figshare file 36360900), which has pos_hg38.")
}
hm3 <- map[as.character(chr) == chrom & !is.na(pos_hg38)]
# format(..., scientific = FALSE): write 15473564, never 1.5473564e+07.
hm3[, key := allele_key(format(pos_hg38, scientific = FALSE, trim = TRUE), a0, a1)]
cat(sprintf("HapMap3 variants on chr%s with a GRCh38 position: %d\n", chrom, nrow(hm3)))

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
  stop("No matches. Is CHROM right, and does the variant file use GRCh38 positions?")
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
