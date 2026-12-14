#!/usr/bin/env Rscript
# =============================================================================
# match_hm3_to_aou.R -- find the HapMap3 SNPs among one chromosome's All of
# Us variants, and pick the people to keep. Writes three small text files
# for PLINK.
#
# Run by scripts/prep/subset_aou_genotypes.sh, once per chromosome. Usage:
#     Rscript scripts/prep/match_hm3_to_aou.R HM3_MAP VARIANTS SAMPLES CHROM SAMPLE_MOD OUT_DIR
# for example
#     Rscript scripts/prep/match_hm3_to_aou.R map_hm3.rds \
#         acaf.pvar acaf.psam 22 10 prep_work/aou_tmp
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
#   positions.txt  chromosome, position, position (one HapMap3 match per
#                line): the first PLINK pass keeps every record at these
#                positions (--extract bed1) and splits multiallelic records
#   extract.txt  one variant ID per line (chr22:pos:REF:ALT, the IDs PLINK
#                gives the variants with --set-all-var-ids, after splitting)
#                for each match with a HapMap3 variant; PLINK's --extract
#                reads it in the second pass
#   rename.txt   two columns: that ID, then the rsID; PLINK's --update-name
#   keep.txt     one person ID per line (header #IID); PLINK's --keep
#
# How the matching works. All of Us's own variant IDs are chr22:pos:REF
# (v9; no ALT, so not unique where two variants share a position and REF),
# and the HapMap3 map names variants by rsID. Neither ID is used: the two
# are matched on what they share, the GRCh38 position and the pair of
# alleles, read from the CHROM, POS, REF and ALT columns. Which allele a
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
# MULTIALLELIC RECORDS. All of Us writes a position with more than one
# alternate allele as ONE line with the ALT alleles comma-separated, e.g.
# REF G, ALT A,T. With ~400,000 sequenced genomes many common SNPs have
# picked up a second, rare ALT allele, so skipping these lines would lose a
# large share of HapMap3 SNPs (about a third on chromosome 1).
# PLINK splits each such line into one two-allele variant per ALT allele
# (G>A and G>T), and we do the same here, so that both sides agree on the
# variants and on their IDs. strsplit cuts "A,T" at the comma, giving a
# list with one entry per line; rep() repeats each line once per ALT allele,
# and unlist() lays the ALT alleles out alongside.
alts <- strsplit(v$ALT, ",", fixed = TRUE)
v[, n_alt := lengths(alts)]
n_multiallelic <- v[n_alt > 1, .N]
v <- v[rep(seq_len(.N), n_alt)]
v[, ALT := unlist(alts)]
v[, key := allele_key(POS, REF, ALT)]

# ---- 3. Match on the key -------------------------------------------------------------
m <- merge(v, hm3[, .(key, rsid)], by = "key")
# If two All of Us variants match the same rsID, keep only the first: one
# rsID must never name two variants.
m <- m[!duplicated(rsid)]
cat(sprintf("Matched in the All of Us file: %d  (%d of them from multiallelic lines; multiallelic lines in the file: %d)\n",
            nrow(m), m[n_alt > 1, .N], n_multiallelic))
if (nrow(m) == 0) {
  stop("No matches. Is CHROM right, and does the variant file use GRCh38 positions?")
}
# The ID PLINK will give each variant after splitting
# (--set-all-var-ids 'chr@:#:$r:$a': REF and this variant's own ALT).
m[, variant_id := paste0("chr", chrom, ":", POS, ":", REF, ":", ALT)]
writeLines(m$variant_id, file.path(out_dir, "extract.txt"))
# The positions for the first PLINK pass, in the variant file's own
# chromosome naming (chr1 or 1), as "chromosome start end" (--extract bed1:
# 1-based, the end included).
pos <- unique(m[, .(CHROM, POS)])
fwrite(pos[, .(CHROM, POS, POS)], file.path(out_dir, "positions.txt"), sep = "\t", col.names = FALSE)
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
