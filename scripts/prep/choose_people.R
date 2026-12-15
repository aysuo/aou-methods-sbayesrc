#!/usr/bin/env Rscript
# =============================================================================
# choose_people.R -- choose the people for the workshop's genotype file: up
# to N unrelated people from each genetic-ancestry group.
#
# Run by scripts/prep/make_genome_subset.sh, once, so that every chromosome
# keeps the same people. Usage:
#     Rscript scripts/prep/choose_people.R SAMPLES ANCESTRY RELATED N GROUPS SEED OUT
#
#   SAMPLES   All of Us's sample file for one chromosome (.psam or .fam)
#   ANCESTRY  ancestry_preds.tsv
#   RELATED   relatedness_flagged_samples.tsv
#   N         people per group (a smaller group keeps everyone)
#   GROUPS    the ancestry_pred groups to keep, comma-separated
#   SEED      random seed, so the same people are chosen every time
#   OUT       the keep list for PLINK's --keep (one ID per line)
#
# Only people not on the relatedness list are chosen: step 06 drops the
# others anyway.
# =============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) {
  stop("Usage: Rscript choose_people.R SAMPLES ANCESTRY RELATED N GROUPS SEED OUT")
}
samples_file <- args[1]; anc_file <- args[2]; rel_file <- args[3]
n_per_group <- as.integer(args[4]); groups <- strsplit(args[5], ",")[[1]]
seed <- as.integer(args[6]); out_file <- args[7]

# Everyone in the genotype callset
if (grepl("\\.fam$", samples_file)) {
  ids <- fread(samples_file, header = FALSE, colClasses = "character")[[2]]   # IID: column 2
} else {
  s <- fread(samples_file, skip = "#", colClasses = "character")             # header: #FID IID or #IID
  setnames(s, sub("^#", "", names(s)))
  ids <- s$IID
}

# Their ancestry group, without the related people
anc <- fread(anc_file, colClasses = "character", select = c("research_id", "ancestry_pred"))
anc <- anc[research_id %in% ids]
related <- sub("\t.*$", "", readLines(rel_file))
related <- related[grepl("^[0-9]+$", related)]
anc <- anc[!research_id %in% related]

# Up to N per group, at random. (A count of 1-20 is shown as "1-20".)
show <- function(n) if (n >= 1 && n <= 20) "1-20" else format(n, big.mark = ",")
set.seed(seed)
keep <- character(0)
cat("Unrelated people per ancestry group: available -> kept\n")
for (g in groups) {
  pool <- sort(anc[ancestry_pred == g, research_id])
  chosen <- if (length(pool) > n_per_group) sample(pool, n_per_group) else pool
  keep <- c(keep, chosen)
  cat(sprintf("  %-5s %9s -> %6s\n", g, show(length(pool)), show(length(chosen))))
}
writeLines(c("#IID", sort(keep)), out_file)
cat(sprintf("Wrote %s: %s people.\n", out_file, format(length(keep), big.mark = ",")))
