#!/usr/bin/env Rscript
# =============================================================================
# format_sumstats.R -- convert GWAS summary statistics to GCTB's .ma format,
# then QC them the way the SBayesRC authors do.
#
# Run by 02_format_sumstats.sh. Usage:
#     Rscript scripts/format_sumstats.R SUMSTATS.gz LD_SNP_INFO OUT.ma REPORT.txt
#
# TWO PARTS.
#
# Part A, FORMAT: find the eight columns GCTB needs (by name, from a list of
# common spellings, COLUMN_NAMES below), and drop rsIDs that appear more
# than once (the authors' QC stops with an error on those, so they must go
# first). If your file uses a column name not listed, add it to the list;
# the error message prints the names the file has.
#
# Part B, QC: the same checks, in the same order, with the same default
# thresholds, as tidy() in the SBayesRC authors' R package (function tidy
# in R/tidy_ma.R, github.com/zhilizheng/SBayesRC; Zheng et al. 2024):
#   1. valid rows: N, b, se, freq are numbers, and 0 <= p <= 1
#   2. SNPs in the LD reference
#   3. alleles: the same two alleles as the LD reference, either way round
#   4. allele frequency within FREQ_THRESH (0.2) of the LD reference's
#   5. sample size within mean +/- N_SD_RANGE (3) SD of all SNPs' N
#   6. "rate2pq": each SNP's b, se, N and freq imply a phenotypic variance;
#      keep SNPs whose implied value is within RATE2PQ (50%) of the median
#      across SNPs. A SNP whose numbers do not fit together (a wrong N, a
#      wrong frequency, a mis-scaled SE) fails this.
# The thresholds come from scripts/analysis_settings.sh.
#
# Every row removed is counted under the check that removed it. A QC table
# like the one this prints belongs in the methods section of any PGI paper:
# it is how a reader knows what went into the score.
#
# These are SNP counts, not participant counts, so the disclosure rules do
# not apply to them.
# =============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: Rscript format_sumstats.R SUMSTATS LD_SNP_INFO OUT.ma REPORT.txt")
sumstats_file <- args[1]; snp_info_file <- args[2]; out_file <- args[3]; report_file <- args[4]
FREQ_THRESH <- as.numeric(Sys.getenv("FREQ_THRESH", "0.2"))
N_SD_RANGE <- as.numeric(Sys.getenv("N_SD_RANGE", "3"))
RATE2PQ <- as.numeric(Sys.getenv("RATE2PQ", "0.5"))

# What each .ma column is called in common summary-statistics layouts.
# The first spelling found in the file's header is used.
COLUMN_NAMES <- list(
  SNP  = c("RSID", "SNP", "rsid", "MarkerName", "ID"),
  A1   = c("EFFECT_ALLELE", "A1", "effect_allele", "ALT", "Allele1"),
  A2   = c("OTHER_ALLELE", "A2", "other_allele", "REF", "Allele2"),
  freq = c("EFFECT_ALLELE_FREQ", "freq", "EAF", "FRQ", "A1FREQ", "Freq1"),
  b    = c("BETA", "b", "beta", "Effect"),
  se   = c("SE", "se", "StdErr"),
  p    = c("P", "p", "PVAL", "P-value", "pval"),
  N    = c("N", "n", "NMISS", "TotalSampleSize")
)

# For each wanted column, the first spelling present in the file's header;
# the table comes back with exactly the wanted columns, renamed.
pick_columns <- function(dt, names_list, what) {
  chosen <- character()
  for (key in names(names_list)) {
    found <- intersect(names_list[[key]], names(dt))
    if (length(found) == 0) {
      stop(what, ": no column for ", key, " (tried ", paste(names_list[[key]], collapse = ", "),
           ").\nThe file has: ", paste(names(dt), collapse = ", "))
    }
    chosen[key] <- found[1]
  }
  out <- dt[, chosen, with = FALSE]
  setnames(out, names(chosen))
  out
}

removed <- list()          # check name -> number of SNPs it removed

# =============================================================================
# Part A: FORMAT
# =============================================================================
# fread(cmd = "zcat ...") reads a .gz file through zcat, without extra
# packages. Everything is read as text first, then the number columns are
# converted: anything unreadable ("NA", ".", junk) becomes NA, which check
# 1 below then removes and counts.
reader <- if (grepl("\\.gz$", sumstats_file)) list(cmd = paste("zcat", shQuote(sumstats_file))) else list(file = sumstats_file)
ss <- pick_columns(do.call(fread, c(reader, list(colClasses = "character"))),
                   COLUMN_NAMES, sumstats_file)
n_in <- nrow(ss)
for (col in c("freq", "b", "se", "p", "N")) {
  set(ss, j = col, value = suppressWarnings(as.numeric(ss[[col]])))
}
ss[, A1 := toupper(A1)]
ss[, A2 := toupper(A2)]

# Duplicated rsIDs, every copy dropped: two rows for one rsID cannot both be
# right, and we cannot tell which is. (tidy() would stop with an error.)
dup <- ss$SNP %in% ss$SNP[duplicated(ss$SNP)]
removed[["format: rsID appears more than once"]] <- sum(dup)
ss <- ss[!dup]

# =============================================================================
# Part B: QC, as in the SBayesRC authors' tidy()
# =============================================================================
ref <- pick_columns(fread(snp_info_file),
                    list(SNP = c("ID", "SNP", "Name"), A1 = "A1", A2 = "A2",
                         freq = c("A1Freq", "freq", "A1Frq")), "snp.info")
setnames(ref, c("SNP", "ref_A1", "ref_A2", "ref_freq"))
cat(sprintf("SNPs in the LD reference: %s\n", format(nrow(ref), big.mark = ",")))

# ---- 1. Valid rows -----------------------------------------------------------------
valid <- is.finite(ss$N) & is.finite(ss$b) & is.finite(ss$se) & is.finite(ss$freq) &
         !is.na(ss$p) & ss$p >= 0 & ss$p <= 1
removed[["1. not a valid row (missing number, or p outside 0-1)"]] <- sum(!valid)
ss <- ss[valid]

# ---- 2. In the LD reference ----------------------------------------------------------
# merge() keeps only SNPs present in both tables.
before <- nrow(ss)
ss <- merge(ss, ref, by = "SNP")
removed[["2. not in the LD reference"]] <- before - nrow(ss)

# ---- 3. Same alleles as the LD reference, either way round ----------------------------
same <- ss$A1 == ss$ref_A1 & ss$A2 == ss$ref_A2
swapped <- ss$A1 == ss$ref_A2 & ss$A2 == ss$ref_A1
removed[["3. alleles differ from the LD reference"]] <- sum(!same & !swapped)
ss <- ss[same | swapped]

# ---- 4. Allele frequency close to the LD reference's ----------------------------------
# Both frequencies must refer to the SAME allele: if the GWAS effect allele
# is the reference's A2, compare with 1 - (the reference's A1 frequency).
# This catches strand flips at A/T and C/G SNPs, where the allele letters
# look right but the frequency comes out near 1 - f instead of f.
ref_freq_of_a1 <- ifelse(ss$A1 == ss$ref_A1, ss$ref_freq, 1 - ss$ref_freq)
off <- abs(ref_freq_of_a1 - ss$freq) > FREQ_THRESH
removed[[paste("4. allele frequency differs from the LD reference by >", FREQ_THRESH)]] <- sum(off)
ss <- ss[!off]

# ---- 5. Sample size within mean +/- N_SD_RANGE SD -------------------------------------
# In a meta-analysis some SNPs were measured in only some cohorts.
# SBayesRC fits all SNPs jointly and is sensitive to SNPs whose N differs
# a lot from the rest.
mean_n <- mean(ss$N); sd_n <- sd(ss$N)
out_n <- ss$N < mean_n - N_SD_RANGE * sd_n | ss$N > mean_n + N_SD_RANGE * sd_n
removed[[sprintf("5. N outside mean +/- %g SD (%s +/- %s)", N_SD_RANGE,
                 format(round(mean_n), big.mark = ","), format(round(N_SD_RANGE * sd_n), big.mark = ","))]] <- sum(out_n)
ss <- ss[!out_n]

# ---- 6. rate2pq: do b, se, N and freq fit together? ------------------------------------
# For a standardized-ish trait, a SNP's summary statistics imply the
# phenotypic variance:  var_y ~ 2 f (1 - f) (N se^2 + b^2).
# Take the median of that over all SNPs as the best estimate of var_y, and
# for each SNP the ratio  sqrt(2 f (1 - f) (N se^2 + b^2) / var_y).
# It should be close to 1; SNPs outside 1 +/- RATE2PQ are dropped.
implied_var <- 2 * ss$freq * (1 - ss$freq) * (ss$N * ss$se^2 + ss$b^2)
var_y <- median(implied_var)
ratio <- sqrt(implied_var / var_y)
misfit <- is.na(ratio) | !(ratio > 1 - RATE2PQ & ratio < 1 + RATE2PQ)   # NA: an impossible frequency
removed[[sprintf("6. rate2pq: implied variance off by more than %g%% (var_y = %.3g)",
                 100 * RATE2PQ, var_y)]] <- sum(misfit)
ss <- ss[!misfit]

# ---- Write the .ma file -------------------------------------------------------------------
# sprintf("%.6g"): 6 significant digits.
out <- ss[, .(SNP, A1, A2, freq = sprintf("%.6g", freq), b = sprintf("%.6g", b),
              se = sprintf("%.6g", se), p = sprintf("%.6g", p), N = sprintf("%.0f", N))]
fwrite(out, out_file, sep = "\t")

# ---- The QC table ----------------------------------------------------------------------
row <- function(label, n) sprintf("%-74s%12s", label, format(n, big.mark = ","))
coverage <- nrow(out) / nrow(ref)
lines <- c(paste("Summary statistics QC:", basename(sumstats_file)),
           "(checks 1-6 as in SBayesRC's tidy(), with its default thresholds)", "",
           row("rows in the file", n_in))
for (label in names(removed)) lines <- c(lines, row(paste("removed:", label), removed[[label]]))
lines <- c(lines, row(paste("SNPs written to", out_file), nrow(out)), "",
           sprintf("Median N after QC: %s", format(round(median(ss$N)), big.mark = ",")),
           sprintf("Share of LD-reference SNPs present: %.1f%%.", 100 * coverage),
           "Step 03 IMPUTES summary statistics for the rest from LD with their",
           "neighbours (gctb --impute-summary), so that SBayesRC sees every SNP in the",
           "reference. The SBayesRC authors advise building your own LD reference",
           "if more than 30% of its SNPs are missing after QC.")
if (coverage < 0.7) lines <- c(lines, "WARNING: more than 30% of LD-reference SNPs missing after QC; the SBayesRC results may be unreliable.")
writeLines(lines, report_file)
cat(lines, sep = "\n")
