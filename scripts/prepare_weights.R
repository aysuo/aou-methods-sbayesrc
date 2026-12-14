#!/usr/bin/env Rscript
# =============================================================================
# prepare_weights.R -- look at the SBayesRC output, then line up the weight
# sets for scoring.
#
# Run by 05_score_pgi.sh. Reads up to three GCTB runs:
#   sbayesrc_full    $INPUTS/weights_full/height_sbrc_full.*    (instructor; 3000 iterations)
#   sbayesr_full     $INPUTS/weights_full/height_sbr_full.*     (instructor; no annotations)
#   sbayesrc_short   work/height_sbrc_short.*                    (yours; short chain)
# ($INPUTS is the workshop bucket's folder, from config.sh.)
# and writes
#   results/weights_summary.txt   what each run estimated, and how alike they are
#   work/weights_merged.tsv       one row per SNP: SNP, A1, then one weight
#                                 column per run (0 where a run has no weight)
#
# WHAT IS IN A .snpRes FILE. One row per SNP. The columns used here:
#   Name      the SNP's rsID
#   A1        the allele the effect refers to (the "effect allele")
#   A1Effect  the JOINT effect of one more copy of A1: the PGI weight
#   PIP       posterior inclusion probability: the share of MCMC draws in
#             which this SNP had a non-zero effect
# Columns are found by name, so a GCTB version that reorders them still works.
#
# WHAT IS IN A .parRes FILE. One row per model parameter, with its posterior
# mean and SD. hsq is the SNP heritability: the share of height variance the
# SNPs explain jointly, as estimated from the summary statistics.
#
# HOW TO READ THE COMPARISON. If your short chain had converged, its weights
# would correlate almost perfectly with the full chain's. They will not: 200
# kept draws are too few for SNPs whose effect is small and uncertain. Step
# 06 shows how much that costs in prediction. SBayesRC vs SBayesR is the
# contribution of the annotations.
#
# These are SNP counts and model estimates, not participant data.
# =============================================================================
suppressPackageStartupMessages(library(data.table))

full <- file.path(Sys.getenv("INPUTS"), "weights_full")
RUNS <- c(sbayesrc_full  = file.path(full, "height_sbrc_full"),
          sbayesr_full   = file.path(full, "height_sbr_full"),
          sbayesrc_short = "work/height_sbrc_short")

# The first of several possible column names that the table has.
first_present <- function(dt, spellings, path) {
  found <- intersect(spellings, names(dt))
  if (length(found) == 0) stop(path, ": none of ", paste(spellings, collapse = ", "),
                               " among the columns ", paste(names(dt), collapse = ", "))
  found[1]
}

# A .snpRes file as a table with columns SNP, A1, A2, effect, PIP.
read_snpres <- function(path) {
  dt <- fread(path)
  pip_col <- intersect(c("PIP", "PEP"), names(dt))
  data.table(SNP = dt[[first_present(dt, c("Name", "SNP", "ID"), path)]],
             A1 = dt[["A1"]], A2 = dt[["A2"]],
             effect = dt[[first_present(dt, c("A1Effect", "BETA", "Effect", "b"), path)]],
             PIP = if (length(pip_col)) dt[[pip_col[1]]] else NA_real_)
}

# A .parRes file as a named list: parameter -> c(mean, sd), for every row
# that has a name followed by two numbers (the header line is skipped).
read_parres <- function(path) {
  pars <- list()
  if (!file.exists(path)) return(pars)
  for (line in readLines(path)) {
    f <- strsplit(trimws(line), "[[:space:]]+")[[1]]
    if (length(f) >= 3) {
      nums <- suppressWarnings(as.numeric(f[2:3]))
      if (!anyNA(nums)) pars[[f[1]]] <- nums
    }
  }
  pars
}

# ---- Read whichever runs exist ---------------------------------------------------
weights <- list(); pars <- list()
for (name in names(RUNS)) {
  prefix <- RUNS[[name]]
  if (file.exists(paste0(prefix, ".snpRes"))) {
    weights[[name]] <- read_snpres(paste0(prefix, ".snpRes"))
    pars[[name]] <- read_parres(paste0(prefix, ".parRes"))
  } else if (name == "sbayesrc_short") {
    cat("Your short SBayesRC run has not finished yet; scoring the two instructor runs.\n")
    cat("  (bash scripts/03_run_sbayesrc.sh status, then re-run this step when it is done)\n")
  } else {
    stop("Missing ", prefix, ".snpRes. Run: bash scripts/01_check_inputs.sh")
  }
}
names_run <- names(weights)

# ---- What each run estimated --------------------------------------------------------
out <- c("SBayesRC output: what each run estimated", "",
         sprintf("%-16s%10s%18s%12s%12s", "run", "SNPs", "hsq (SD)", "PIP > 0.9", "sum of PIP"))
for (name in names_run) {
  w <- weights[[name]]
  hsq <- pars[[name]][["hsq"]]
  hsq_text <- if (is.null(hsq)) "n/a" else sprintf("%.3f (%.3f)", hsq[1], hsq[2])
  has_pip <- !all(is.na(w$PIP))
  out <- c(out, sprintf("%-16s%10s%18s%12s%12s", name, format(nrow(w), big.mark = ","), hsq_text,
                        if (has_pip) sum(w$PIP > 0.9) else "n/a",
                        if (has_pip) format(round(sum(w$PIP)), big.mark = ",") else "n/a"))
}
out <- c(out, "",
         "hsq: SNP heritability. PIP > 0.9: SNPs the model is fairly sure have an effect.",
         "Sum of PIP: roughly, how many SNPs the model thinks carry an effect.", "")

# ---- Align every run's effects to one allele per SNP --------------------------------
# The first run's A1 is the reference. If another run's A1 is that run's A2
# (alleles swapped), its effect is multiplied by -1. A SNP whose alleles
# match neither way is dropped from that run.
reference <- rbindlist(lapply(weights, function(w) w[, .(SNP, A1, A2)]))
reference <- reference[!duplicated(SNP)]                 # first run that has the SNP wins
merged <- copy(reference)
for (name in names_run) {
  w <- merge(reference, weights[[name]], by = "SNP", suffixes = c("", ".run"))
  w[, aligned := fifelse(A1.run == A1 & A2.run == A2, effect,
                 fifelse(A1.run == A2 & A2.run == A1, -effect, NA_real_))]
  merged <- merge(merged, w[, .(SNP, aligned)], by = "SNP", all.x = TRUE)
  setnames(merged, "aligned", name)
}

# ---- How alike are the weights? -------------------------------------------------------
out <- c(out, "Correlation of the weights between runs (shared SNPs):")
for (i in seq_along(names_run)) for (j in seq_along(names_run)) {
  if (j <= i) next
  a <- merged[[names_run[i]]]; b <- merged[[names_run[j]]]
  ok <- !is.na(a) & !is.na(b)
  out <- c(out, sprintf("  %-16s vs %-16s r = %.3f   (%s SNPs)", names_run[i], names_run[j],
                        cor(a[ok], b[ok]), format(sum(ok), big.mark = ",")))
}

# ---- Which annotations mattered (instructor's full run) ---------------------------------
# GCTB writes per-annotation results to files next to .snpRes; the exact
# file names and columns differ between versions, so this looks for any
# file with "nrich" in its name and shows its top rows by the Mean column.
for (path in sort(Sys.glob(file.path(full, "height_sbrc_full*nrich*")))) {
  enrich <- tryCatch(fread(path), error = function(e) NULL)
  if (is.null(enrich) || !"Mean" %in% names(enrich)) next
  enrich <- enrich[order(-Mean)]
  shown <- capture.output(print(head(enrich, 10), row.names = FALSE))
  out <- c(out, "", paste0("Top 10 rows of ", basename(path),
                           ", by Mean (heritability enrichment per SNP; 1 = no enrichment):"),
           paste0("  ", shown))
  break
}

writeLines(out, "results/weights_summary.txt")
cat(out, sep = "\n")

# ---- One merged weight file for PLINK -----------------------------------------------------
# A SNP missing from a run gets weight 0 in that column (it adds nothing to
# that score).
for (name in names_run) set(merged, i = which(is.na(merged[[name]])), j = name, value = 0)
for (name in names_run) set(merged, j = name, value = sprintf("%.6g", merged[[name]]))
fwrite(merged[, c("SNP", "A1", names_run), with = FALSE], "work/weights_merged.tsv", sep = "\t")
cat(sprintf("\nWrote work/weights_merged.tsv: %s SNPs, columns %s\n",
            format(nrow(merged), big.mark = ","), paste(names_run, collapse = ", ")))
