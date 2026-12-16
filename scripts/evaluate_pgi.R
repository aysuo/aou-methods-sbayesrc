#!/usr/bin/env Rscript
# =============================================================================
# evaluate_pgi.R -- how well does each PGI predict height, in each
# genetic-ancestry group?
#
# Run by 06_evaluate.sh.
#
# THE MEASURE: INCREMENTAL R-squared. For each group and each PGI, two
# ordinary least squares regressions:
#     lm(height_z ~ age + female + PC1 + ... + PC10)            covariates only
#     lm(height_z ~ pgi_z + age + female + PC1 + ... + PC10)    covariates + PGI
# The difference in R-squared is the share of height variance the PGI
# explains beyond the covariates: the standard way PGI accuracy is reported.
# The PGI is standardized WITHIN each group, so its coefficient reads "SDs
# of height per SD of PGI in this group".
#
# UNCERTAINTY: a 95% bootstrap interval. Resample the group's people with
# replacement BOOT_REPS times, recompute incremental R2 each time, and take
# the 2.5th and 97.5th percentiles. Small groups get wide intervals: that is
# the honest picture, not a bug.
#
# WHO IS IN THE ANALYSIS:
#   * people with a PGI, a height, age, and recorded Male/Female sex at birth
#   * NOT the people on All of Us's relatedness list. Dropping them leaves a
#     set in which no two people are closely related, which OLS assumes.
#   * grouped by All of Us's predicted genetic ancestry (ancestry_pred):
#     afr, amr, eas, eur, mid, sas. These are groupings by genetic
#     similarity to reference panels, not race or ethnicity.
#
# WHAT TO EXPECT: the GWAS and the LD reference are both European-ancestry,
# so accuracy is highest in the eur group and lower elsewhere, lowest in
# afr, where LD patterns differ most from Europeans. SBayesRC vs SBayesR
# shows what the annotations add; the SBayesRC paper reports that the gain
# is proportionally larger outside the GWAS ancestry.
#
# Outputs (aggregate only):
#   results/aou_pgi_evaluation.txt        the table, readable
#   results/aou_incr2_by_ancestry.tsv     the same table, tab-separated
#   results/aou_incr2_by_ancestry.png     bar chart with 95% intervals
#
# Counts go through count_text() (scripts/counts.R), as in Session 1.
# =============================================================================
suppressPackageStartupMessages(library(data.table))
source("scripts/counts.R")
start_step("06 evaluate")

MIN_GROUP_N <- as.integer(Sys.getenv("MIN_GROUP_N", "1000"))
BOOT_REPS <- as.integer(Sys.getenv("BOOT_REPS", "100"))
N_PCS <- as.integer(Sys.getenv("N_PCS", "10"))
set.seed(as.integer(Sys.getenv("SEED", "2026")))
GROUP_NAMES <- c(afr = "African", amr = "Admixed American", eas = "East Asian",
                 eur = "European", mid = "Middle Eastern", sas = "South Asian",
                 other = "smaller groups, pooled", all = "everyone")

# ---- Read the inputs ------------------------------------------------------------
# PGI scores: PLINK names each weight set's per-person sum <run>_SUM.
scores <- fread("work/aou_pgi.sscore", colClasses = list(character = 1))
setnames(scores, sub("^#", "", names(scores)))                 # "#IID" -> "IID"
score_cols <- setdiff(grep("_SUM$", names(scores), value = TRUE), "NAMED_ALLELE_DOSAGE_SUM")
score_names <- sub("_SUM$", "", score_cols)
scores <- scores[, c("IID", score_cols), with = FALSE]
setnames(scores, c("person_id", score_names))

pheno <- fread("work/aou_pheno.tsv", colClasses = list(character = "person_id"))
meta_lines <- readLines("work/pheno_meta.txt")
meta <- setNames(sub("^[^=]*=", "", meta_lines), sub("=.*$", "", meta_lines))
label <- meta[["label"]]

# The two All of Us files, at the paths config.sh gives (ANC_FILE, REL_FILE).
anc <- fread(Sys.getenv("ANC_FILE"), colClasses = "character")
id_col <- if ("research_id" %in% names(anc)) "research_id" else names(anc)[1]
anc <- anc[get(id_col) %in% scores$person_id]                   # only the people we scored
# The PCs are ONE bracketed text string per person: "[-0.01, 0.02, ...]".
# Remove the brackets, split at the commas, keep the first N_PCS numbers.
pc_text <- strsplit(gsub("\\[|\\]", "", anc$pca_features), ",")
anc <- data.table(person_id = anc[[id_col]], group = anc$ancestry_pred)
for (k in seq_len(N_PCS)) {
  # vapply(..., "[", "", k) takes the k-th piece of each person's list.
  anc[, paste0("PC", k) := as.numeric(vapply(pc_text, "[", "", k))]
}

# The relatedness list: one person ID per line, after a header line.
rel_lines <- readLines(Sys.getenv("REL_FILE"))
related <- sub("\t.*$", "", rel_lines)
related <- related[grepl("^[0-9]+$", related)]

# ---- Assemble the analysis rows -------------------------------------------------
d <- merge(merge(scores, pheno, by = "person_id"), anc, by = "person_id")
n_related <- sum(d$person_id %in% related)
d <- d[!person_id %in% related]
complete <- !is.na(d$value_z) & !is.na(d$age) & d$sex %in% c("Male", "Female")
n_incomplete <- sum(!complete)
d <- d[complete]
d[, female := as.integer(sex == "Female")]

# ---- Groups: big enough to report on their own, or pooled ------------------------
sizes <- table(d$group)
small <- names(sizes)[sizes < MIN_GROUP_N]
n_small <- sum(sizes[small])
note_excluded <- NULL
if (n_small >= 1 && n_small <= 20) {
  # A pooled group of 1-20 people cannot be shown, and could be worked out
  # by subtracting the other groups from "everyone". So those people are
  # left out of EVERY row, including "everyone".
  d <- d[!group %in% small]
  note_excluded <- paste("People in the smallest groups (pooled count 1-20) are left out of every",
                         "row, so that no count of 1-20 can be derived by subtraction.")
}
d[, report_group := ifelse(group %in% small, "other", group)]
groups <- c("all", sort(setdiff(unique(d$report_group), "other")),
            if ("other" %in% d$report_group) "other")

# ---- The regressions ------------------------------------------------------------
covariates <- c("age", "female", if (N_PCS > 0) paste0("PC", seq_len(N_PCS)))

# R-squared of y on the columns of X plus an intercept. lm.fit is the
# engine inside lm(), without the formula handling: much faster, which
# matters when it runs thousands of times for the bootstrap.
r2 <- function(y, X) {
  fit <- lm.fit(cbind(1, X), y)
  1 - sum(fit$residuals^2) / sum((y - mean(y))^2)
}

results <- list()
for (g in groups) {
  sub <- if (g == "all") d else d[report_group == g]
  n <- nrow(sub)
  if (n < MIN_GROUP_N) {
    for (s in score_names) results[[length(results) + 1]] <- list(group = g, n = n, pgi = s, est = NA)
    next
  }
  # One set of bootstrap resamples per group, shared by every PGI, so the
  # PGIs are compared on the same resampled people.
  draws <- replicate(BOOT_REPS, sample.int(n, n, replace = TRUE), simplify = FALSE)
  y <- sub$value_z
  C <- as.matrix(sub[, ..covariates])
  for (s in score_names) {
    sub[, pgi_z := (get(s) - mean(get(s))) / sd(get(s))]      # standardize within the group
    # The two models, written as formulas, as on the slide:
    f_cov <- reformulate(covariates, response = "value_z")
    f_full <- reformulate(c("pgi_z", covariates), response = "value_z")
    fit_full <- lm(f_full, data = sub)
    est <- summary(fit_full)$r.squared - summary(lm(f_cov, data = sub))$r.squared
    beta <- coef(fit_full)[["pgi_z"]]
    # The bootstrap: the same two fits on each resample.
    boot <- vapply(draws, function(i) {
      z <- sub$pgi_z[i]; z <- (z - mean(z)) / sd(z)
      r2(y[i], cbind(z, C[i, , drop = FALSE])) - r2(y[i], C[i, , drop = FALSE])
    }, numeric(1))
    ci <- quantile(boot, c(0.025, 0.975), names = FALSE)
    results[[length(results) + 1]] <- list(group = g, n = n, pgi = s, est = est,
                                           lo = ci[1], hi = ci[2], beta = beta)
  }
}

# ---- Report ---------------------------------------------------------------------
eur <- list()
for (r in results) if (r$group == "eur" && !is.na(r$est)) eur[[r$pgi]] <- r$est
head_line <- sprintf("%-30s%9s  %-16s%9s%18s%8s%8s", "group", "N", "PGI", "incr. R2",
                     "95% interval", "beta", "vs eur")
pc_text_model <- if (N_PCS > 0) sprintf(" + PC1-PC%d", N_PCS) else " (no PCs)"
out <- c(sprintf("PGI accuracy: %s (z) ~ PGI_z + age + female%s, unrelated people", label, pc_text_model),
         sprintf("Dropped: on the relatedness list %s; missing height/age or sex not M/F %s",
                 count_text(n_related, "dropped: related"),
                 count_text(n_incomplete, "dropped: incomplete")),
         "", head_line, strrep("-", nchar(head_line)))
tsv <- "group\tN\tpgi\tincremental_R2\tci_low\tci_high\tbeta_PGI_z\trelative_to_eur"
for (r in results) {
  n_text <- count_text(r$n, paste("analysis N, group", r$group))
  # In the .tsv an exact count is written as plain digits (no commas), so
  # that step 07's disclosure check can read and test it.
  n_cell <- if (grepl("^[0-9,]+$", n_text)) as.character(r$n) else n_text
  gname <- sprintf("%s (%s)", r$group, GROUP_NAMES[[r$group]])
  if (is.na(r$est)) {
    out <- c(out, sprintf("%-30s%9s  %-16s%43s", gname, n_text, r$pgi, "too few people to estimate"))
    tsv <- c(tsv, paste(r$group, n_cell, r$pgi, "", "", "", "", "", sep = "\t"))
    next
  }
  rel <- if (!is.null(eur[[r$pgi]]) && eur[[r$pgi]] > 0) sprintf("%.2f", r$est / eur[[r$pgi]]) else ""
  out <- c(out, sprintf("%-30s%9s  %-16s%9.4f   [%.4f, %.4f]%8.3f%8s", gname, n_text, r$pgi,
                        r$est, r$lo, r$hi, r$beta, rel))
  tsv <- c(tsv, paste(r$group, n_cell, r$pgi, sprintf("%.5f", r$est), sprintf("%.5f", r$lo),
                      sprintf("%.5f", r$hi), sprintf("%.4f", r$beta), rel, sep = "\t"))
}
out <- c(out, "",
         "incr. R2: share of height variance explained by the PGI beyond the covariates.",
         "vs eur: incremental R2 relative to the eur group (1.00 = as accurate as in eur).",
         sprintf("95%% interval: bootstrap, %d resamples. beta: SD of height per SD of PGI.", BOOT_REPS),
         "Association in a sample of unrelated people: not a causal effect, and not a",
         "within-family estimate.")
if (!is.null(note_excluded)) out <- c(out, "", note_excluded)
if (meta[["id"]] != "height") {
  out <- c(out, "", paste0("NOTE: the weights are for HEIGHT and the outcome is ", label,
                           ": a cross-trait check."))
}
writeLines(out, "results/aou_pgi_evaluation.txt")
writeLines(tsv, "results/aou_incr2_by_ancestry.tsv")
cat(out, sep = "\n")

# ---- The figure: grouped bars with 95% intervals ---------------------------------
# One bar per PGI within each group. Colors follow the PGI (the same PGI is
# the same color in every group); a legend names them; the exact numbers
# are in the .txt/.tsv tables beside the figure.
COLORS <- c(sbayesrc_full = "#257de0", sbayesr_full = "#f47230", sbayesrc_short = "#00b894")
LABELS <- c(sbayesrc_full = "SBayesRC (full chain)", sbayesr_full = "SBayesR, no annotations (full chain)",
            sbayesrc_short = "SBayesRC (your short chain)")
shown <- groups[vapply(groups, function(g) any(vapply(results, function(r)
  r$group == g && !is.na(r$est), logical(1))), logical(1))]
# A matrix: one row per PGI, one column per group, for barplot(beside = TRUE).
get_val <- function(field) {
  m <- matrix(NA_real_, length(score_names), length(shown), dimnames = list(score_names, shown))
  for (r in results) if (r$group %in% shown) m[r$pgi, r$group] <- r[[field]]
  m
}
est <- get_val("est"); lo <- get_val("lo"); hi <- get_val("hi")
png("results/aou_incr2_by_ancestry.png", width = 1200, height = 630, res = 150)
par(mar = c(4.5, 4.5, 2.5, 1), family = "sans", col.axis = "#666666", fg = "#999999")
x <- barplot(est, beside = TRUE, col = COLORS[score_names], border = "white",
             ylim = c(0, max(hi, na.rm = TRUE) * 1.45), las = 1, ylab = "Incremental R-squared",
             names.arg = rep("", length(shown)), col.lab = "#191919")
# The group labels, drawn one by one: barplot leaves out any label that would
# touch its neighbour, which can drop eas and sas. Long names go on two lines.
mtext(shown, side = 1, at = colMeans(x), line = 0.4, cex = 0.75, col = "#666666")
mtext(sub(" ", "\n", GROUP_NAMES[shown]), side = 1, at = colMeans(x), line = 1.15,
      padj = 1, cex = 0.7, col = "#666666")
abline(h = pretty(c(0, max(hi, na.rm = TRUE))), col = "#e6e6e6", lwd = 0.8)
barplot(est, beside = TRUE, col = COLORS[score_names], border = "white", add = TRUE,
        axes = FALSE, names.arg = rep("", length(shown)))           # redraw bars over the grid
arrows(x, lo, x, hi, angle = 90, code = 3, length = 0.03, col = "#191919", lwd = 1)
title(main = sprintf("%s: PGI accuracy by genetic-ancestry group (unrelated people)", label),
      adj = 0, cex.main = 0.9, font.main = 1, col.main = "#191919")
# The legend sits in the empty space at the top left (ylim leaves room).
legend("topleft", legend = LABELS[score_names], fill = COLORS[score_names], border = "white",
       bty = "n", cex = 0.7, text.col = "#191919")
invisible(dev.off())
cat("\nWrote results/aou_pgi_evaluation.txt, results/aou_incr2_by_ancestry.tsv and .png\n")
cat("Next: bash scripts/07_save_run.sh\n")
