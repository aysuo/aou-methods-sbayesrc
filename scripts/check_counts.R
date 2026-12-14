#!/usr/bin/env Rscript
# =============================================================================
# check_counts.R -- would printing exact counts reveal a count of 1-20?
#
# Run after the lab steps, in either COUNTS mode (step 7 also runs it):
#     Rscript scripts/check_counts.R
#
# It reads work/count_ledger.tsv, where scripts/counts.R recorded the exact
# value of every count the steps printed, and reports two things:
#
#   1. counts that are themselves 1-20 (the scripts print these as <=20);
#   2. pairs of counts that differ by 1-20. If both numbers in such a pair
#      were printed exactly, a reader could subtract them and get the small
#      count.
#
# How to read the result. No pairs: exact counts are safe for this run.
# Some pairs: look at each one. If the two counts describe the same people
# at two stages (before and after a filter, a group and its total), the
# difference is a real count of people, and you need rounding, or you need
# to leave one of the two numbers out. If the two counts are unrelated (for
# example a count of records and a count of people), the difference is not
# a count of anyone.
#
# It does not check sums of three or more counts. If a count is printed as
# <=20, also check by hand that the exact counts around it (the other
# groups and their total) do not add up to reveal it.
#
# This printout names the counts and says how far apart they are in words,
# not numbers, so it is safe to show. The exact values stay in the ledger.
# =============================================================================
source("scripts/counts.R")

rows <- read_ledger()
if (nrow(rows) == 0) {
  stop("No counts recorded yet (work/count_ledger.tsv). Run the lab steps first.")
}
name <- paste0("[", rows$step, "] ", rows$label)     # "[06 evaluate] analysis N, group eur"

cat(sprintf("Counts recorded: %d   (COUNTS=%s now; the ledger always holds exact values)\n",
            nrow(rows), COUNTS_MODE))
cat(paste0("  ", name, "\n"), sep = "")

small <- rows$count >= 1 & rows$count <= 20
cat("\n1. Counts of 1-20 (printed as <=20 in both modes):\n")
if (!any(small)) cat("  none\n")
cat(paste0("  ", name[small], "\n"), sep = "")

# Several steps print the same number under different names. Group the
# names by their count, so each distinct number is compared once. Counts
# of 0-20 are left out here: they are never printed exactly.
big <- rows$count > 20
distinct <- sort(unique(rows$count[big]))
close_pairs <- list()
for (i in seq_along(distinct)) {
  for (j in seq_along(distinct)) {
    d <- distinct[j] - distinct[i]
    if (j > i && d >= 1 && d <= 20) {
      close_pairs[[length(close_pairs) + 1]] <- c(distinct[j], distinct[i])
    }
  }
}
cat("\n2. Pairs of printed counts that differ by 1-20:\n")
if (length(close_pairs) == 0) cat("  none\n")
for (pair in close_pairs) {
  cat("  the count shared by\n")
  cat(paste0("      ", name[big & rows$count == pair[1]], "\n"), sep = "")
  cat("  is 1-20 more than the count shared by\n")
  cat(paste0("      ", name[big & rows$count == pair[2]], "\n"), sep = "")
}

cat("\n")
if (length(close_pairs) > 0) {
  cat("Result: exact counts would let a reader subtract to a count of 1-20 for the\n")
  cat("pairs above. Keep COUNTS=rounded, or leave one number of each pair out.\n")
} else if (any(small)) {
  cat("Result: no two counts differ by 1-20. A <=20 count exists: check by hand that\n")
  cat("the exact counts around it (other groups, totals) do not add up to reveal it.\n")
} else {
  cat("Result: no count is 1-20 and no two counts differ by 1-20.\n")
  cat("COUNTS=exact is safe for this run (sums of three or more counts not checked).\n")
}

# ---- The gate ------------------------------------------------------------------
# With real data and exact counts, a pair above stops the save in step 7,
# the same way scripts/check_disclosure.R does: the safe outcome is the
# default, and DISCLOSURE_ACK=1 is an explicit decision after review.
if (length(close_pairs) > 0 && COUNTS_MODE == "exact" &&
    Sys.getenv("DATA_MODE") == "aou" && Sys.getenv("DISCLOSURE_ACK") != "1") {
  cat("\nBLOCKED: exact counts that differ by 1-20, in AoU mode. Re-run the steps with\n")
  cat("COUNTS=rounded, or leave one number of each pair out; or, after review, re-run\n")
  cat("with DISCLOSURE_ACK=1.\n")
  quit(status = 1)
}
