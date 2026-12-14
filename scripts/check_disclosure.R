#!/usr/bin/env Rscript
# =============================================================================
# check_disclosure.R -- a check on results/ against the All of Us Data and
# Statistics Dissemination Policy, run before anything is saved or downloaded.
#
# The policy prohibits disseminating any participant count of 1 to 20 (0 is
# permitted), including counts that can be DERIVED from other reported
# numbers (for example, two rows of a sample-count table whose difference
# is between 1 and 20). This script:
#
#   A. finds participant-level files (any file with a person-ID column).
#      results/ is for aggregate outputs only, so such a file in results/
#      is itself a finding: it belongs in work/ and must never be
#      downloaded;
#   B. flags participant-count cells of 1-20 in small summary tables;
#   C. flags pairs of counts in the same column whose difference is 1-20.
#
# It complements manual review; it does not replace it. Free text,
# figures, and percentages that imply small counts still need a human
# reader.
#
# Exit code: nonzero (which stops the save under set -e) only when
# DATA_MODE=aou, a finding exists, and DISCLOSURE_ACK=1 is not set.
#
# Run:  Rscript scripts/check_disclosure.R results
# The report is printed and written to results/disclosure_report.txt.
# (Session 1's scripts/check_disclosure.py, translated to R.)
# =============================================================================

# The folder to check: the first command-line argument, or results/.
args <- commandArgs(trailingOnly = TRUE)
RESULTS <- if (length(args) > 0) args[1] else "results"

# Regular expressions (patterns for matching text); ignore.case below.
#   ID_COLS     a column name that means "one row per person": FID, IID,
#               person_id, research_id (an optional # in front, as PLINK writes)
#   COUNT_COLS  a column name that suggests a participant count
ID_COLS <- "^#?(F?IID|person_id|research_id)$"
COUNT_COLS <- "sample|person|participant|obs|^n$|^count"
MAX_TABLE_ROWS <- 51     # bigger files are per-variant tables, not small summary tables

participant_level <- character()   # names of person-level files found
findings <- character()            # a sentence for each problem

for (path in sort(list.files(RESULTS, full.names = TRUE))) {
  fname <- basename(path)
  if (dir.exists(path) || grepl("\\.(pgen|log|png|pdf)$", fname)) next
  if (fname == "disclosure_report.txt") next
  text <- readLines(path, warn = FALSE)
  text <- text[nzchar(trimws(text))]                   # drop blank lines
  if (length(text) == 0) next
  # Split each line on tabs if it has any, otherwise on runs of spaces.
  lines <- lapply(text, function(line) {
    if (grepl("\t", line)) strsplit(line, "\t")[[1]] else strsplit(trimws(line), " +")[[1]]
  })
  header_raw <- lines[[1]]
  header <- sub("^#", "", header_raw)

  # A. a person-ID column in the header means a person-level file.
  if (any(grepl(ID_COLS, header_raw, ignore.case = TRUE))) {
    participant_level <- c(participant_level, fname)
    findings <- c(findings, paste0(fname, ": participant-level file in results/ (move it to work/)"))
    next
  }

  # B and C only apply to small tables with count-like columns.
  if (length(lines) > MAX_TABLE_ROWS) next
  for (j in seq_along(header)) {
    if (!grepl(COUNT_COLS, header[j], ignore.case = TRUE)) next
    # Every whole-number cell in this column: its row number and value.
    row_no <- integer(); value <- numeric()
    for (i in seq_along(lines)[-1]) {
      cell <- if (length(lines[[i]]) >= j) lines[[i]][j] else ""
      if (grepl("^[0-9]+$", cell)) {
        row_no <- c(row_no, i - 1); value <- c(value, as.numeric(cell))
      }
    }
    # B. a direct count of 1-20
    for (k in seq_along(value)) {
      if (value[k] >= 1 && value[k] <= 20) {
        findings <- c(findings, sprintf("%s: %s row %d is %d (direct count 1-20)",
                                        fname, header[j], row_no[k], value[k]))
      }
    }
    # C. two counts whose difference is 1-20; each difference reported once.
    reported <- numeric()
    for (a in seq_along(value)) for (b in seq_along(value)) {
      d <- abs(value[a] - value[b])
      if (b > a && d >= 1 && d <= 20 && !d %in% reported) {
        reported <- c(reported, d)
        findings <- c(findings, sprintf("%s: %s rows %d,%d differ by %d (derivable count 1-20)",
                                        fname, header[j], row_no[a], row_no[b], d))
      }
    }
  }
}

# ---- The report ---------------------------------------------------------------
report <- c("Disclosure check (All of Us Data and Statistics Dissemination Policy)", "",
            "Participant-level files found here (results/ should have none):",
            if (length(participant_level)) paste0("  ", participant_level) else "  none found",
            "",
            "Findings (in AoU mode the save stops on any of these; round, combine, remove, or move the file):",
            if (length(findings)) paste0("  ", findings) else "  none found",
            "", "Free text, figures, and percentages still require manual review.")
writeLines(report, file.path(RESULTS, "disclosure_report.txt"))
cat(report, sep = "\n")

# ---- The gate --------------------------------------------------------------------
if (length(findings) > 0 && Sys.getenv("DATA_MODE") == "aou" && Sys.getenv("DISCLOSURE_ACK") != "1") {
  message("\nBLOCKED: findings in AoU mode. Fix the tables, or re-run ",
          "with DISCLOSURE_ACK=1 after a documented manual review.")
  quit(status = 1)
}
