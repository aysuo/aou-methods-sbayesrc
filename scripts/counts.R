# =============================================================================
# counts.R -- how every script in this lab prints a count of people.
#
# The All of Us dissemination policy forbids sharing a count of 1-20
# participants, including a count someone could work out by subtracting two
# numbers you did share. The scripts handle that in one of two ways, chosen
# by the COUNTS setting in scripts/analysis_settings.sh:
#
#   COUNTS=exact     (the default) counts are printed exactly, like 57,612.
#                    This is safe only if no two printed counts differ by
#                    1-20.  Rscript scripts/check_counts.R  lists every
#                    pair that does, and step 7 runs it before saving.
#   COUNTS=rounded   every count is printed rounded to the nearest hundred,
#                    like ~57,600. Two rounded numbers cannot be subtracted
#                    to give a small exact count. Use it when the check
#                    finds a pair and you cannot leave one of the two out.
#
# In both modes a count of 1-20 is printed as <=20, never as the number.
#
# Every count that goes through count_text() is also written, exactly, to
# work/count_ledger.tsv. That file is what check_counts.R reads. It holds
# exact small counts, so it stays in work/ with the person-level files and
# is never downloaded.
#
# (Session 1 had the same rules in Python, scripts/counts.py. This is a
# line-for-line translation.)
#
# The other R scripts load it with:
#     source("scripts/counts.R")
# =============================================================================

COUNTS_MODE <- Sys.getenv("COUNTS", "exact")
if (!COUNTS_MODE %in% c("rounded", "exact")) {
  stop("COUNTS must be rounded or exact (got '", COUNTS_MODE, "')")
}

LEDGER <- "work/count_ledger.tsv"
current_step <- "unnamed step"

# The ledger as a data frame with columns step, label, count (no rows if
# there is no file yet).
read_ledger <- function() {
  if (!file.exists(LEDGER)) {
    return(data.frame(step = character(), label = character(), count = integer()))
  }
  read.delim(LEDGER, colClasses = c("character", "character", "integer"))
}

write_ledger <- function(rows) {
  dir.create("work", showWarnings = FALSE)
  write.table(rows, LEDGER, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Call once at the top of a script. Names the step, and removes that step's
# rows from an earlier run so the ledger holds only the latest.
# ("<<-" assigns to the variable OUTSIDE the function, so later calls to
# count_text() see the new step name.)
start_step <- function(step) {
  current_step <<- step
  rows <- read_ledger()
  write_ledger(rows[rows$step != step, ])
}

# A count of people as printable text, recorded in the ledger.
# label says what was counted, for example "people in analysis file".
count_text <- function(n, label) {
  n <- as.integer(n)
  rows <- read_ledger()
  already <- any(rows$step == current_step & rows$label == label & rows$count == n)
  if (!already) {                                     # record each count once
    rows <- rbind(rows, data.frame(step = current_step, label = label, count = n))
    write_ledger(rows)
  }
  if (n >= 1 && n <= 20) return("<=20")
  if (COUNTS_MODE == "exact") return(format(n, big.mark = ","))   # 57612 -> "57,612"
  paste0("~", format(round(n, -2), big.mark = ","))   # round(n, -2): nearest hundred
}
