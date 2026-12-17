#!/usr/bin/env Rscript
# =============================================================================
# build_pheno.R -- clean the raw database pulls into ONE analysis row per
# person.
#
# Run by 04_build_phenotype.sh; you do not run this directly. Which
# phenotype it is, its plausibility bounds, its unit, and how to
# standardize arrive from the menu row that script looked up, passed in
# as environment variables named PHENO_*. So this one cleaner serves every
# menu entry. (Session 1's build_pheno.py, translated to R.)
#
# Input (written by the two queries):
#   work/raw_pheno.csv    person_id, value_as_number, measurement_date    (MANY rows per person)
#   work/raw_person.csv   person_id, birth_date, sex_at_birth
#
# Output:
#   work/aou_pheno.tsv    person_id, value, value_z, age, sex   (one row per person)
#   work/pheno_meta.txt   which phenotype this is (label, unit, ...); later
#                         steps read it so their printouts name the variable
# Both are PERSON-LEVEL files, which is why they are in work/. They stay in
# the workspace.
#
# The cleaning steps (each one is a sentence in a methods section):
#   1. ONE ROW PER PERSON: the median of that person's measurements. Median
#      rather than mean, so that one mis-entered visit does not move a
#      person's value. ("First visit" and "mean" are the common
#      alternatives; whichever you use, write it down.)
#   2. PLAUSIBILITY BOUNDS (from the menu row): values outside them are far
#      more likely to be data errors than people. We COUNT what we remove.
#   3. SEX: kept as recorded for Male and Female; every other answer is
#      pooled as 'other' (a real study makes its own explicit choice here).
#   4. AGE: age at the time of measurement, in years (measurement date minus
#      date of birth). With several measurements, at the visit whose value is
#      closest to the median (the earliest such visit if two are equally close).
#   5. STANDARDIZE: value_z is the value in standard-deviation units,
#      (value - mean) / SD. Within sex when the menu says so (height and
#      weight: "tall for your group" is the meaningful scale); over the
#      whole sample otherwise (blood pressure, lipids).
#

# Printing rule: participant counts go through count_text() in
# scripts/counts.R: exact by default, rounded to the nearest hundred with
# COUNTS=rounded, and <=20 for a count of 1-20 either way.
# =============================================================================
suppressPackageStartupMessages(library(data.table))
source("scripts/counts.R")
start_step("04 build phenotype")

# ---- Settings, handed over by 04_build_phenotype.sh -------------------------
# Sys.getenv("NAME", default) reads an environment variable.
PHENO <- Sys.getenv("PHENO", "height")
LABEL <- Sys.getenv("PHENO_LABEL", PHENO)
UNIT <- Sys.getenv("PHENO_UNIT", "")
LO <- as.numeric(Sys.getenv("PHENO_LO", "-Inf"))     # -Inf: no lower bound
HI <- as.numeric(Sys.getenv("PHENO_HI", "Inf"))
WITHIN_SEX <- Sys.getenv("PHENO_SEXZ", "yes") == "yes"
NOTE <- Sys.getenv("PHENO_NOTE", "")

# ---- Read the two query results ------------------------------------------------
# colClasses: read person_id as text, so IDs are never turned into
# numbers in scientific notation.
raw <- fread("work/raw_pheno.csv", colClasses = list(character = "person_id"))
person <- fread("work/raw_person.csv", colClasses = list(character = "person_id"))
n_records <- nrow(raw)
n_people_raw <- uniqueN(raw$person_id)

# ---- Step 1: one value per person, the median -----------------------------------
# meas_day: the date of the visit whose value is closest to the median, as a
# day number (days since 1970), for the age in step 4. Sorting by date first
# makes which.min(), which takes the first of equally close visits, pick the
# earliest.
setorder(raw, person_id, measurement_date)
pheno <- raw[, {
  mid <- median(as.numeric(value_as_number))   # as.numeric: the same type in every group
  closest <- which.min(abs(value_as_number - mid))
  .(value = mid, meas_day = as.numeric(as.IDate(measurement_date[closest])))
}, by = person_id]

# ---- Step 2: plausibility bounds ---------------------------------------------------
n_implausible <- pheno[value < LO | value > HI, .N]
pheno <- pheno[value >= LO & value <= HI]

# ---- Steps 3-4: sex and age, from the person table --------------------------------
# merge(..., all.x = TRUE) keeps every person in pheno, with NA where the
# person table has no row for them.
pheno <- merge(pheno, person, by = "person_id", all.x = TRUE)
pheno[, sex := ifelse(sex_at_birth %in% c("Male", "Female"), sex_at_birth, "other")]
pheno[, age := (meas_day - as.numeric(as.IDate(birth_date))) / 365.25]   # NA when the date of birth is missing

# ---- Step 5: standardize -------------------------------------------------------------
# z = (value - group mean) / group SD, with the group being the person's
# sex (height, weight) or everyone (blood pressure, lipids). People in the
# 'other' group get no z when standardizing within sex: the group is too
# small for a meaningful mean and SD, and step 06 counts and drops them.
pheno[, group := if (WITHIN_SEX) sex else "all"]
pheno[, value_z := NA_real_]
for (g in if (WITHIN_SEX) c("Male", "Female") else "all") {
  in_g <- pheno$group == g
  if (sum(in_g) > 1) {
    pheno[in_g, value_z := (value - mean(value)) / sd(value)]
  }
}

# ---- Write the outputs -----------------------------------------------------------------
pheno <- pheno[order(as.numeric(person_id))]          # sort by ID as a number
out <- pheno[, .(person_id,
                 value = sprintf("%.1f", value),
                 value_z = ifelse(is.na(value_z), "", sprintf("%.4f", value_z)),
                 age = ifelse(is.na(age), "", sprintf("%.1f", age)),
                 sex)]
fwrite(out, "work/aou_pheno.tsv", sep = "\t", quote = FALSE)   # quote = FALSE: an empty cell stays empty, not ""
writeLines(c(paste0("id=", PHENO), paste0("label=", LABEL), paste0("unit=", UNIT),
             paste0("sex_standardized=", if (WITHIN_SEX) "yes" else "no"),
             paste0("note=", NOTE)),
           "work/pheno_meta.txt")

# ---- Sample counts at each cleaning step ---------------------------------------------
cat(sprintf("Sample counts at each cleaning step, %s:\n", LABEL))
cat(sprintf("  measurement records pulled          %s\n",
            count_text(n_records, "measurement records pulled")))
# With exact counts, the number of people before the bounds and the number
# after would differ by the number removed. If that is 1-20, a reader could
# subtract and recover it, so the "before" line is left out. (Rounded
# counts cannot be subtracted that way, so there it is always shown.)
if (COUNTS_MODE == "exact" && n_implausible >= 1 && n_implausible <= 20) {
  cat("  people with any measurement         (not shown: with the final count it would reveal the <=20 below)\n")
} else {
  cat(sprintf("  people with any measurement         %s\n",
              count_text(n_people_raw, "people with any measurement")))
}
cat(sprintf("  removed: outside %g-%g %-6s %s\n", LO, HI, UNIT,
            count_text(n_implausible, "removed: outside the plausible range")))
cat(sprintf("  people in analysis file             %s\n",
            count_text(nrow(out), "people in analysis file")))
cat("Wrote work/aou_pheno.tsv (person-level; stays in the workspace).\n")
cat("Next: bash scripts/03_run_sbayesrc.sh status   (is SBayesRC done?), then bash scripts/05_score_pgi.sh\n")
