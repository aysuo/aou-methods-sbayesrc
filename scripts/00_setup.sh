#!/usr/bin/env bash
# =============================================================================
# 00_setup.sh -- check the environment BEFORE doing any analysis, and copy
# in GCTB (the program that runs SBayesRC).
#
# What it does:
#   1. checks that the two FILL ME settings are filled in, and that the
#      workshop bucket's inputs folder is mounted on this VM;
#   2. copies gctb (and plink2, if this VM does not have it) from the
#      workshop bucket into tools/, so everyone runs the same version;
#   3. checks R (and installs its data.table package if missing) and bq;
#   4. checks disk space and memory.
# If something is missing, it stops HERE with a message that says what to
# fix, not three steps later with a confusing error.
# =============================================================================
source "$(dirname "$0")/common.sh"

printf 'Working directory: %s\nData mode: %s\n' "$PWD" "$DATA_MODE"

# ---- 1. Were the FILL ME values filled in? -----------------------------------
# ${NAME:?message} stops with the message if NAME is empty.
: "${WORKSHOP_BUCKET:?Fill WORKSHOP_BUCKET in config.sh}"
: "${BILLING_PROJECT:?Fill BILLING_PROJECT in config.sh}"
if [[ "$WORKSHOP_BUCKET" != gs://* ]]; then
  echo 'WORKSHOP_BUCKET must start with gs://' >&2
  exit 1
fi

# ---- Is the workshop bucket mounted on this VM? -----------------------------
# config.sh looks for the folder ~/workspace/*/sbayesrc_workshop (the
# inputs, in the mounted workshop bucket). -d: the folder exists.
if [[ ! -d "$INPUTS" ]]; then
  echo "No folder ~/workspace/*/sbayesrc_workshop: the workshop bucket is not mounted" >&2
  echo "on this VM, or its inputs are not staged yet. The mounted buckets here:" >&2
  ls ~/workspace >&2 || true
  echo "If the workshop bucket is missing, stop and start your app (buckets are" >&2
  echo "mounted when an app starts)." >&2
  exit 1
fi
if (( ${#found[@]} > 1 )); then
  echo "NOTE: more than one folder ~/workspace/*/sbayesrc_workshop:" >&2
  printf '  %s\n' "${found[@]}" >&2
  echo "Using $INPUTS. If that is the wrong one, set INPUTS in config.sh." >&2
fi
echo "Workshop inputs (read in place): $INPUTS"

# ---- 2. The programs ---------------------------------------------------------
# GCTB is not part of the All of Us VM image. The instructor put one tested
# copy (version 2.5.5, Linux) in the workshop bucket; we copy it into tools/
# and make it runnable (chmod +x). (A program cannot be run from the
# mounted bucket itself: files there are not marked as runnable, and that
# cannot be changed on the mount.) Same program, same version, for
# everyone: two GCTB versions on one project is a classic source of small,
# silent differences in output.
mkdir -p tools
if [[ ! -x tools/gctb ]]; then
  echo "Copying gctb from $INPUTS/tools/ ..."
  cp "$INPUTS/tools/gctb" tools/gctb
  chmod +x tools/gctb
fi
GCTB="$PWD/tools/gctb"
# gctb prints its version banner when run with no analysis; we keep only
# the line that names the version.
"$GCTB" 2>&1 | grep -m 1 -i 'version' || true

# PLINK 2 is usually on the image already (Session 1 used it). If not, the
# instructor's copy is in the bucket too.
if ! command -v "$PLINK2" >/dev/null; then
  echo "plink2 not on this VM; copying it from $INPUTS/tools/ ..."
  cp "$INPUTS/tools/plink2" tools/plink2
  chmod +x tools/plink2
  PLINK2="$PWD/tools/plink2"
fi
"$PLINK2" --version

# ---- 3. R and BigQuery -------------------------------------------------------
# The analysis scripts are in R and use one package, data.table (fast
# reading and grouping of large tables). If it is missing, install it once
# into your own R library (R_LIBS_USER): a minute or two.
if ! command -v Rscript >/dev/null; then
  echo 'Rscript not found: R is needed. Use the JupyterLab app on the All of Us VM.' >&2
  exit 1
fi
Rscript --version
if ! Rscript -e 'suppressPackageStartupMessages(library(data.table))' 2>/dev/null; then
  echo 'Installing the R package data.table (once per VM) ...'
  Rscript -e 'lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE); install.packages("data.table", lib = lib, repos = "https://cloud.r-project.org")'
fi
Rscript -e 'suppressPackageStartupMessages(library(data.table)); cat("data.table", format(packageVersion("data.table")), "\n")'
# bq is BigQuery's command-line tool; step 04 queries the CDR with it.
if command -v bq >/dev/null; then echo "bq available"; else echo "bq missing: run this on the All of Us VM." >&2; exit 1; fi

# ---- 4. Room to work ---------------------------------------------------------
# The inputs are read in the mounted bucket, so they take no disk here; the
# outputs (GCTB runs, scores) need a few GB. SBayesRC needs about 5 GB of
# memory.
#   df -h .    free disk space where we are
#   free -g    memory, in GB
df -h .
free -g | head -n 2 || true
avail_gb=$(df -BG --output=avail . | tail -n 1 | tr -dc '0-9')
if (( avail_gb < 10 )); then
  echo "Only ${avail_gb} GB free on this disk; today needs about 10. Recreate the app with a bigger disk." >&2
  exit 1
fi

printf 'Setup check passed. Next: bash scripts/01_check_inputs.sh\n'

# TRY IT: break something on purpose and watch this script catch it:
#     PLINK2=/does/not/exist bash scripts/00_setup.sh
