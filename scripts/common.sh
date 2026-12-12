#!/usr/bin/env bash
# =============================================================================
# common.sh -- shared setup that EVERY lab script loads first.
#
# You never run this file yourself. Each numbered script starts with
#     source "$(dirname "$0")/common.sh"
# which runs the lines below as if they were typed at the top of that
# script: the safety switches, the move to the repo folder, loading your
# settings, making the output folders, and two shortcuts (p2 for PLINK 2,
# g for GCTB).
#
# This is Session 1's common.sh with one addition, the g shortcut. If bash
# is new to you, Session 1's copy has a longer explanation of every line:
#   https://github.com/jeffreyswigert/aou-statgen-lab/blob/main/scripts/common.sh
# =============================================================================

# ---- Safety switches -------------------------------------------------------
#   -e            stop at the FIRST command that fails
#   -u            an unset variable is an error, not silent empty text
#   -o pipefail   in "a | b", a failure anywhere fails the whole chain
# In genetics the expensive bugs do not crash; they produce plausible
# wrong numbers. These switches turn silent problems into early stops.
set -euo pipefail

# ---- Always work from the repo folder --------------------------------------
# Every path in every script is relative to the repo root (lab_data/...,
# work/..., results/...), so move there first, wherever you typed the command.
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# ---- Load your settings ----------------------------------------------------
if [[ ! -f config.sh ]]; then
  echo 'No config.sh yet. Run:  cp config.example.sh config.sh' >&2
  echo 'then open config.sh and fill in the values your instructor projects.' >&2
  exit 1
fi
source config.sh

# ---- Load the analysis settings (in git; the same for everyone) --------------
# Chain length, QC thresholds, PCs, ...: see scripts/analysis_settings.sh.
source scripts/analysis_settings.sh

# ---- Programs copied in by step 00 -----------------------------------------
# If step 00 put a copy of a program in tools/, use that copy. (-x: the
# file exists and can be run.)
if [[ -x tools/gctb ]]; then GCTB="$PWD/tools/gctb"; fi
if [[ -x tools/plink2 ]] && ! command -v "$PLINK2" >/dev/null; then PLINK2="$PWD/tools/plink2"; fi

# ---- Output folders --------------------------------------------------------
#   lab_data/  inputs copied in by step 01 (genotypes, LD reference, ...)
#   work/      PERSON-LEVEL files and GCTB runs. Stay in the workspace.
#   results/   AGGREGATE outputs only (tables, figures). The only files that
#              may be downloaded, after step 07's check and your own review.
# A script that uses none of them (scripts/prep/stage_resources.sh) sets
# NO_LAB_FOLDERS=1 before loading this file, so they are not made for nothing.
if [[ "${NO_LAB_FOLDERS:-}" != 1 ]]; then
  mkdir -p lab_data work results
fi

# ---- Shortcuts for the two programs ----------------------------------------
# A bash FUNCTION is a named block of commands. "$@" means "all the
# arguments given to the function, passed along unchanged". So
#     p2 --pfile lab_data/hm3_autosomes --freq
# runs plink2 with the thread and memory settings from config.sh, and
#     g --ldm-eigen ... --sbayes RC ...
# runs gctb with the GCTB thread setting. Compute settings live in ONE
# place (config.sh) instead of being retyped in every command.
p2() {
  "$PLINK2" --threads "$THREADS" --memory "$MEMORY_MB" "$@"
}
g() {
  "$GCTB" --thread "$GCTB_THREADS" "$@"
}

# ---- The billing flag for cloud copies -------------------------------------
# The All of Us controlled bucket is "requester pays": a copy from it is
# refused unless it names the project that pays. gflags is a LIST so that
# "${gflags[@]}" vanishes completely when it is empty:
#     gcloud "${gflags[@]}" storage cp SOURCE DEST
if [[ -n "${BILLING_PROJECT:-}" ]]; then
  gflags=(--billing-project="$BILLING_PROJECT")
else
  gflags=()
fi
