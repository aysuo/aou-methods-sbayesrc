#!/usr/bin/env bash
# =============================================================================
# analysis_settings.sh -- the analysis choices, the same for everyone.
#
# You never run this file yourself: scripts/common.sh loads it right after
# your config.sh, so every step sees these values.
#
# Why a separate file from config.sh? config.sh holds what differs between
# people and workspaces (bucket, billing project) and is kept out of git.
# These values are part of the METHOD: they decide what the PGI is and how
# it is tested. So they are in git, next to the code that uses them, where
# a reader can see them and where a change reaches everyone with git pull.
#
# Every line uses ${NAME:-default}, so any of them can be changed for ONE
# run by typing it before the command, without editing this file:
#     CHAIN_LENGTH=1000 BURN_IN=300 bash scripts/03_run_sbayesrc.sh
#     N_PCS=0 bash scripts/06_evaluate.sh
# Step 07 writes the values used into results/run_manifest.txt.
# =============================================================================

# ---- SBayesRC settings (step 03) ---------------------------------------------
# MCMC = Markov chain Monte Carlo: SBayesRC estimates the SNP effects by
# drawing from their posterior distribution many times and averaging.
#   CHAIN_LENGTH  total number of draws (iterations)
#   BURN_IN       the first draws, thrown away while the chain settles
# GCTB's default is 3000 / 1000, about 50 minutes on 4 threads. In class
# we run a SHORT chain (a few minutes) to see the machinery, and score the
# instructor's full-length run. Step 05 compares the two.
export CHAIN_LENGTH="${CHAIN_LENGTH:-300}"
export BURN_IN="${BURN_IN:-100}"
export SEED="${SEED:-2026}"

# Summary-statistics QC (step 02): the defaults of tidy() in the SBayesRC
# authors' R package, so that step 02 QCs exactly as their pipeline does.
#   FREQ_THRESH  drop SNPs whose allele frequency differs from the LD
#                reference's by more than this
#   N_SD_RANGE   drop SNPs whose sample size is outside mean +/- this many SD
#   RATE2PQ      drop SNPs whose b, se, N and freq imply a phenotypic
#                variance more than this fraction away from the median
export FREQ_THRESH="${FREQ_THRESH:-0.2}"
export N_SD_RANGE="${N_SD_RANGE:-3}"
export RATE2PQ="${RATE2PQ:-0.5}"

# ---- Phenotype (step 04; the same menu as Session 1) ------------------------
export PHENO="${PHENO:-height}"
export SAMPLE_MOD="${SAMPLE_MOD:-1}"

# ---- Evaluation (step 06) ----------------------------------------------------
# Genetic-ancestry groups with fewer analysis rows than this are pooled
# into one "other" row instead of being reported separately.
export MIN_GROUP_N="${MIN_GROUP_N:-1000}"
# Bootstrap resamples for the confidence intervals of incremental R2.
export BOOT_REPS="${BOOT_REPS:-100}"
# How many of All of Us's 16 genetic PCs go in the regression.
export N_PCS="${N_PCS:-10}"

# How counts of people are printed (scripts/counts.R explains both):
#   exact     the exact count (the default); counts of 1-20 print as <=20
#   rounded   to the nearest hundred, like ~57,600
export COUNTS="${COUNTS:-exact}"
