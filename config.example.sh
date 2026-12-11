# =============================================================================
# config.example.sh -- the template for your settings.
#
# Do this once, at the start of the lab:
#     cp config.example.sh config.sh
#     nano config.sh          # fill in the two "FILL ME" values
#     (save and exit nano: Ctrl-O, Enter, Ctrl-X; or Ctrl-X, Y, Enter)
#
# Same idea as Session 1: the scripts are the same for everyone; the values
# below (your bucket, the billing project, the CDR release, the MCMC chain
# length) are what differ between people, workspaces, and runs. Keeping them
# in one file means no script ever needs editing. config.sh is listed in
# .gitignore, so your filled-in copy can never be committed by accident.
#
# How to read each line:
#   export NAME=value   make a variable that the scripts, and the programs
#                       they start (python3, plink2, gctb), can see
#   ${NAME:-fallback}   "if NAME is already set (for example, typed before
#                       the command), keep it; otherwise use the fallback".
#                       It lets you override one setting for one run:
#                           CHAIN_LENGTH=500 bash scripts/03_run_sbayesrc.sh
# =============================================================================

# We are working with real All of Us data. This switch makes the disclosure
# screen in the save step BLOCK on problems instead of just warning.
export DATA_MODE=aou

# ---- FILL ME: two values from the workshop workspace (instructor projects them)

# The workshop workspace's cloud storage bucket (starts with gs://). The
# instructor put today's inputs here (summary statistics, LD reference,
# annotations, genotypes, and the full-length SBayesRC weights), and your
# saved run goes here too. In the Workbench: the workspace's Resources tab ->
# the Cloud Storage bucket resource -> its bucket name, with gs:// in front.
export WORKSHOP_BUCKET="${WORKSHOP_BUCKET:-}"

# The Google Cloud project that pays for queries and copies. In the
# Workbench: the workspace's Overview page -> Workspace details -> Google
# project, e.g. "wb-word-word-1234".
export BILLING_PROJECT="${BILLING_PROJECT:-}"

# ---- Set for v9; change only for a different CDR release -------------------

# The Curated Data Repository (CDR) in BigQuery, written project.dataset.
# C2025Q4R6 is the v9 Controlled Tier release.
export CDR_DATASET="${CDR_DATASET:-wb-silky-artichoke-2408.C2025Q4R6}"

# ---- Where today's inputs are ------------------------------------------------
# Everything the instructor staged sits under one folder of the workshop
# bucket. scripts/01_fetch_inputs.sh copies from here; INSTRUCTOR.md says
# how each piece was made.
export INPUTS="${INPUTS:-${WORKSHOP_BUCKET:+${WORKSHOP_BUCKET%/}/sbayesrc_workshop}}"

# The LD reference: which of the SBayesRC authors' eigen-decomposed LD
# panels to use. ukbEUR_HM3 = about 1 million HapMap3 SNPs, LD estimated in
# 20,000 unrelated European-ancestry UK Biobank participants. It matches the
# GWAS (European-ancestry height). The 7-million-SNP panel (ukbEUR_Imputed)
# predicts a little better but needs ~74 GB of memory and ~8 hours.
export LD_NAME="${LD_NAME:-ukbEUR_HM3}"

# The GWAS summary statistics, as downloaded from the GIANT consortium:
# Yengo et al. (2022) height, European-ancestry meta-analysis, excluding
# 23andMe. Step 02 turns this into GCTB's .ma format.
export SUMSTATS_FILE="${SUMSTATS_FILE:-GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR.gz}"

# The genome-wide genotype file set the instructor built (PLINK 2 format,
# HapMap3 variants named by rsID, chromosomes 1-22, 1 person in 10).
export GENO_STEM="${GENO_STEM:-hm3_autosomes}"

# All of Us's genetic-ancestry predictions (ancestry group + 16 PCs per
# person) and the list of people to drop so that no two remaining people
# are closely related. Both are in the requester-pays controlled bucket.
export AOU_AUX="${AOU_AUX:-gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux}"
export ANC_SRC="${ANC_SRC:-$AOU_AUX/ancestry/ancestry_preds.tsv}"
export REL_SRC="${REL_SRC:-$AOU_AUX/relatedness/relatedness_flagged_samples.tsv}"

# ---- Programs ----------------------------------------------------------------
# Step 00 copies gctb (and plink2, if the VM lacks it) from $INPUTS/tools/
# into tools/ and the scripts use those copies. Leave these alone unless
# you installed the programs somewhere else.
export PLINK2="${PLINK2:-plink2}"
export GCTB="${GCTB:-gctb}"

# PLINK compute settings: 4 threads and 8 GB of memory. Scoring 1 million
# variants for about 50,000 people takes a minute or two with these.
export THREADS="${THREADS:-4}"
export MEMORY_MB="${MEMORY_MB:-8192}"

# GCTB threads. SBayesRC on HapMap3 needs about 5 GB of memory. On the
# n1-standard-8 VM (8 CPUs), 4 threads for GCTB leaves 4 for everything
# else you do while it runs.
export GCTB_THREADS="${GCTB_THREADS:-4}"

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

# Summary-statistics QC (step 02): drop SNPs with minor allele frequency
# below this, and SNPs whose sample size is below this fraction of the
# median sample size (SNPs measured in only part of the meta-analysis).
export MIN_MAF="${MIN_MAF:-0.01}"
export MIN_N_FRACTION="${MIN_N_FRACTION:-0.5}"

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

# How counts of people are printed (scripts/counts.py explains both):
#   exact     the exact count (the default); counts of 1-20 print as <=20
#   rounded   to the nearest hundred, like ~57,600
export COUNTS="${COUNTS:-exact}"
