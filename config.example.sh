# =============================================================================
# config.example.sh -- the template for your settings.
#
# Do this once, at the start of the lab:
#     cp config.example.sh config.sh
#     nano config.sh          # fill in the two "FILL ME" values
#     (save and exit nano: Ctrl-O, Enter, Ctrl-X; or Ctrl-X, Y, Enter)
#
# This file holds what differs between PEOPLE and WORKSPACES: where the
# workshop's files are, the billing project, the CDR release, how much of
# the VM to use. config.sh is listed in .gitignore, so your filled-in copy
# (with your workspace's values) can never be committed by accident.
#
# The ANALYSIS choices (MCMC chain length, QC thresholds, number of PCs,
# ...) are NOT here: they are the same for everyone, so they live in
# scripts/analysis_settings.sh, which is in git. 
#
# How to read each line:
#   export NAME=value   make a variable that the scripts, and the programs
#                       they start (Rscript, plink2, gctb), can see
#   ${NAME:-fallback}   "if NAME is already set (for example, typed before
#                       the command), keep it; otherwise use the fallback".
#                       It lets you override one setting for one run:
#                           THREADS=8 bash scripts/05_score_pgi.sh
#
# READING IN PLACE. The Workbench shows each of the workspace's buckets as
# an ordinary folder on your VM, under ~/workspace/ (it is "mounted").
# Programs such as GCTB, PLINK and R can read files there directly, which
# they cannot do with a gs:// address. So the lab's steps read the inputs
# in such a folder. (One exception: step 05 copies the genotype file onto
# your VM, because PLINK reads it in many small pieces, which is slow
# through the mount.)
# =============================================================================

# We are working with real All of Us data. This switch makes the disclosure
# screen in the save step BLOCK on problems instead of just warning.
export DATA_MODE=aou

# ---- FILL ME: two values from the workshop workspace (instructor projects them)

# The workshop workspace's cloud storage bucket (starts with gs://). The
# instructor put today's inputs here (summary statistics, LD reference,
# annotations, genotypes, and the full-length SBayesRC weights). In the
# Workbench: the workspace's Resources tab -> the Cloud Storage bucket
# resource -> its bucket name, with gs:// in front.
export WORKSHOP_BUCKET="${WORKSHOP_BUCKET:-}"

# The Google Cloud project that pays for queries and copies. In the
# Workbench: the workspace's Overview page -> Workspace details -> Google
# project, e.g. "wb-word-word-1234".
export BILLING_PROJECT="${BILLING_PROJECT:-}"

# ---- Set for v9; change only for a different CDR release -------------------

# The Curated Data Repository (CDR) in BigQuery, written project.dataset.
# C2025Q4R6 is the v9 Controlled Tier release.
export CDR_DATASET="${CDR_DATASET:-wb-silky-artichoke-2408.C2025Q4R6}"

# The All of Us v9 Controlled Tier files, as mounted on every VM of the
# workspace (the data collection added to the workspace).
export AOU_V9="${AOU_V9:-$HOME/workspace/vwb-aou-datasets-controlled-v9/v9}"

# All of Us's genetic-ancestry predictions (ancestry group + 16 PCs per
# person) and the list of people to drop so that no two remaining people
# are closely related.
export ANC_FILE="${ANC_FILE:-$AOU_V9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv}"
export REL_FILE="${REL_FILE:-$AOU_V9/wgs/short_read/snpindel/aux/relatedness/relatedness_flagged_samples.tsv}"

# ---- Where today's inputs are ------------------------------------------------
# Everything the instructor staged sits in one folder of the workshop
# bucket, sbayesrc_workshop/; the steps read the files there, through the
# mounted folder ~/workspace/<the bucket's Resource ID>/sbayesrc_workshop.
# It is found by its name: the line below lists every folder matching
# ~/workspace/*/sbayesrc_workshop (* = any folder name) and takes the first.
# Step 00 checks that it exists. INSTRUCTOR.md says how each piece was made.
found=("$HOME"/workspace/*/sbayesrc_workshop)
export INPUTS="${INPUTS:-${found[0]}}"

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
# HapMap3 variants named by rsID, chromosomes 1-22; 1 person in 10,
# Europeans 1 in 40, no Admixed American group).
export GENO_STEM="${GENO_STEM:-hm3_autosomes}"

# ---- Instructor prep only ----------------------------------------------------
# The All of Us genotype files the genotype subset is built from
# (scripts/prep/make_genome_subset.sh): the ACAF threshold callset, PLINK 2
# format. (ACAF_FORMAT=bed with .../acaf_threshold/plink_bed for PLINK 1.)
export ACAF_DIR="${ACAF_DIR:-$AOU_V9/wgs/short_read/snpindel/acaf_threshold/pgen}"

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
