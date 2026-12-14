#!/usr/bin/env bash
# =============================================================================
# 03_run_sbayesrc.sh -- run SBayesRC with GCTB, in the background.
#
# SBayesRC in four sentences. A GWAS gives each SNP's MARGINAL effect: its
# association with height on its own, which also carries the effects of
# every SNP in LD with it. SBayesRC estimates JOINT effects (each SNP's
# effect given all the others) from those marginal effects plus the LD
# correlations, fitting all ~1 million SNPs at once. Its prior says most
# SNPs have no effect and the rest come from one of four normal
# distributions (tiny, small, medium, large), and the 96 functional
# ANNOTATIONS shift each SNP's chances of being in each group: a
# non-synonymous or evolutionarily conserved SNP is a priori more likely
# to matter. The joint effects are the PGI weights.
#
# Two GCTB commands:
#   1. --impute-summary   fill in summary statistics for LD-reference SNPs
#                         that the GWAS file lacks (step 02 printed how
#                         many), using LD with their neighbours. Output:
#                         work/height.imputed.ma
#   2. --sbayes RC        the MCMC itself. Output: work/height_sbrc_short.*
#                           .snpRes   one row per SNP: the joint effect
#                                     (A1Effect) and its posterior
#                                     inclusion probability (PIP)
#                           .parRes   model parameters, incl. SNP
#                                     heritability (hsq)
#
# The chain is SHORT today (CHAIN_LENGTH=300 in scripts/analysis_settings.sh; GCTB's default
# is 3000) so that it finishes in class. Step 05 scores the instructor's
# full-length run and compares it with yours.
#
# Three ways to run this script:
#   bash scripts/03_run_sbayesrc.sh           start it in the background
#   bash scripts/03_run_sbayesrc.sh status    is it still running? the last log lines
#   WAIT=1 bash scripts/03_run_sbayesrc.sh    run in the foreground (wait for it)
# =============================================================================
source "$(dirname "$0")/common.sh"

out=work/height_sbrc_short
log=work/sbayesrc_short.log
done_file=work/sbayesrc_short.done
pid_file=work/sbayesrc_short.pid

# ---- "status" mode ---------------------------------------------------------------
# kill -0 PID sends no signal at all; it only asks "does this process
# exist?", which makes it the usual way to check whether a job still runs.
if [[ "${1:-}" == status ]]; then
  if [[ -s "$done_file" ]]; then
    echo "Finished: $(cat "$done_file")"
  elif [[ -s "$pid_file" ]] && kill -0 "$(cat "$pid_file")" 2>/dev/null; then
    echo "Still running (started $(stat -c %y "$pid_file" | cut -c 12-19)). Last lines of $log:"
  else
    echo "Not running, and no finished marker. Start it: bash scripts/03_run_sbayesrc.sh"
  fi
  if [[ -s "$log" ]]; then tail -n 6 "$log" | sed 's/^/  /'; fi
  exit 0
fi

# ---- "run" mode: the actual work (the background job calls this) ------------------
if [[ "${1:-}" == run ]]; then
  echo "== 1. impute missing summary statistics  ($(date +%H:%M:%S))"
  g --ldm-eigen "$INPUTS/ld/$LD_NAME" \
    --gwas-summary work/height.ma \
    --impute-summary \
    --out work/height
  echo "== 2. SBayesRC, chain $CHAIN_LENGTH, burn-in $BURN_IN  ($(date +%H:%M:%S))"
  #   --ldm-eigen DIR       the eigen-decomposed LD reference
  #   --gwas-summary FILE   the .ma file (now with imputed SNPs)
  #   --annot FILE          SNP, intercept column of 1s, then 96 annotations
  #   --sbayes RC           the model: SBayesR + annotations (C)
  #   --chain-length N      MCMC iterations, including burn-in
  #   --burn-in N           iterations discarded before averaging
  #   --seed N              same seed, same chain: the run is reproducible
  g --ldm-eigen "$INPUTS/ld/$LD_NAME" \
    --gwas-summary work/height.imputed.ma \
    --annot "$INPUTS/annot/annot_hm3.txt" \
    --sbayes RC \
    --chain-length "$CHAIN_LENGTH" --burn-in "$BURN_IN" --seed "$SEED" \
    --out "$out"
  echo "chain $CHAIN_LENGTH, burn-in $BURN_IN, finished $(date +%H:%M:%S)" > "$done_file"
  echo "== done ($(date +%H:%M:%S)). Next: bash scripts/05_score_pgi.sh"
  exit 0
fi

# ---- Default: check inputs, then start the run --------------------------------------
if [[ ! -s work/height.ma ]]; then
  echo 'No .ma file yet. Run: bash scripts/02_format_sumstats.sh' >&2
  exit 1
fi
if [[ -s "$pid_file" ]] && kill -0 "$(cat "$pid_file")" 2>/dev/null; then
  echo 'SBayesRC is already running. Check it with: bash scripts/03_run_sbayesrc.sh status'
  exit 0
fi
rm -f "$done_file"

if [[ "${WAIT:-}" == 1 ]]; then
  bash scripts/03_run_sbayesrc.sh run 2>&1 | tee "$log"
  exit 0
fi

# Start this same script in "run" mode, in the background:
#   nohup ...        keep running even if this terminal tab is closed
#   > "$log" 2>&1    everything it prints goes into the log file
#   &                do not wait for it: give the prompt back now
#   $!               the process ID of the job just started; we save it
#                    so that "status" can check on it
nohup bash scripts/03_run_sbayesrc.sh run > "$log" 2>&1 &
echo $! > "$pid_file"
cat <<MSG
SBayesRC started in the background (process $(cat "$pid_file")); it writes to $log.
Imputation first, then $CHAIN_LENGTH MCMC iterations. In class this takes a
few minutes; we build the phenotype meanwhile.

  bash scripts/03_run_sbayesrc.sh status    check on it at any time
  tail -f $log                  watch it live (Ctrl-C stops watching, not the job)

Keep this browser tab open: autostop counts a VM as idle when CPU use is
under 50% and no browser is connected, and GCTB uses 4 of the 8 CPUs.

Next: bash scripts/04_build_phenotype.sh
MSG

# TRY IT (after class): the full-length run, as the instructor ran it
# (about 50 minutes; set autostop to 2 hours first):
#     CHAIN_LENGTH=3000 BURN_IN=1000 WAIT=1 bash scripts/03_run_sbayesrc.sh
# And SBayesR, the same model WITHOUT annotations: copy the "run" block's
# second command, drop --annot, and write --sbayes R.
