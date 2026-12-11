#!/usr/bin/env bash
# =============================================================================
# prep/time_run.sh -- INSTRUCTOR rehearsal: run steps 00-07 in order on the
# real platform and record how long each takes. (Session 1's tool, with
# today's steps.) Step 03 runs in the foreground here (WAIT=1), so its time
# is the SBayesRC time; in class it runs in the background during step 04.
#
# Run:   bash scripts/prep/time_run.sh
#        STEPS="02 03" bash scripts/prep/time_run.sh     # only some steps
#        CHAIN_LENGTH=200 bash scripts/prep/time_run.sh   # try another chain
# Output: each step's normal output, then a table of wall-clock times, also
#         written to results/step_times.txt (times only -- no data).
# =============================================================================
source "$(dirname "$0")/../common.sh"
set +e      # keep going long enough to report the time of a failing step

steps=(${STEPS:-00 01 02 03 04 05 06 07})
names=(00_setup 01_fetch_inputs 02_format_sumstats 03_run_sbayesrc
       04_build_phenotype 05_score_pgi 06_evaluate 07_save_run)
rows=(); total=0
for s in "${steps[@]}"; do
  n=${names[$((10#$s))]}; script="scripts/$n.sh"
  printf '\n===== %s  (started %s) =====\n' "$script" "$(date +%H:%M:%S)"
  t0=$(date +%s)
  WAIT=1 bash "$script"; rc=$?
  dt=$(( $(date +%s) - t0 )); total=$(( total + dt ))
  rows+=("$(printf '%-24s %4dm %02ds   %s' "$n" $((dt / 60)) $((dt % 60)) \
            "$([[ $rc == 0 ]] && echo ok || echo "FAILED (exit $rc)")")")
  [[ $rc == 0 ]] || break
done

{
  printf 'Step timings, %s (CHAIN_LENGTH=%s, BURN_IN=%s, GCTB_THREADS=%s)\n' \
         "$(date '+%Y-%m-%d %H:%M')" "$CHAIN_LENGTH" "$BURN_IN" "$GCTB_THREADS"
  printf '%s\n' "${rows[@]}"
  printf '%-24s %4dm %02ds\n' total $((total / 60)) $((total % 60))
} | tee results/step_times.txt
