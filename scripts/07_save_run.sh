#!/usr/bin/env bash
# =============================================================================
# 07_save_run.sh -- check the outputs, record what was done, and copy an
# archive of the run to the workspace bucket. (Session 1's step 6, with
# today's inputs in the manifest.)
#
#   1. the disclosure check on results/ (stops on a count of 1-20, a pair of
#      counts differing by 1-20, or a person-level file)
#   2. the manifest: code version, settings, program versions, input
#      checksums (results/run_manifest.txt)
#   3. the archive (runs/<timestamp>.tar.gz)
#   4. the copy to the bucket, and a listing to confirm it
#
# The archive contains person-level files (work/). That is fine inside the
# workspace bucket. It must never leave the workspace.
# =============================================================================
source "$(dirname "$0")/common.sh"
: "${WORKSHOP_BUCKET:?Set WORKSHOP_BUCKET in config.sh}"

# ---- 1. The disclosure check ------------------------------------------------------
Rscript scripts/check_disclosure.R results
if [[ -s work/count_ledger.tsv ]]; then
  Rscript scripts/check_counts.R
fi

# ---- 2. The manifest -----------------------------------------------------------------
# The run ID: the time (UTC), then 8 random hex characters so that two
# runs in the same second still get different names. od reads 4 random
# bytes from /dev/urandom and prints them in hex.
run_id="$(date -u +%Y%m%dT%H%M%SZ)-$(od -An -N4 -tx1 /dev/urandom | tr -d ' \n')"
mkdir -p runs
code_version="$(git rev-parse --short HEAD 2>/dev/null || echo not-a-git-checkout)"
if [[ -n "$(git status --porcelain 2>/dev/null)" ]]; then
  code_version="$code_version-dirty"
fi
manifest=results/run_manifest.txt
{
  printf 'code_version=%s\n' "$code_version"
  printf 'data_mode=%s\ncdr_dataset=%s\nld_reference=%s\nsumstats=%s\n' \
         "$DATA_MODE" "$CDR_DATASET" "$LD_NAME" "$SUMSTATS_FILE"
  printf 'short_chain=%s\nburn_in=%s\nseed=%s\nfreq_thresh=%s\nn_sd_range=%s\nrate2pq=%s\n' \
         "$CHAIN_LENGTH" "$BURN_IN" "$SEED" "$FREQ_THRESH" "$N_SD_RANGE" "$RATE2PQ"
  printf 'n_pcs=%s\nmin_group_n=%s\nboot_reps=%s\n' "$N_PCS" "$MIN_GROUP_N" "$BOOT_REPS"
  "$PLINK2" --version
  "$GCTB" 2>&1 | grep -m 1 -i version || true
  # Checksums (fingerprints) of the inputs. The .pgen itself is skipped:
  # hashing ~10 GB takes minutes; its .pvar and .psam identify it.
  sha256sum "lab_data/$SUMSTATS_FILE" work/height.ma work/weights_merged.tsv \
            "lab_data/$GENO_STEM.pvar" "lab_data/$GENO_STEM.psam" \
            lab_data/weights_full/*.snpRes 2>/dev/null || true
} > "$manifest"

# ---- 3. The archive -----------------------------------------------------------------
tar -czf "runs/$run_id.tar.gz" config.sh scripts work results

# ---- 4. Copy it to the bucket, then list it ------------------------------------------
dest="${WORKSHOP_BUCKET%/}/sbayesrc-lab/$run_id.tar.gz"
gcloud "${gflags[@]}" storage cp "runs/$run_id.tar.gz" "$dest"
gcloud "${gflags[@]}" storage ls "$dest"
cat <<'MSG'
Saved to the workspace bucket (the archive stays inside the Workbench).

To download results to your own computer:
  1. Only files in results/ (aggregate tables and figures). Never work/,
     lab_data/, runs/, or the archive.
  2. Open and read each file first: no count of 1-20 people, directly or
     by subtracting two numbers.
  3. JupyterLab file browser -> right-click the file -> Download.

Then STOP YOUR CLOUD APP (Apps tab -> your app -> Stop). A running VM bills
by the hour. Stop keeps the app and its disk; your files will still be here.
MSG
