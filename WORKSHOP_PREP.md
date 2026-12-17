# Workshop preparation: Session 2 (SBayesRC) 
> [!WARNING]
> **Participants: do not run anything in this file.** It records how I
> prepared the workshop before class: the workspace, the inputs in the
> workshop bucket, the genotype file and the full-length SBayesRC runs.
> Some of these steps take hours, and some overwrite files in the bucket
> that everyone in the workshop reads from. Everything you need is already
> there. For the workshop itself, follow the [README](README.md) and
> [COMMANDS.txt](COMMANDS.txt).

## Phase A: workspace, bucket, repository

The Session 1 workspace no longer exists, so everything is made fresh.

1. **Create the workspace.** Researcher Workbench 2.0 -> **+ New workspace**:
   - *Workspace name*
   - *Pod*:
   - *Group policy*: "No, don't apply policy" (adding the data collection
     applies the right one)
   - *Region*: us-central1 (All of Us data are only there)
   - *Summary*: **public** on the Research Project Directory; describe the
     workshop (teaching PGI construction with SBayesRC on height).
   Then **Create workspace** (takes a few minutes).
2. **Add the Controlled Tier data.** Resources tab -> **Data from Catalog**
   -> "All of Us Controlled Tier" -> select the v9 CDR (C2025Q4R6) -> review
   the policies, answer the Researcher Use Statement Questions, confirm ->
   **Add to your workspace**. Write the public workspace description when
   asked.
3. **Create the bucket.** Resources tab -> **+ New resource** -> **New Cloud
   Storage bucket** -> Resource ID e.g. `workshop-data`, keep the suggested
   bucket name -> **Create bucket**. Open its details and copy the bucket
   name: with `gs://` in front, that is `WORKSHOP_BUCKET` (the prep scripts
   upload to it). On every VM of the workspace the bucket also appears as
   the folder `~/workspace/<Resource ID>`; the lab's steps read the inputs
   there (check with `ls ~/workspace` in a JupyterLab terminal). The workspace's
   Google project (Overview -> Workspace details) is `BILLING_PROJECT`.
   Collaborators can use the bucket automatically; deleting the workspace
   deletes it.
4. **Add participants**, once they have Controlled Tier access: workspace
   menu -> **Share** -> their Workbench email -> role **Writer** (they can
   start apps and run analyses but cannot share the workspace onward;
   only Owners can share). Add anyone co-teaching as **Owner**. The email must
   be the one they registered with, or the share fails.
5. **GitHub.** Push this repository to `github.com/aysuo/aou-methods-sbayesrc`
   (public, like Session 1's, so participants can clone without signing
   in). Then on a Workbench VM: `git clone`, `cp config.example.sh
   config.sh`, fill it in.

## Phase B: stage the inputs 

All on a Workbench JupyterLab VM, from the repo root. Each script says at
the top what it needs and how long it takes.

6. **Public inputs: GCTB, LD reference, annotations, summary statistics,
    HapMap3 list.**
   ```bash
   bash scripts/prep/stage_resources.sh
   ```
   Downloads from gctbhub.cloud.edu.au, the GIANT site and figshare, cuts
   the annotation file down to the LD reference's SNPs, checks that
   LDpred2's HapMap3 map has GRCh38 positions (the printed columns must
   include `pos_hg38`), and uploads everything to
   `$WORKSHOP_BUCKET/sbayesrc_workshop/` with `gcloud`. **VERIFY** that the VM can reach
   those sites; if a download fails or comes back empty, the script says
   which file to download in your browser and where to upload it. Write
   down the size of the LD reference folder.
7. **The genotype subset (the long job: run overnight).** Test one
   chromosome, then run all 22:
   ```bash
   time CHROMS=22 bash scripts/prep/make_genome_subset.sh
   bash scripts/prep/make_genome_subset.sh
   ```
   It reads All of Us's files in the mounted dataset, at `ACAF_DIR` in
   `config.sh` (the v9 ACAF pgen folder by default), and builds the
   per-chromosome files in `prep_work/`. 8+ CPUs, 200 GB disk, **autostop
   off** (reading through the mount looks idle). It is resumable:
   re-running skips finished chromosomes. Output, uploaded to the bucket:
   `genotypes/hm3_autosomes.{pgen,pvar,psam}`, ~1 million variants, up to
   3,000 unrelated people from each ancestry group (afr, amr, eas, eur,
   mid, sas), chosen at random once at the start
   (`scripts/prep/choose_people.R`, which prints each group's numbers).
   Write down the variant count and the file sizes, and re-time step 05.
   Then `rm -r prep_work`. If a genotype file is already in the bucket,
   rebuild with `FORCE=1 bash scripts/prep/make_genome_subset.sh`.
   
9. **The full-length weights.**
    ```bash
    bash scripts/00_setup.sh
    bash scripts/02_format_sumstats.sh     # (not 01: it checks for these weights)
    GCTB_THREADS=8 bash scripts/prep/run_full_sbayes.sh
    ```
    SBayesRC and SBayesR, 3000 iterations each (~50 min each on 4 threads).
    Autostop 3 hours. Write down `hsq` from each `.parRes` and the run times.

## Phase C: rehearse

9. **Run the whole lab as a participant**, on a fresh n1-standard-8 VM
    with a 100 GB disk, from a fresh clone:
    ```bash
    bash scripts/prep/time_run.sh
    ```
    It runs steps 00-07 in order (step 03 in the foreground) and writes a
    timing table to `results/step_times.txt`.
10. **Tune the short chain.** Step 03 (impute + short chain) must finish
    while you teach step 04 and the SBayesRC slides: aim for 10 minutes or
    less. If 100 iterations takes longer, lower `CHAIN_LENGTH` in
    `scripts/analysis_settings.sh` (burn-in about a third of it), commit,
    and push: participants get it with `git pull` or a fresh clone.
11. **Record the numbers you will quote**: the QC table, the share of
    LD-reference SNPs present, the step-05 match count (aim for >90% of
    weights matched), the step-06 table. These are what participants should
    see; a different match count on the day means something is wrong.
12. **Check each VERIFY item** and fix what differs:
    - `relatedness_flagged_samples.tsv` and `ancestry_preds.tsv` paths in
      v9 (step 01 reports any file that is missing; set `REL_FILE` or
      `ANC_FILE` in `config.example.sh`).
    - On a participant's VM, step 00 finds the mounted
      `~/workspace/*/sbayesrc_workshop` folder and step 01 finds every
      input in it. Participants only read from the bucket; nothing they
      run writes to it.
    - GCTB output file names: `.snpRes`/`.parRes` columns (read by name, so
      robust) and the annotation-enrichment file (step 05 looks for
      `*nrich*`; if GCTB 2.5.5 names it differently, adjust the glob in
      `scripts/prepare_weights.R`).
    - `plink2` on the VM image (step 00 copies one from the bucket if not).
    - How GCTB treats LD-reference SNPs with no annotation row (if
      `stage_resources.sh` reported any): the SBayesRC R package gives
      them all-zero annotations; check GCTB's log says the same.
    - R and its `data.table` package on the VM image. Step 00 installs
      `data.table` from CRAN if it is missing; if the VM cannot reach CRAN,
      ask All of Us support which R packages the JupyterLab image includes.
    - Step-06 group sizes in the 1-in-10 sample: `eas`, `sas`, and `mid`
      may fall below `MIN_GROUP_N` (1000) and be pooled.
13. **Disclosure.** Run step 07 and read every file in `results/`. The
    slides will show step-06 numbers: they are aggregate statistics, but the
    All of Us dissemination policy applies to anything shown outside the
    Workbench. Session 1's slides note the program's 2-week notice for
    publications and presentations; check whether that covers the workshop.
14. **On the day**, before you start: `bash scripts/01_check_inputs.sh`
    from a participant account, to confirm participants can read every
    input.
