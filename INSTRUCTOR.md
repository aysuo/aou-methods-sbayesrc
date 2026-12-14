# Instructor preparation: Session 2 (SBayesRC)

A checklist from "no All of Us access yet" to "ready to teach", in the order
the work has to happen. Times are rough. Items marked **VERIFY** are things
this repository assumes but that have not yet been run on the platform: the
rehearsal (phase D) is where each gets confirmed or fixed.

---

## Phase A: access (start 4-6 weeks ahead)

Nothing else can start until this is done, for you **and for every
participant**.

1. **Register** at researchallofus.org (Researcher Workbench). Your
   institution must have a Data Use and Registration Agreement that
   **includes the Controlled Tier**; the Register page lets you check.
   Genomic data are only in the Controlled Tier.
2. **Complete the trainings and agreements** the Workbench asks for
   (identity verification, Responsible Conduct of Research training for the
   Registered and Controlled Tiers, the Data User Code of Conduct). Your
   $300 initial credits expire 365 days after you get access.
3. **Tell participants now** that they need their own Controlled Tier
   access before the session, and to register for Researcher Workbench 2.0
   with the email address you will share the workspace with. Anyone without
   access yet needs weeks, not days.
4. **Decide who pays.** Every workspace is tied to a billing pod, and
   **the pod cannot be changed after the workspace is created** (you would
   have to duplicate the workspace). Two options:
   - your initial credits (`user-pod-<username>-XXXX`): $300, and every
     collaborator's compute in the workspace is charged to the workspace
     *creator's* credits. Thirty VMs for an hour plus your prep can use a
     real share of that.
   - a billing pod linked to a grant's Google Cloud billing account
     (preferred for a workshop). Set it up first, following the All of Us
     support article on adding your own billing pod.
   Ask Jeffrey Swigert (Session 1) which he used, how long his
   chromosome-22 subset took, whether the All of Us dataset was mounted on
   the VM, and whether VMs could download from the internet.

## Phase B: workspace, bucket, repository (3 weeks ahead)

The Session 1 workspace no longer exists, so everything is made fresh.

5. **Create the workspace.** Researcher Workbench 2.0 -> **+ New workspace**:
   - *Workspace name*: e.g. `SSGAC methods workshop 2`
   - *Pod*: the one chosen in step 4 (permanent)
   - *Group policy*: "No, don't apply policy" (adding the data collection
     applies the right one)
   - *Region*: us-central1 (All of Us data are only there)
   - *Summary*: **public** on the Research Project Directory; describe the
     workshop (teaching PGI construction with SBayesRC on height).
   Then **Create workspace** (takes a few minutes).
6. **Add the Controlled Tier data.** Resources tab -> **Data from Catalog**
   -> "All of Us Controlled Tier" -> select the v9 CDR (C2025Q4R6) -> review
   the policies, answer the Researcher Use Statement Questions, confirm ->
   **Add to your workspace**. Write the public workspace description when
   asked.
7. **Create the bucket.** Resources tab -> **+ New resource** -> **New Cloud
   Storage bucket** -> Resource ID e.g. `workshop-data`, keep the suggested
   bucket name -> **Create bucket**. Open its details and copy the bucket
   name: with `gs://` in front, that is `WORKSHOP_BUCKET` (the prep scripts
   upload to it). On every VM of the workspace the bucket also appears as
   the folder `~/workspace/<Resource ID>`; the lab's steps read the inputs
   there (check with `ls ~/workspace` in a JupyterLab terminal). The workspace's
   Google project (Overview -> Workspace details) is `BILLING_PROJECT`.
   Collaborators can use the bucket automatically; deleting the workspace
   deletes it.
8. **Add participants**, once they have Controlled Tier access: workspace
   menu -> **Share** -> their Workbench email -> role **Writer** (they can
   start apps and run analyses but cannot share the workspace onward;
   only Owners can share). Add co-instructors as **Owner**. The email must
   be the one they registered with, or the share fails.
9. **GitHub.** Push this repository to `github.com/aysuo/aou-sbayesrc-lab`
   (public, like Session 1's, so participants can clone without signing
   in). Then on a Workbench VM: `git clone`, `cp config.example.sh
   config.sh`, fill it in.

## Phase C: stage the inputs (2 weeks ahead)

All on a Workbench JupyterLab VM, from the repo root. Each script says at
the top what it needs and how long it takes.

10. **Public inputs: GCTB, LD reference, annotations, summary statistics,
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
11. **The genotype subset (the long job: run overnight).** Test one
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
   `genotypes/hm3_autosomes.{pgen,pvar,psam}`, ~1 million variants, 1
   person in 10. Write down the variant count and the file sizes. Then
   `rm -r prep_work`.
12. **The full-length weights.**
    ```bash
    bash scripts/00_setup.sh
    bash scripts/02_format_sumstats.sh     # (not 01: it checks for these weights)
    GCTB_THREADS=8 bash scripts/prep/run_full_sbayes.sh
    ```
    SBayesRC and SBayesR, 3000 iterations each (~50 min each on 4 threads).
    Autostop 3 hours. Write down `hsq` from each `.parRes` and the run times.

## Phase D: rehearse (1 week ahead)

13. **Run the whole lab as a participant**, on a fresh n1-standard-8 VM
    with a 100 GB disk, from a fresh clone:
    ```bash
    bash scripts/prep/time_run.sh
    ```
    It runs steps 00-07 in order (step 03 in the foreground) and writes a
    timing table to `results/step_times.txt`.
14. **Tune the short chain.** Step 03 (impute + short chain) must finish
    while you teach step 04 and the SBayesRC slides: aim for 10 minutes or
    less. If 300 iterations takes longer, lower `CHAIN_LENGTH` in
    `scripts/analysis_settings.sh` (burn-in about a third of it), commit,
    and push: participants get it with `git pull` or a fresh clone.
15. **Record the numbers you will quote**: the QC table, the share of
    LD-reference SNPs present, the step-05 match count (aim for >90% of
    weights matched), the step-06 table. These are what participants should
    see; a different match count on the day means something is wrong.
16. **Check each VERIFY item** and fix what differs:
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
17. **Disclosure.** Run step 07 and read every file in `results/`. The
    slides will show step-06 numbers: they are aggregate statistics, but the
    All of Us dissemination policy applies to anything shown outside the
    Workbench. Session 1's slides note the program's 2-week notice for
    publications and presentations; check whether that covers the workshop.

## Phase E: slides and the day

18. **Slides.** Session 1's pattern: for each step, a slide on what it does,
    then a "Run it" slide with the commands. Plus about 8 minutes on the
    model, timed to run while step 03 computes: marginal vs joint effects,
    LD, the mixture prior, how annotations enter, MCMC and burn-in.
19. **Suggested hour** (adjust after rehearsal):

    | Time | Step | Notes |
    |---|---|---|
    | before | start VMs | participants start their app as they join |
    | 0:00 | intro, data rules recap | Session 1's rules slide, shortened |
    | 0:05 | step 0 | clone, config, setup |
    | 0:10 | step 1 | check inputs (seconds); explain each input |
    | 0:14 | step 2 | the QC table: why per-SNP N matters |
    | 0:18 | step 3 | start the run |
    | 0:19 | SBayesRC slides | while GCTB runs |
    | 0:27 | step 4 | phenotype (familiar from Session 1) |
    | 0:31 | step 3 status, step 5 | the weights: hsq, PIP, short vs full chain |
    | 0:38 | step 6 | the portability figure; discussion |
    | 0:50 | step 7 | save, download, stop |
    | 0:54 | questions | |

20. **On the day**, before you start: `bash scripts/01_check_inputs.sh`
    from a participant account, to confirm participants can read every
    input.
