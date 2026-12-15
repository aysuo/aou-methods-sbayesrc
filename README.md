# Statistical genetics on All of Us: Session 2

A one-hour, step-by-step lab on **building a polygenic index (PGI) with
SBayesRC** and testing it on **All of Us v9 Controlled Tier data**
(Controlled Tier access required). It follows
[Session 1](https://github.com/jeffreyswigert/aou-statgen-lab): same
layout, same habits (one script per step, your workspace's settings in
`config.sh`, person-level files in `work/`, a disclosure check before
anything leaves). Each step is one script:

| Step | What it does | Script |
|---|---|---|
| 0 | Check tools and settings; copy in GCTB | `scripts/00_setup.sh` |
| 1 | Check the inputs and look at them: height GWAS summary statistics, LD reference, annotations, genome-wide genotypes, ancestry and relatedness files, the pre-run full-length weights. Nothing is copied here: the steps read them where they are, in the buckets mounted on your VM (only step 5 copies the genotypes, to score them faster)  | `scripts/01_check_inputs.sh` |
| 2 | Turn the summary statistics into GCTB's `.ma` format, and QC them as the SBayesRC authors' `tidy()` does | `scripts/02_format_sumstats.sh` |
| 3 | Run SBayesRC (impute, then a short MCMC chain) in the background | `scripts/03_run_sbayesrc.sh` |
| 4 | Build the height phenotype from the CDR (BigQuery), while step 3 runs | `scripts/04_build_phenotype.sh` |
| 5 | Inspect the SBayesRC output; make three PGIs on All of Us genotypes | `scripts/05_score_pgi.sh` |
| 6 | Incremental R² of each PGI, by genetic-ancestry group, unrelated people | `scripts/06_evaluate.sh` |
| 7 | Check `results/`, write a manifest, archive the run (kept on your VM) | `scripts/07_save_run.sh` |

`COMMANDS.txt` lists every command used in the lab, in order, with a note on
each, to copy and paste from. `INSTRUCTOR.md` is the preparation checklist
(access, workspace, staging the inputs, rehearsal).

Every script is written to be read: each step has a comment saying what it
does, why, and what the same step looks like in your own project.

The lab uses **bash** to run the programs (GCTB, PLINK 2, BigQuery, cloud
copies) and **R** for everything that handles tables: summary-statistics
QC, the phenotype, the regressions, the figure, and the disclosure checks.
The only R package needed is `data.table`; step 0 installs it if the VM
lacks it. (Session 1 used Python for these parts; the R scripts here are
translations of its helpers and give identical output.)

## What SBayesRC is, and what it needs

A GWAS reports each SNP's *marginal* effect: its association with the trait
on its own, which also carries the effects of every SNP in linkage
disequilibrium (LD) with it. A PGI needs *joint* effects. SBayesRC
(Zheng et al. 2024) estimates them from three public inputs, with no
individual-level data:

1. **GWAS summary statistics**: here, height in European-ancestry samples
   (Yengo et al. 2022, excluding 23andMe).
2. **An LD reference**: SNP correlations in a reference sample, stored as the
   eigen-decomposition of each of ~600 LD blocks. Here: `ukbEUR_HM3`, ~1
   million HapMap3 SNPs in 20,000 unrelated European-ancestry UK Biobank
   participants, from the SBayesRC authors.
3. **Functional annotations**: 96 per-SNP annotations (BaselineLD v2.2:
   coding, conserved, promoter, ...). They shift each SNP's prior chance
   of having an effect, and of having a large one.

It fits all SNPs jointly by MCMC. The output is one weight per SNP. All of
Us data enter only at steps 4-6: we make PGIs for All of Us participants
and measure how much height variance the PGI explains.

## Quick start (on your All of Us Workbench VM)

Run the commands below **one at a time**, in order, and wait for each to
finish before starting the next.

**1. Start a cloud environment.** In the Session 2 workshop workspace: Apps tab ->
New app instance -> JupyterLab (standard VM, n1-standard-8 = 8 CPUs /
30 GB, **100 GB disk**, autostop 1 hour). When it is running, open it and
start a Terminal from the Launcher.

**2. Get the code and fill in the settings.**

```bash
git clone https://github.com/aysuo/aou-methods-sbayesrc.git
cd aou-methods-sbayesrc
cp config.example.sh config.sh
nano config.sh
```

Fill in the two values marked `FILL ME` (the instructor shows both; this is a
new workspace, so they differ from Session 1's): `WORKSHOP_BUCKET`
(Resources tab -> the Cloud Storage bucket -> its name, with `gs://` in
front) and `BILLING_PROJECT` (Overview page -> Workspace details -> Google
project).The steps read the inputs where they are, in the bucket's
mounted folder under `~/workspace/`, which `config.sh` finds by itself.
The one exception is the genotype file, which step 5 copies to your VM
first: PLINK reads it in many small pieces, which is slow through the
mount. Save and exit nano:
`Ctrl-O`, `Enter`, `Ctrl-X` (or `Ctrl-X`, `Y`, `Enter`).

The analysis choices (MCMC chain length, QC thresholds, number of PCs,
...) are the same for everyone and live in `scripts/analysis_settings.sh`,
which is in git. Leave that file alone; to try another value for one run,
type it before the command, e.g. `N_PCS=0 bash scripts/06_evaluate.sh`.

**3. Run the steps**, one at a time:

```bash
bash scripts/00_setup.sh            # last line: Setup check passed.
bash scripts/01_check_inputs.sh
bash scripts/02_format_sumstats.sh
bash scripts/03_run_sbayesrc.sh     # starts in the background; returns at once
bash scripts/04_build_phenotype.sh
bash scripts/03_run_sbayesrc.sh status
bash scripts/05_score_pgi.sh
bash scripts/06_evaluate.sh
bash scripts/07_save_run.sh
```

If your short SBayesRC chain has not finished when you reach step 5, step 5
makes PGIs using pre-obtained weights and says so; re-run steps 5 and 6 when it
has.

When you finish, stop the app (Apps tab -> your app -> Stop).

## What the steps compare

Step 5 scores up to three sets of weights in one pass:

| PGI | Weights | What it shows |
|---|---|---|
| `sbayesrc_full` | SBayesRC, 3000 iterations (pre-run) | the method as published |
| `sbayesr_full` | SBayesR: same LD reference and chain, **no annotations** (pre-run) | what the annotations add |
| `sbayesrc_short` | SBayesRC, your 300-iteration chain | what a too-short MCMC chain costs |

Step 6 reports, for each PGI and each genetic-ancestry group, the
incremental R² beyond age, sex, and 10 PCs, with a bootstrap 95% interval,
and the ratio to the European-ancestry group. Expect the highest accuracy
in `eur` (the GWAS and the LD reference are European-ancestry) and the
lowest in `afr`. The workshop does not analyse the Admixed American (`amr`)
group (All of Us rules): it is not in the genotype file, and step 6 drops
it before anything else.

## Folders

| Folder | Contents | Leaves the Workbench? |
|---|---|---|
| `work/` | person-level files (phenotype, PGIs) and your GCTB run | No |
| `results/` | aggregate tables and figures | Yes, after step 7's check passes and you review each file |
| `runs/` | archive of each run (stays on your VM) | No |
| `tools/` | the GCTB program copied in by step 0 | No |

All four are listed in `.gitignore`, so git never commits them.

## Data use rules, and how the code follows them

The same rules and the same checks as Session 1 (see its README for the
full text):

- **Participant-level data stays in the Workbench.** Person-level files are
  written only to `work/`, and the inputs are read in the workspace's
  own buckets.
- **No participant count of 1–20 may be shared**, directly or by
  calculation. Counts print exactly, and counts of 1–20 print as `<=20`.
  Step 7 runs `scripts/check_disclosure.R` and `scripts/check_counts.R`
  and stops on a finding. Genetic-ancestry groups too small to report
  separately (`MIN_GROUP_N`) are pooled; if the pool itself would be 1–20
  people, they are left out of every row, including "everyone", so no row
  can be subtracted from another to reveal them.
- **Downloads are monitored.** Download only files in `results/`.
- **Code on GitHub may not contain participant data or counts under 20.**

SBayesRC's own outputs (SNP weights, heritability, annotation enrichments)
are computed from public summary statistics and contain no participant data.

## Where the inputs come from

| Input | Source | Licence / terms |
|---|---|---|
| Height GWAS, EUR, excl. 23andMe | GIANT consortium data files: `GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR.gz`. Yengo et al. (2022), *Nature* 610:704–712, [doi:10.1038/s41586-022-05275-y](https://doi.org/10.1038/s41586-022-05275-y) | public; cite the paper |
| LD reference `ukbEUR_HM3`, annotations `annot_baseline2.2` | SBayesRC resources, [gctbhub.cloud.edu.au](https://gctbhub.cloud.edu.au/software/gctb/). Zheng et al. (2024), *Nat Genet* 56:767–777, [doi:10.1038/s41588-024-01704-y](https://doi.org/10.1038/s41588-024-01704-y) | public; cite the paper |
| GCTB 2.5.5 | [gctbhub.cloud.edu.au/software/gctb](https://gctbhub.cloud.edu.au/software/gctb/) | cite Zeng et al. / Zheng et al. |
| HapMap3 variant map (GRCh38 positions) | LDpred2 `map_hm3.rds` (figshare file 36360900, linked from the [LDpred2 tutorial](https://privefl.github.io/bigsnpr/articles/LDpred2)); column `pos_hg38` | cite Privé et al. (LDpred2) |
| Genotypes | All of Us v9 srWGS ACAF threshold callset, HapMap3 subset, , then Europeans thinned to 1 in 40 and the `amr` group left out (`scripts/prep/make_genome_subset.sh`, `scripts/prep/thin_genotypes.sh`) | All of Us Data Use Agreement |
| Ancestry, relatedness | All of Us v9 auxiliary files (`ancestry_preds.tsv`, `relatedness_flagged_samples.tsv`) | All of Us Data Use Agreement |

## After session

- Let your own chain run longer and watch it approach the full run:
  `CHAIN_LENGTH=1000 BURN_IN=300 WAIT=1 bash scripts/03_run_sbayesrc.sh`,
  then steps 5 and 6.
- `N_PCS=0 bash scripts/06_evaluate.sh`: no PCs at all. Watch the "all"
  row change most: that is population structure.
- Another trait: download its summary statistics, add its column names to
  `COLUMN_NAMES` in `scripts/format_sumstats.R` if needed, set
  `SUMSTATS_FILE`, and run steps 2-6 (step 4 with a matching `PHENO`).
- Use `ukbEUR_Imputed` (7 million SNPs) for a more accurate PGI: about 74 GB
  of memory and 8 hours; a large VM, not a class VM.

## Scope

One GWAS ancestry, one LD reference, and a 1-in-10 sample of All of Us. The
regression is OLS on unrelated people, so the PGI coefficient is a
population association, not a within-family (direct genetic) effect.
Multi-ancestry methods (SBayesRC-multi, PRS-CSx) that combine GWAS from
several ancestries are the natural next step for the portability gap that
step 6 shows.
