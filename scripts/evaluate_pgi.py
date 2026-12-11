#!/usr/bin/env python3
"""How well does each PGI predict height, in each genetic-ancestry group?

Run by 06_evaluate.sh.

THE MEASURE: INCREMENTAL R-squared. For each group and each PGI, two
regressions by ordinary least squares (as in Session 1):
    height_z ~ age + female + PC1..PC10              (covariates only)
    height_z ~ PGI_z + age + female + PC1..PC10      (covariates + PGI)
The difference in R-squared is the share of height variance the PGI
explains beyond the covariates: the standard way PGI accuracy is reported.
The PGI is standardized WITHIN each group, so its coefficient reads "SDs of
height per SD of PGI in this group".

UNCERTAINTY: a 95% bootstrap interval. Resample the group's people with
replacement BOOT_REPS times, recompute incremental R2 each time, and take
the 2.5th and 97.5th percentiles. Small groups get wide intervals: that is
the honest picture, not a bug.

WHO IS IN THE ANALYSIS:
  * people with a PGI, a height, age, and recorded Male/Female sex at birth
  * NOT the people on All of Us's relatedness list. Dropping them leaves a
    set in which no two people are closely related, which OLS assumes.
  * grouped by All of Us's predicted genetic ancestry (ancestry_pred):
    afr, amr, eas, eur, mid, sas. These are groupings by genetic
    similarity to reference panels, not race or ethnicity.

WHAT TO EXPECT: the GWAS and the LD reference are both European-ancestry,
so accuracy is highest in the eur group and lower elsewhere, lowest in afr,
where LD patterns differ most from Europeans. SBayesRC vs SBayesR shows
what the annotations add; the SBayesRC paper reports that the gain is
proportionally larger outside the GWAS ancestry.

Outputs (aggregate only):
  results/aou_pgi_evaluation.txt        the table, readable
  results/aou_incr2_by_ancestry.tsv     the same table, tab-separated
  results/aou_incr2_by_ancestry.png     bar chart with 95% intervals

Counts go through count_text() (scripts/counts.py), as in Session 1.
"""
import os
from pathlib import Path

import numpy as np

from counts import start_step, count_text

start_step('06 evaluate')

MIN_GROUP_N = int(os.environ.get('MIN_GROUP_N', '1000'))
BOOT_REPS = int(os.environ.get('BOOT_REPS', '100'))
N_PCS = int(os.environ.get('N_PCS', '10'))
SEED = int(os.environ.get('SEED', '2026'))
GROUP_NAMES = {'afr': 'African', 'amr': 'Admixed American', 'eas': 'East Asian',
               'eur': 'European', 'mid': 'Middle Eastern', 'sas': 'South Asian',
               'other': 'smaller groups, pooled', 'all': 'everyone'}


def read_table(path):
    """Tab-separated table -> (column names, list of rows). A leading # on
    the header (PLINK writes one) is removed."""
    lines = Path(path).read_text().splitlines()
    header = lines[0].lstrip('#').split('\t')
    rows = [line.split('\t') for line in lines[1:] if line.strip()]
    return header, rows


# ---- Read the inputs into dicts keyed by person ID ---------------------------------
# PGI scores: one column per weight set, named <run>_SUM by PLINK.
s_header, s_rows = read_table('work/aou_pgi.sscore')
iid = s_header.index('IID')
score_cols = [(i, name[:-4]) for i, name in enumerate(s_header) if name.endswith('_SUM')
              and name != 'NAMED_ALLELE_DOSAGE_SUM']
score_names = [name for _, name in score_cols]
scores = {row[iid]: [float(row[i]) for i, _ in score_cols] for row in s_rows}

p_header, p_rows = read_table('work/aou_pheno.tsv')
pheno = {row[0]: row for row in p_rows}          # person_id, value, value_z, age, sex

a_header, a_rows = read_table('lab_data/ancestry_preds.tsv')
id_col = a_header.index('research_id') if 'research_id' in a_header else 0
anc_col = a_header.index('ancestry_pred')
pca_col = a_header.index('pca_features')
ancestry, pcs = {}, {}
for row in a_rows:
    ancestry[row[id_col]] = row[anc_col]
    # The PCs are ONE bracketed text string per person: "[-0.01, 0.02, ...]"
    pcs[row[id_col]] = [float(x) for x in row[pca_col].strip('[]').split(',')][:N_PCS]

# The relatedness list: one person ID per line, after a header line.
related = set()
for line in Path('lab_data/relatedness_flagged_samples.tsv').read_text().splitlines():
    first = line.split('\t')[0].strip()
    if first.isdigit():
        related.add(first)

meta = dict(line.split('=', 1) for line in Path('work/pheno_meta.txt').read_text().splitlines())
label = meta.get('label', 'phenotype')

# ---- Assemble the analysis rows ---------------------------------------------------
people = []                                       # (pid, group, y, [covariates], [scores])
n_related, n_incomplete = 0, 0
for pid in sorted(set(scores) & set(pheno) & set(pcs)):
    if pid in related:
        n_related += 1
        continue
    _, _, value_z, age, sex = pheno[pid]
    if value_z == '' or age == '' or sex not in ('Male', 'Female'):
        n_incomplete += 1
        continue
    covariates = [float(age), 1.0 if sex == 'Female' else 0.0] + pcs[pid]
    people.append((pid, ancestry[pid], float(value_z), covariates, scores[pid]))

# ---- Groups: big enough to report on their own, or pooled ----------------------------
sizes = {}
for p in people:
    sizes[p[1]] = sizes.get(p[1], 0) + 1
small = sorted(g for g, n in sizes.items() if n < MIN_GROUP_N)
n_small = sum(sizes[g] for g in small)
note_excluded = ''
if 1 <= n_small <= 20:
    # A pooled group of 1-20 people cannot be shown, and could be worked
    # out by subtracting the other groups from "everyone". So those people
    # are left out of EVERY row, including "everyone".
    people = [p for p in people if p[1] not in small]
    note_excluded = ('People in the smallest groups (pooled count 1-20) are left out of every '
                     'row, so that no count of 1-20 can be derived by subtraction.')


def group_of(p):
    return 'other' if p[1] in small else p[1]


groups = ['all'] + sorted({group_of(p) for p in people} - {'other'})
if any(group_of(p) == 'other' for p in people):
    groups.append('other')


# ---- The regressions -------------------------------------------------------------------
def r2(y, M):
    """R-squared of an OLS fit of y on M plus an intercept."""
    M1 = np.column_stack([np.ones(len(y)), M])
    beta, *_ = np.linalg.lstsq(M1, y, rcond=None)
    resid = y - M1 @ beta
    return 1 - resid.var() / y.var(), beta


def incremental_r2(y, C, s):
    """Incremental R2 of PGI s beyond covariates C, and the PGI coefficient."""
    s = (s - s.mean()) / s.std()                  # standardize within the group
    r2_full, beta = r2(y, np.column_stack([s, C]))
    r2_cov, _ = r2(y, C)
    return r2_full - r2_cov, beta[1]


rng = np.random.default_rng(SEED)
results = []                                      # (group, n, score, incr2, lo, hi, beta)
for group in groups:
    members = [p for p in people if group == 'all' or group_of(p) == group]
    n = len(members)
    y = np.array([p[2] for p in members])
    C = np.array([p[3] for p in members])
    S = np.array([p[4] for p in members])
    # One set of bootstrap resamples per group, shared by every PGI, so the
    # PGIs are compared on the same resampled people.
    draws = [rng.integers(0, n, n) for _ in range(BOOT_REPS)] if n >= MIN_GROUP_N else []
    for k, name in enumerate(score_names):
        if n < MIN_GROUP_N:
            results.append((group, n, name, None, None, None, None))
            continue
        est, beta = incremental_r2(y, C, S[:, k])
        boot = [incremental_r2(y[d], C[d], S[d, k])[0] for d in draws]
        lo, hi = np.percentile(boot, [2.5, 97.5]) if boot else (np.nan, np.nan)
        results.append((group, n, name, est, lo, hi, beta))

# ---- Report ------------------------------------------------------------------------------
eur = {r[2]: r[3] for r in results if r[0] == 'eur' and r[3] is not None}
head = f"{'group':<30}{'N':>9}  {'PGI':<16}{'incr. R2':>9}{'95% interval':>18}{'beta':>8}{'vs eur':>8}"
out = [f'PGI accuracy: {label} (z) ~ PGI_z + age + female + PC1-PC{N_PCS}, unrelated people',
       f'Dropped: on the relatedness list {count_text(n_related, "dropped: related")}; '
       f'missing height/age or sex not M/F {count_text(n_incomplete, "dropped: incomplete")}',
       '', head, '-' * len(head)]
tsv = ['group\tN\tpgi\tincremental_R2\tci_low\tci_high\tbeta_PGI_z\trelative_to_eur']
for group, n, name, est, lo, hi, beta in results:
    n_text = count_text(n, f'analysis N, group {group}')
    # In the .tsv, an exact count is written as plain digits (no commas), so
    # that step 07's disclosure check can read and test it.
    n_cell = str(n) if n_text.replace(',', '').isdigit() else n_text
    gname = f'{group} ({GROUP_NAMES.get(group, group)})'
    if est is None:
        out.append(f'{gname:<30}{n_text:>9}  {name:<16}{"too few people to estimate":>43}')
        tsv.append(f'{group}\t{n_cell}\t{name}\t\t\t\t\t')
        continue
    rel = f'{est / eur[name]:.2f}' if name in eur and eur[name] > 0 else ''
    out.append(f'{gname:<30}{n_text:>9}  {name:<16}{est:>9.4f}   [{lo:.4f}, {hi:.4f}]{beta:>8.3f}{rel:>8}')
    tsv.append(f'{group}\t{n_cell}\t{name}\t{est:.5f}\t{lo:.5f}\t{hi:.5f}\t{beta:.4f}\t{rel}')
out += ['',
        'incr. R2: share of height variance explained by the PGI beyond the covariates.',
        'vs eur: incremental R2 relative to the eur group (1.00 = as accurate as in eur).',
        f'95% interval: bootstrap, {BOOT_REPS} resamples. beta: SD of height per SD of PGI.',
        'Association in a sample of unrelated people: not a causal effect, and not a',
        'within-family estimate.']
if note_excluded:
    out += ['', note_excluded]
if meta.get('id', 'height') != 'height':
    out += ['', f'NOTE: the weights are for HEIGHT and the outcome is {label}: a cross-trait check.']
Path('results/aou_pgi_evaluation.txt').write_text('\n'.join(out) + '\n')
Path('results/aou_incr2_by_ancestry.tsv').write_text('\n'.join(tsv) + '\n')
print('\n'.join(out))

# ---- The figure: grouped bars with 95% intervals ----------------------------------------
# One bar per PGI within each group. Colors follow the PGI (the same PGI is
# the same color in every group); a legend names them; the exact numbers
# are in the .txt/.tsv tables beside the figure.
import matplotlib
matplotlib.use('Agg')                             # draw to a file; no screen needed
import matplotlib.pyplot as plt

COLORS = {'sbayesrc_full': '#257de0', 'sbayesr_full': '#f47230', 'sbayesrc_short': '#00b894'}
LABELS = {'sbayesrc_full': 'SBayesRC (full chain)', 'sbayesr_full': 'SBayesR, no annotations (full chain)',
          'sbayesrc_short': 'SBayesRC (your short chain)'}
shown = [g for g in groups if any(r[0] == g and r[3] is not None for r in results)]
width = 0.8 / len(score_names)
fig, ax = plt.subplots(figsize=(8, 4.2), dpi=150)
for k, name in enumerate(score_names):
    xs, ys, errs = [], [], [[], []]
    for i, group in enumerate(shown):
        r = next(r for r in results if r[0] == group and r[2] == name)
        xs.append(i - 0.4 + width * (k + 0.5))
        ys.append(r[3])
        errs[0].append(r[3] - r[4])
        errs[1].append(r[5] - r[3])
    ax.bar(xs, ys, width=width - 0.02, color=COLORS.get(name, '#888888'), label=LABELS.get(name, name),
           edgecolor='white', linewidth=1)
    ax.errorbar(xs, ys, yerr=errs, fmt='none', ecolor='#191919', elinewidth=1, capsize=2)
ax.set_xticks(range(len(shown)))
ax.set_xticklabels([f'{g}\n{GROUP_NAMES.get(g, g)}' for g in shown], fontsize=8, color='#191919')
ax.set_ylabel('Incremental R²', color='#191919')
ax.set_title(f'{label}: PGI accuracy by genetic-ancestry group (unrelated people)',
             fontsize=10, loc='left', color='#191919')
ax.set_ylim(bottom=0)
ax.grid(axis='y', color='#e6e6e6', linewidth=0.8)
ax.set_axisbelow(True)
for side in ('top', 'right'):
    ax.spines[side].set_visible(False)
for side in ('left', 'bottom'):
    ax.spines[side].set_color('#999999')
ax.tick_params(colors='#666666')
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig('results/aou_incr2_by_ancestry.png')
print('\nWrote results/aou_pgi_evaluation.txt, results/aou_incr2_by_ancestry.tsv and .png')
print('Next: bash scripts/07_save_run.sh')
