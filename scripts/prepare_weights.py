#!/usr/bin/env python3
"""Look at the SBayesRC output, then line up the weight sets for scoring.

Run by 05_score_pgi.sh. Reads up to three GCTB runs:
    sbayesrc_full    lab_data/weights_full/height_sbrc_full.*   (instructor; 3000 iterations)
    sbayesr_full     lab_data/weights_full/height_sbr_full.*    (instructor; no annotations)
    sbayesrc_short   work/height_sbrc_short.*                    (yours; short chain)
and writes
    results/weights_summary.txt   what each run estimated, and how alike they are
    work/weights_merged.tsv       one row per SNP: SNP, A1, then one weight
                                  column per run (0 where a run has no weight)

WHAT IS IN A .snpRes FILE. One row per SNP. The columns used here:
    Name      the SNP's rsID
    A1        the allele the effect refers to (the "effect allele")
    A1Effect  the JOINT effect of one more copy of A1: the PGI weight
    PIP       posterior inclusion probability: the share of MCMC draws in
              which this SNP had a non-zero effect
Columns are found by name, so a GCTB version that reorders them still works.

WHAT IS IN A .parRes FILE. One row per model parameter, with its posterior
mean and SD. hsq is the SNP heritability: the share of height variance the
SNPs explain jointly, as estimated from the summary statistics.

HOW TO READ THE COMPARISON. If your short chain had converged, its weights
would correlate almost perfectly with the full chain's. They will not: 200
kept draws are too few for SNPs whose effect is small and uncertain. Step 06
shows how much that costs in prediction. SBayesRC vs SBayesR is the
contribution of the annotations.

These are SNP counts and model estimates, not participant data.
"""
import glob
import math
from pathlib import Path

RUNS = [
    ('sbayesrc_full', 'lab_data/weights_full/height_sbrc_full'),
    ('sbayesr_full', 'lab_data/weights_full/height_sbr_full'),
    ('sbayesrc_short', 'work/height_sbrc_short'),
]


def find(header, spellings, path):
    for name in spellings:
        if name in header:
            return header.index(name)
    raise SystemExit(f'{path}: none of {spellings} among the columns {header}')


def read_snpres(path):
    """SNP -> (A1, A2, effect, PIP or None)."""
    with open(path) as f:
        header = f.readline().split()
        i_snp = find(header, ['Name', 'SNP', 'ID'], path)
        i_a1 = find(header, ['A1'], path)
        i_a2 = find(header, ['A2'], path)
        i_eff = find(header, ['A1Effect', 'BETA', 'Effect', 'b'], path)
        i_pip = None
        for name in ('PIP', 'PEP'):
            if name in header:
                i_pip = header.index(name)
        out = {}
        for line in f:
            fields = line.split()
            pip = float(fields[i_pip]) if i_pip is not None else None
            out[fields[i_snp]] = (fields[i_a1], fields[i_a2], float(fields[i_eff]), pip)
    return out


def read_parres(path):
    """Parameter name -> (mean, sd), for every row that has two numbers."""
    pars = {}
    if not Path(path).exists():
        return pars
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if len(fields) >= 3:
            try:
                pars[fields[0]] = (float(fields[1]), float(fields[2]))
            except ValueError:
                pass                                # the header line, or a text row
    return pars


def correlation(x, y):
    """Pearson correlation of two equal-length lists of numbers."""
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy)


# ---- Read whichever runs exist ---------------------------------------------------
weights, pars = {}, {}
for name, prefix in RUNS:
    if Path(prefix + '.snpRes').exists():
        weights[name] = read_snpres(prefix + '.snpRes')
        pars[name] = read_parres(prefix + '.parRes')
    elif name == 'sbayesrc_short':
        print('Your short SBayesRC run has not finished yet; scoring the two instructor runs.')
        print('  (bash scripts/03_run_sbayesrc.sh status, then re-run this step when it is done)')
    else:
        raise SystemExit(f'Missing {prefix}.snpRes. Run: bash scripts/01_fetch_inputs.sh')
names = list(weights)

# ---- What each run estimated ------------------------------------------------------
out = ['SBayesRC output: what each run estimated', '',
       f'{"run":<16}{"SNPs":>10}{"hsq (SD)":>18}{"PIP > 0.9":>12}{"sum of PIP":>12}']
for name in names:
    w = weights[name]
    hsq = pars[name].get('hsq') or pars[name].get('Hsq')
    hsq_text = f'{hsq[0]:.3f} ({hsq[1]:.3f})' if hsq else 'n/a'
    pips = [v[3] for v in w.values() if v[3] is not None]
    high = sum(1 for p in pips if p > 0.9) if pips else 'n/a'
    total = f'{sum(pips):,.0f}' if pips else 'n/a'
    out.append(f'{name:<16}{len(w):>10,}{hsq_text:>18}{high:>12}{total:>12}')
out += ['',
        'hsq: SNP heritability. PIP > 0.9: SNPs the model is fairly sure have an effect.',
        'Sum of PIP: roughly, how many SNPs the model thinks carry an effect.', '']

# ---- How alike are the weights? ---------------------------------------------------
# Compare on the SNPs two runs share, with the effects on the same allele:
# if run B's A1 is run A's A2, B's effect is flipped (multiplied by -1).
def aligned_effect(base, other, snp):
    a1, a2, eff, _ = other[snp]
    if a1 == base[snp][0]:
        return eff
    if a1 == base[snp][1] and a2 == base[snp][0]:
        return -eff
    return None

out.append('Correlation of the weights between runs (shared SNPs):')
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        a, b = weights[names[i]], weights[names[j]]
        xs, ys = [], []
        for snp in a.keys() & b.keys():
            e = aligned_effect(a, b, snp)
            if e is not None:
                xs.append(a[snp][2])
                ys.append(e)
        out.append(f'  {names[i]:<16} vs {names[j]:<16} r = {correlation(xs, ys):.3f}   ({len(xs):,} SNPs)')

# ---- Which annotations mattered (instructor's full run) ---------------------------
# GCTB writes per-annotation results to files next to .snpRes; the exact
# file names and columns differ between versions, so this looks for any
# file with "Enrich" in its name and shows its top rows by the Mean column.
for path in sorted(glob.glob('lab_data/weights_full/height_sbrc_full*nrich*')):
    lines = Path(path).read_text().splitlines()
    header = lines[0].split()
    if 'Mean' not in header:
        continue
    i_mean = header.index('Mean')
    body = []
    for line in lines[1:]:
        fields = line.split()
        try:
            body.append((float(fields[i_mean]), line))
        except (ValueError, IndexError):
            pass
    body.sort(reverse=True)
    out += ['', f'Top 10 rows of {Path(path).name}, by Mean (heritability enrichment per SNP;',
            '1 = no enrichment):', '  ' + lines[0]]
    out += ['  ' + line for _, line in body[:10]]
    break

Path('results/weights_summary.txt').write_text('\n'.join(out) + '\n')
print('\n'.join(out))

# ---- One merged weight file for PLINK ---------------------------------------------
# The first run's SNP and allele are the reference; the other runs' effects
# are aligned to it. A SNP missing from a run gets weight 0 in that column
# (it adds nothing to that score).
base_name = names[0]
base = weights[base_name]
all_snps = set()
for name in names:
    all_snps |= weights[name].keys()
with open('work/weights_merged.tsv', 'w') as f:
    f.write('SNP\tA1\t' + '\t'.join(names) + '\n')
    for snp in sorted(all_snps):
        owner = base if snp in base else next(weights[n] for n in names if snp in weights[n])
        a1 = owner[snp][0]
        row = []
        for name in names:
            w = weights[name]
            if snp not in w:
                row.append(0.0)
                continue
            e = aligned_effect(owner, w, snp)
            row.append(0.0 if e is None else e)
        f.write(f'{snp}\t{a1}\t' + '\t'.join(f'{v:.6g}' for v in row) + '\n')
print(f'\nWrote work/weights_merged.tsv: {len(all_snps):,} SNPs, columns {", ".join(names)}')
