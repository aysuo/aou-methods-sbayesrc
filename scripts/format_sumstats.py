#!/usr/bin/env python3
"""Convert GWAS summary statistics to GCTB's .ma format, with QC.

Run by 02_format_sumstats.sh. Usage:
    python3 scripts/format_sumstats.py --sumstats FILE.gz --ld-snps snp.info \
        --min-maf 0.01 --min-n-fraction 0.5 --out work/height.ma \
        --report results/sumstats_qc.txt

The input columns are found BY NAME, from a list of common spellings
(COLUMN_NAMES below), so the same script reads GIANT's layout and most
others. If yours uses a name not listed, add it to the list; the error
message prints the names the file has.

Every row removed is counted under the check that removed it. A QC table
like the one this prints belongs in the methods section of any PGI paper:
it is how a reader knows what went into the score.

These are SNP counts, not participant counts, so the disclosure rules do
not apply to them.
"""
import argparse
import gzip
import statistics
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument('--sumstats', required=True)
parser.add_argument('--ld-snps', required=True, help="the LD reference's snp.info")
parser.add_argument('--min-maf', type=float, default=0.01)
parser.add_argument('--min-n-fraction', type=float, default=0.5)
parser.add_argument('--max-freq-diff', type=float, default=0.2)
parser.add_argument('--out', required=True)
parser.add_argument('--report', required=True)
args = parser.parse_args()

# What each .ma column is called in common summary-statistics layouts.
# The first spelling found in the file's header is used.
COLUMN_NAMES = {
    'SNP':  ['RSID', 'SNP', 'rsid', 'MarkerName', 'ID'],
    'A1':   ['EFFECT_ALLELE', 'A1', 'effect_allele', 'ALT', 'Allele1'],
    'A2':   ['OTHER_ALLELE', 'A2', 'other_allele', 'REF', 'Allele2'],
    'freq': ['EFFECT_ALLELE_FREQ', 'freq', 'EAF', 'FRQ', 'A1FREQ', 'Freq1'],
    'b':    ['BETA', 'b', 'beta', 'Effect'],
    'se':   ['SE', 'se', 'StdErr'],
    'p':    ['P', 'p', 'PVAL', 'P-value', 'pval'],
    'N':    ['N', 'n', 'NMISS', 'TotalSampleSize'],
}


def open_text(path):
    """Open a plain or gzip-compressed text file for reading."""
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path)


def find_columns(header, names, what):
    """For each wanted column, the position of the first spelling present."""
    where = {}
    for key, spellings in names.items():
        for name in spellings:
            if name in header:
                where[key] = header.index(name)
                break
        if key not in where:
            raise SystemExit(f'{what}: no column for {key} (tried {spellings}).\n'
                             f'The file has: {header}')
    return where


# ---- 1. The LD reference's SNPs: alleles and frequency, by rsID ----------------
# snp.info is a whitespace-separated table with a header line. We need the
# SNP ID, its two alleles, and the frequency of allele A1 in the reference
# sample.
ref = {}
with open(args.ld_snps) as f:
    header = f.readline().split()
    col = find_columns(header, {'SNP': ['ID', 'SNP', 'Name'], 'A1': ['A1'], 'A2': ['A2'],
                                'freq': ['A1Freq', 'freq', 'A1Frq']}, 'snp.info')
    for line in f:
        fields = line.split()
        ref[fields[col['SNP']]] = (fields[col['A1']].upper(), fields[col['A2']].upper(),
                                   float(fields[col['freq']]))
print(f'SNPs in the LD reference: {len(ref):,}')

# ---- 2. Read the summary statistics, checks 1-3 as we go -----------------------
removed = {'unreadable': 0, 'not a single-letter A/C/G/T SNP': 0,
           f'minor allele frequency < {args.min_maf}': 0}
rows = []                  # [snp, a1, a2, freq, b, se, p, n]
times_seen = {}            # rsID -> how many rows carry it
n_in = 0
with open_text(args.sumstats) as f:
    header = f.readline().rstrip('\n').split()
    col = find_columns(header, COLUMN_NAMES, args.sumstats)
    for line in f:
        n_in += 1
        fields = line.split()
        try:
            snp = fields[col['SNP']]
            a1 = fields[col['A1']].upper()
            a2 = fields[col['A2']].upper()
            freq = float(fields[col['freq']])
            b = float(fields[col['b']])
            se = float(fields[col['se']])
            p = float(fields[col['p']])
            n = float(fields[col['N']])
        except (IndexError, ValueError):            # a missing or non-numeric field
            removed['unreadable'] += 1
            continue
        if se <= 0 or n <= 0 or not snp.startswith('rs'):
            removed['unreadable'] += 1
            continue
        if a1 not in 'ACGT' or a2 not in 'ACGT' or len(a1) != 1 or len(a2) != 1 or a1 == a2:
            removed['not a single-letter A/C/G/T SNP'] += 1
            continue
        if min(freq, 1 - freq) < args.min_maf:
            removed[f'minor allele frequency < {args.min_maf}'] += 1
            continue
        rows.append([snp, a1, a2, freq, b, se, p, n])
        times_seen[snp] = times_seen.get(snp, 0) + 1

# ---- 3. Duplicated rsIDs: drop every copy ---------------------------------------
# Two rows for one rsID (often a SNP and an indel at the same position, or
# a merged rsID) cannot both be right, and we cannot tell which is.
kept = []
removed['rsID appears more than once'] = 0
for row in rows:
    if times_seen[row[0]] > 1:
        removed['rsID appears more than once'] += 1
    else:
        kept.append(row)
rows = kept

# ---- 4. Per-SNP sample size ------------------------------------------------------
median_n = statistics.median([row[7] for row in rows])
n_floor = args.min_n_fraction * median_n
label_n = f'N < {args.min_n_fraction} x median N ({median_n:,.0f})'
removed[label_n] = 0
kept = []
for row in rows:
    if row[7] < n_floor:
        removed[label_n] += 1
    else:
        kept.append(row)
rows = kept

# ---- 5. Agreement with the LD reference ------------------------------------------
# The frequency check needs both frequencies to refer to the SAME allele:
# if the GWAS effect allele is the reference's A2, compare 1 - freq.
label_absent = 'not in the LD reference'
label_alleles = 'alleles differ from the LD reference'
label_freq = f'allele frequency differs from the LD reference by > {args.max_freq_diff}'
for label in (label_absent, label_alleles, label_freq):
    removed[label] = 0
kept = []
for row in rows:
    snp, a1, a2, freq = row[0], row[1], row[2], row[3]
    if snp not in ref:
        removed[label_absent] += 1
        continue
    ref_a1, ref_a2, ref_freq = ref[snp]
    if (a1, a2) == (ref_a1, ref_a2):
        freq_of_ref_a1 = freq
    elif (a1, a2) == (ref_a2, ref_a1):
        freq_of_ref_a1 = 1 - freq
    else:
        removed[label_alleles] += 1
        continue
    if abs(freq_of_ref_a1 - ref_freq) > args.max_freq_diff:
        removed[label_freq] += 1
        continue
    kept.append(row)
rows = kept

# ---- Write the .ma file -------------------------------------------------------------
with open(args.out, 'w') as out:
    out.write('SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n')
    for snp, a1, a2, freq, b, se, p, n in rows:
        out.write(f'{snp}\t{a1}\t{a2}\t{freq:.6g}\t{b:.6g}\t{se:.6g}\t{p:.6g}\t{n:.0f}\n')

# ---- The QC table ---------------------------------------------------------------------
coverage = len(rows) / len(ref)
lines = [f'Summary statistics QC: {Path(args.sumstats).name}', '',
         f'{"rows in the file":<72}{n_in:>12,}']
for label, count in removed.items():
    lines.append(f'{"removed: " + label:<72}{count:>12,}')
lines += [f'{"SNPs written to " + args.out:<72}{len(rows):>12,}', '',
          f'Share of LD-reference SNPs present: {coverage:.1%}.',
          'Step 03 IMPUTES summary statistics for the rest from LD with their',
          'neighbours (gctb --impute-summary), so that SBayesRC sees every SNP in the',
          'reference. The SBayesRC authors advise building your own LD reference',
          'if more than 30% of its SNPs are missing from your GWAS.']
if coverage < 0.7:
    lines.append('WARNING: under 70% coverage. Check the input file and the checks above.')
Path(args.report).write_text('\n'.join(lines) + '\n')
print('\n'.join(lines))
