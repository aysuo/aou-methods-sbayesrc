#!/usr/bin/env python3
"""Keep only the annotation rows for SNPs in the LD reference.

Run by prep/stage_resources.sh. Usage:
    python3 scripts/prep/subset_annot.py --annot annot_baseline2.2.txt \
        --snp-info ukbEUR_HM3/snp.info --out annot_hm3.txt

The annotation file: whitespace-separated, a header line, then one row per
SNP: SNP ID, an intercept column of 1s, then one column per annotation.
GCTB requires every LD-reference SNP to have a row; this script stops if
any is missing.
"""
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('--annot', required=True)
parser.add_argument('--snp-info', required=True)
parser.add_argument('--out', required=True)
args = parser.parse_args()

with open(args.snp_info) as f:
    header = f.readline().split()
    i = next(header.index(n) for n in ('ID', 'SNP', 'Name') if n in header)
    wanted = {line.split()[i] for line in f}
print(f'SNPs in the LD reference: {len(wanted):,}')

found = set()
with open(args.annot) as f, open(args.out, 'w') as out:
    header_line = f.readline()
    out.write(header_line)
    print(f'Annotation columns (incl. SNP and intercept): {len(header_line.split())}')
    for line in f:
        snp = line.split(None, 1)[0]          # only the first field is needed to decide
        if snp in wanted and snp not in found:
            found.add(snp)
            out.write(line)
missing = len(wanted) - len(found)
print(f'Rows written: {len(found):,}   LD-reference SNPs with no annotation row: {missing:,}')
if missing:
    raise SystemExit('GCTB needs an annotation row for every LD-reference SNP. '
                     'Is this the annotation file that goes with this LD reference?')
