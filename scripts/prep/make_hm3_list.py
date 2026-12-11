#!/usr/bin/env python3
"""Write the genome-wide HapMap3 list (rsID, chromosome, GRCh38 position,
alleles) that the genotype subset matches All of Us variants against.

INSTRUCTOR, once, before prep/make_genome_subset.sh. Usage:
    pip install pyreadr                     # reads R's .rds files from Python
    python3 scripts/prep/make_hm3_list.py map.rds lab_data/hm3_hg38.tsv

The input is the HapMap3 variant map published with LDpred2 (the same
source as Session 1's chromosome-22 list):
    Prive, Florian (2020), "European LD reference", figshare,
    https://doi.org/10.6084/m9.figshare.13034123.v3, file map.rds, CC BY 4.0.
Its columns include chr, rsid, a0, a1, and pos_hg38 (GRCh38 positions,
which All of Us uses). Variants without a GRCh38 position are dropped.

Output: tab-separated, header rsid chr pos a1 a2, one row per variant, all
chromosomes. scripts/prep/make_hm3_lists.py reads it one chromosome at a
time. Public reference data; no participant data.
"""
import math
import sys

import pyreadr

src, dest = sys.argv[1], sys.argv[2]
df = pyreadr.read_r(src)[None]                    # an .rds holds one unnamed object
print(f'Variants in {src}: {len(df):,}; columns: {list(df.columns)}')
n_written = 0
with open(dest, 'w') as out:
    out.write('rsid\tchr\tpos\ta1\ta2\n')
    for chrom, pos, rsid, a0, a1 in zip(df['chr'], df['pos_hg38'], df['rsid'], df['a0'], df['a1']):
        if pos is None or (isinstance(pos, float) and math.isnan(pos)):
            continue
        out.write(f'{rsid}\t{int(chrom)}\t{int(pos)}\t{a1}\t{a0}\n')
        n_written += 1
print(f'Wrote {dest}: {n_written:,} variants with a GRCh38 position.')
