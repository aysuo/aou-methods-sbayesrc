#!/usr/bin/env Rscript
# =============================================================================
# make_hm3_list.R -- write the genome-wide HapMap3 list (rsID, chromosome,
# GRCh38 position, alleles) that the genotype subset matches All of Us
# variants against.
#
# INSTRUCTOR, once, before prep/make_genome_subset.sh. Usage:
#     Rscript scripts/prep/make_hm3_list.R map.rds lab_data/hm3_hg38.tsv
#
# The input is the HapMap3 variant map published with LDpred2 (the same
# source as Session 1's chromosome-22 list):
#     Prive, Florian (2020), "European LD reference", figshare,
#     https://doi.org/10.6084/m9.figshare.13034123.v3, file map.rds, CC BY 4.0.
# An .rds file is R's own format for one saved object, so readRDS() reads
# it directly. Its columns include chr, rsid, a0, a1, and pos_hg38 (GRCh38
# positions, which All of Us uses). Variants without a GRCh38 position are
# dropped.
#
# Output: tab-separated, header rsid chr pos a1 a2, one row per variant, all
# chromosomes. scripts/prep/make_hm3_lists.R reads it one chromosome at a
# time. Public reference data; no participant data.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript make_hm3_list.R map.rds OUT.tsv")
map <- readRDS(args[1])
cat(sprintf("Variants in %s: %s; columns: %s\n", args[1],
            format(nrow(map), big.mark = ","), paste(names(map), collapse = ", ")))
map <- map[!is.na(map$pos_hg38), ]
out <- data.frame(rsid = map$rsid, chr = as.integer(map$chr),
                  pos = format(as.integer(map$pos_hg38), scientific = FALSE, trim = TRUE),
                  a1 = map$a1, a2 = map$a0)
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Wrote %s: %s variants with a GRCh38 position.\n", args[2],
            format(nrow(out), big.mark = ",")))
