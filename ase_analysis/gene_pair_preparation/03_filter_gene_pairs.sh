#!/bin/bash

# Purpose: Select one-to-one gene pairs for allele-specific counting.
# Inputs: GeneTribe RBH and one2many tables (used only to retrieve HMS values for RBH pairs) and parental BED files.
# Output: B73_Mo17_gene_pairs.tsv
# Criteria: Reciprocal best hits on corresponding chromosomes with HMS >= 80.

set -e

min_hms=80

awk -v min_hms="$min_hms" '
    BEGIN {
        OFS="\t"
        print "parent1_gene_id", "parent2_gene_id"
    }

    FILENAME == "B73.bed" {
        b73[$4]=$1
        next
    }

    FILENAME == "Mo17.bed" {
        mo17[$4]=$1
        next
    }

    FILENAME == "B73_Mo17.one2many" {
        hms[$1,$2]=$3
        next
    }

    ($1 in b73) && ($2 in mo17) &&
    b73[$1]==mo17[$2] &&
    (($1,$2) in hms) &&
    hms[$1,$2]>=min_hms {
        print $1,$2
    }
' B73.bed Mo17.bed B73_Mo17.one2many B73_Mo17.RBH \
    > B73_Mo17_gene_pairs.tsv

echo "Gene-pair filtering completed."
