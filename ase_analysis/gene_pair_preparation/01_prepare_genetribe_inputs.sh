#!/bin/bash
#SBATCH --job-name=prepare_genetribe_inputs
#SBATCH --output=logs/prepare_genetribe_inputs_%j.out
#SBATCH --error=logs/prepare_genetribe_inputs_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00

# Purpose: Prepare B73 and Mo17 input files for GeneTribe.
# Inputs: Protein FASTA and GFF3 files in inputs/B73/ and inputs/Mo17/.
# Outputs: Protein FASTA, GFF3, BED, and chromosome-list files.
# Requirement: The logs/ directory must exist before job submission.
# Replace the Conda paths with those appropriate for your environment.

set -e

source /path/to/conda/etc/profile.d/conda.sh
conda activate /path/to/genetribe

gzip -dc inputs/B73/*.protein.fa.gz > B73.fa
gzip -dc inputs/Mo17/*.protein.fa.gz > Mo17.fa

gzip -dc inputs/B73/*.gff3.gz > B73.gff3
gzip -dc inputs/Mo17/*.gff3.gz > Mo17.gff3

python -m jcvi.formats.gff bed --type=gene --key=ID B73.gff3 -o B73.bed
python -m jcvi.formats.gff bed --type=gene --key=ID Mo17.gff3 -o Mo17.bed

printf 'chrN\n' > B73.chrlist
printf 'chrN\n' > Mo17.chrlist

echo "GeneTribe input preparation completed."
