#!/bin/bash
#SBATCH --job-name=genetribe_B73_Mo17
#SBATCH --output=logs/genetribe_%j.out
#SBATCH --error=logs/genetribe_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00

# Purpose: Identify homologous gene pairs between B73 and Mo17.
# Inputs: Protein FASTA, BED, and chromosome-list files for both genomes.
# Outputs: GeneTribe homology and collinearity tables.
# Requirement: GeneTribe must be installed in genetribe/.
# The logs/ directory must exist before job submission.
# Replace the Conda paths with those appropriate for your environment.

set -e

source /path/to/conda/etc/profile.d/conda.sh
conda activate /path/to/genetribe

threads="${SLURM_CPUS_PER_TASK}"

./genetribe/genetribe core \
    -l B73 \
    -f Mo17 \
    -s _P \
    -n "$threads"

echo "GeneTribe analysis completed."
