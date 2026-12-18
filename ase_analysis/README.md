# Allele-Specific Expression Analysis

Allele-specific fragment counts were generated using [HyARQ](https://github.com/gagelab/hyarq) (Deb et al. 2026). One-to-one gene pairs between B73 and Mo17 were identified using [GeneTribe](https://github.com/chenym1/genetribe) v1.2.1 (Chen et al. 2020).

The original SNP-based ASE analysis scripts are available [here](https://github.com/gagelab/bmo_ase_gxe/tree/26438953b0652c02d3d0fd3cc0d2ecabbc17bf59/ase_analysis).

## Gene-pair preparation

### Software requirements

- GeneTribe v1.2.1
- Python v3.11.18
- BLAST+ v2.5.0
- BEDTools v2.31.1
- JCVI v1.6.9

### Input files

The following parental protein sequences and gene annotations were obtained from [MaizeGDB](https://download.maizegdb.org/):

**B73 NAM v5 (`inputs/B73/`)**

- `Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.protein.fa.gz`
- `Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz`

**Mo17 CAU-2.0 (`inputs/Mo17/`)**

- `Zm-Mo17-REFERENCE-CAU-2.0_Zm00014ba.protein.fa.gz`
- `Zm-Mo17-REFERENCE-CAU-2.0_Zm00014ba.gff3.gz`

### Scripts

1. **`01_prepare_genetribe_inputs.sh`**

    Prepares the protein FASTA, GFF3, BED, and chromosome-list files required by GeneTribe.

2. **`02_run_genetribe.sh`**

    Runs GeneTribe to infer homologous gene relationships between B73 and Mo17.

3. **`03_filter_gene_pairs.sh`**

    Retains reciprocal best hits located on corresponding chromosomes with a homology match score (HMS) ≥ 80.

Run these scripts sequentially from the GeneTribe working directory after preparing the input files and installing the required software. Adjust the Conda paths and scheduler settings as appropriate.

The resulting 27,955 one-to-one gene pairs are provided in `gene_pair_preparation/B73_Mo17_gene_pairs.tsv`.

## Allele-specific fragment counting

Install HyARQ following the instructions in its [GitHub repository](https://github.com/gagelab/hyarq/tree/6e177df).

The `hyarq/` directory contains the study-specific configuration and sample sheet:

- `config.yaml`
- `samples.tsv`

Copy these files into the `config/` directory of the HyARQ working directory.

Prepare the following reference files:

- `inputs/references/B73.fa`
- `inputs/references/Mo17.fa`
- `inputs/references/B73.gtf`
- `inputs/references/Mo17.gtf`

The reference genome FASTA files were obtained from MaizeGDB. The GTF files were generated from the corresponding GFF3 annotations using gffread (`-T`).

Copy `B73_Mo17_gene_pairs.tsv` to:

`inputs/paired_features/rna/gene_pairs.tsv`

Place the paired-end FASTQ files for the 28 RNA-seq libraries at the paths specified in `samples.tsv`, adjusting the paths if necessary.

Run HyARQ following its execution instructions. HyARQ writes the allele-specific fragment count matrix to:

`results/counts/rna/gene_pair_count_matrix.tsv`
