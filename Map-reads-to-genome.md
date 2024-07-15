## Table of contents
- [Map reads to the genome](#map-reads-to-the-genome)
  - [Prepare your raw sequencing files :building\_construction:](#prepare-your-raw-sequencing-files-building_construction)
  - [Run the Nextflow pipeline :running:](#run-the-nextflow-pipeline-running)
  - [Next steps :fast\_forward:](#next-steps-fast_forward)

# Map reads to the genome

## Prepare your raw sequencing files :building_construction:

If you have data with multiple single-cell sequencing runs for the same samples, you first need to concatenate the `.fastq.gz` files to reduce them to a single forward and reverse reads pair. This can be achieved using a bash script for more complex examples, as shown below. This can also be particularly useful for publicly-available data where you may want to alter the sample name.

```bash
#!/bin/bash
#SBATCH --time=4:00:00
#SBATCH --mem=64GB
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --partition=genomics
#SBATCH --qos=genomics

# Concatenate R1 and R2 files from the same samples
cat SRR15859324_R1.fastq.gz SRR15859325_R1.fastq.gz SRR15859326_R1.fastq.gz SRR15859327_R1.fastq.gz > Healthy1_R1.fastq.gz
cat SRR15859324_R2.fastq.gz SRR15859325_R2.fastq.gz SRR15859326_R2.fastq.gz SRR15859327_R2.fastq.gz > Healthy1_R2.fastq.gz

cat SRR15859328_R1.fastq.gz SRR15859329_R1.fastq.gz > Smoker1_R1.fastq.gz
cat SRR15859328_R2.fastq.gz SRR15859329_R2.fastq.gz > Smoker1_R2.fastq.gz
# etc.
```

## Run the Nextflow pipeline :running:

<div align="center">
<img src="assets/images/nf-mucimmuno_scRNAseq-01.png" width=80%>
</div>

Next, head over to the guide for our [**nf-mucimmuno/scRNAseq**](https://github.com/mucosal-immunology-lab/nf-mucimmuno/tree/main/scRNAseq) Nextflow pipeline.

The guide will direct you through the process of:
* Retrieving your host genome and preparing a STAR genome index :dna:
* Preparing a sample sheet with required parameters :pencil:
* Running the pipeline (to automate quality control and genome mapping steps) :running:
  * Customising run parameters :gear:

The pipeline outputs a `.tar.gz` archive containing all necessary export files for further data pre-processing, alongside MultiQC-collected FastQC reports (both pre- and post-TrimGalore!).

## Next steps :fast_forward:

Now that we have our `export_files.tar.gz` archive output from STARsolo, we can use these for further quality control pre-processing steps. Head over to [**Quality control**](./Quality-control) to get started.