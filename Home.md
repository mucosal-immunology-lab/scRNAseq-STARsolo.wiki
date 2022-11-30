# Analysis of single-cell RNA sequencing data with STARsolo

Here we will describe the pipeline for processing raw single-cell RNA sequencing reads with [STARsolo](https://github.com/alexdobin/STAR). In addition, we touch on the approach for dealing with technical replicates of the same sample that have undergone separate sequencing runs.

We also cover how to download publicly available scRNAseq data from the SRA database using the [SRA Toolkit](https://github.com/ncbi/sra-tools/wiki).

## Steps

* **[Initial installation and setup](./Installation-and-setup)**: here we discuss how to install STARsolo, and the process for downloading and indexing your genome files.
* **[Downloading publicly available scRNAseq data](./Download-public-scRNAseq-data)**: a guide to downloading data from the NCBI SRA database using the SRA Toolkit.
* **[Mapping reads to the genome](./Map-reads-to-genome)**: Use STARsolo scripts to map your scRNAseq reads to the indexed reference genomes.
* **[Removal of ambient RNA](./Remove-ambient-RNA.md)**: Use SoupX to remove ambient RNA contamination from your expression matrix.