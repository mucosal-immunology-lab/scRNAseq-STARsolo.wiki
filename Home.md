# Analysis of single-cell RNA sequencing data with STARsolo

Here we will describe the pipeline for processing raw single-cell RNA sequencing reads with [STARsolo](https://github.com/alexdobin/STAR). In addition, we touch on the approach for dealing with technical replicates of the same sample that have undergone separate sequencing runs.

We also cover how to download publicly available scRNAseq data from the SRA database using the [SRA Toolkit](https://github.com/ncbi/sra-tools/wiki).

## Steps

1) **[Downloading publicly available scRNAseq data](./Download-public-scRNAseq-data)**: a guide to downloading data from the NCBI SRA database using the SRA Toolkit.
2) **[Mapping reads to the genome](./Map-reads-to-genome)**: use our Nextflow pipeline &ndash; **nf-mucimmuno/scRNAseq** &ndash; to run quality control steps (FastQC and TrimGalore!) on raw sequencing reads, followed by mapping to the host genome using STARsolo.

<div align="center">
<img src="assets/images/nf-mucimmuno_scRNAseq-01.png" width=80%>
</div>

3) **[Quality control](./Quality-control)**: continue with data pre-processing, using the outputs from STARsolo.