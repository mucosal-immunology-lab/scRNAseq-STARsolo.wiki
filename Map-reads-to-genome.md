## Table of Contents

- [Table of Contents](#table-of-contents)
- [Mapping reads to the genome](#mapping-reads-to-the-genome)
  - [BD Rhapsody](#bd-rhapsody)
  - [Drop-seq](#drop-seq)
- [Collect data for export](#collect-data-for-export)

## Mapping reads to the genome

This process will be slightly different depending on the scRNAseq system you used, but a couple of example scripts are given below. Ensure that `STAR` is in your `PATH` variable (as shown in the [setup](./Installation-and-setup#add-the-tool-to-the-path-variable)).

**Things to note:**

* The second file, i.e. `_R2` (or similar), should be the first input file. This is because the barcode needs to be included with the second file (i.e. it is present in the `_R1` file).
* The `genomeDir` variable shown below should be the path for your reference genome, and include the GTF file and indexed genome files created during [setup](./Installation-and-setup#download-your-genome).
* The `seqDir` variable shown below should be the main parent folder that holds child folders containing your raw FASTQ files, your metadata etc. Perhaps something like this:

```bash
{path/to/sequencing/files}
  |
  |--- input # holds metadata, SRA accession numbers, etc.
  |--- raw_fastq # holds the raw FASTQ files
  |--- mapped_reads # empty folder for output of STAR function
```

* The `outFileNamePrefix` argument passed to `STAR` is both a file path and whatever you want your mapped read files to start with. Refer to the example of a looped bash script below to see how you can use a combination of the output directory and file name to automatically generate useful output files with the correct names.
* If your FASTQ files are already decompressed (i.e. `.fastq` instead of `.fastq.gz`), you can remove the `--readFilesCommand` line from your call to `STAR`. The `zcat` option below essentially allows a "preview" of the contents of a `gzip` file without actually decompressing it.
  * For gzipped files, you could also use `--readFilesCommand gunzip` to decompress everything first.
  * For bzip2-compressed files, you could use `--readFilesCommand bunzip2 -c` to decompress.

### BD Rhapsody

`STARsolo_map_BDRhapsody.sh`

```bash
#!/bin/bash

genomeDir="{path_to_DB}/gencode/human"
seqDir="{/path/to/sequencing/files}"

STAR \
  --outFileNamePrefix "${seqDir}/mapped_reads/sample1" \
  --genomeDir "${genomeDir}" \
  --runThreadN 20 \
  --readFilesIn "${seqDir}/raw_fastq/sample1_R2.fastq.gz" "${seqDir}/raw_fastq/sample1_R1.fastq.gz" \
  --readFilesCommand zcat \
  --sjdbGTFfile "${genomeDir}/gencode.v42.chr_patch_hapl_scaff.annotation.gtf" \
  --soloType CB_UMI_Complex \
  --soloCBmatchWLtype 1MM \
  --soloCBwhitelist "${genomeDir}/BD_CLS1.txt" "${genomeDir}/BD_CLS2.txt" "${genomeDir}/BD_CLS3.txt" \
  --soloUMIlen 8 \
  --soloCBposition 0_0_0_8 0_21_0_29 0_43_0_51 \
  --soloUMIposition 0_52_0_59 \
  --soloCellFilter EmptyDrops_CR 3000 0.99 10 45000 90000 500 0.01 20000 0.01 10000
```

### Drop-seq

`STARsolo_map_dropSeq.sh`

```bash
#!/bin/bash

genomeDir="{path_to_DB}/gencode/human"
seqDir="{/path/to/sequencing/files}"

STAR \
  --outFileNamePrefix "${seqDir}/sample1" \
  --genomeDir "${genomeDir}" \
  --runThreadN 19 \
  --readFilesIn "${seqDir}/sample1_R2_001.fastq.gz" "${seqDir}/sample1_R1_001.fastq.gz" \
  --readFilesCommand zcat \
  --sjdbGTFfile "${genomeDir}/gencode.v42.chr_patch_hapl_scaff.annotation.gtf" \
  --soloType Droplet \
  --soloCBwhitelist None  \
  --soloCBstart 1 \
  --soloCBlen 12 \
  --soloUMIstart 13 \
  --soloUMIlen 8
```

Or an example with a script to loop through multiple sequencing files using a text file that has a single SRA accession per line is shown below.

```bash
#!/bin/bash

genomeDir="{path_to_DB}/gencode/human"
seqDir="{/path/to/sequencing/files}"

while read SRA; do
  echo $SRA
  STAR \
    --outFileNamePrefix "${seqDir}/mapped_reads/${SRA}" \
    --genomeDir "${genomeDir}" \
    --runThreadN 20 \
    --readFilesIn "${seqDir}/raw_fastq/${SRA}_2.fastq" "${seqDir}/raw_fastq/${SRA}_1.fastq" \
    --sjdbGTFfile "${genomeDir}/gencode.v42.chr_patch_hapl_scaff.annotation.gtf" \
    --soloType Droplet \
    --soloCBwhitelist None \
    --soloCBstart 1 \
    --soloCBlen 12 \
    --soloUMIstart 13 \
    --soloUMIlen 8
done < "${seqDir}/input/SRA_accessions.txt"
```

## Collect data for export

We will now collect both the raw and filtered outputs from STARsolo using the following script (`get_files_for_export.sh`):

```bash
#!/bin/bash

seqDir="{/path/to/sequencing/files}"

while read SRA; do
  echo $SRA
  exportDir="${seqDir}/export_dir/${SRA}"
  mkdir $exportDir
  cp -r "${seqDir}/mapped_reads/${SRA}Solo.out/Gene/filtered" \
    "${seqDir}/mapped_reads/${SRA}Solo.out/Gene/raw" $exportDir
done < "${seqDir}/input/ZuoWL_SRA.txt"

# Gzip each file individually in a recursive manner through sub-folders
cd "${seqDir}/export_dir"; gzip -r .
```

The export directory can then be exported from the cluster for downstream processing, quality control, and analysis.

You can do this quickly by navigating to the local folder you want to transfer the data into, and running the following command in the terminal and entering your password (specific for M3 Massive cluster &ndash; may be different on other systems):

```bash
scp -r {username}@m3.massive.org.au:{path_to_STARsolo_exportDir} .
```