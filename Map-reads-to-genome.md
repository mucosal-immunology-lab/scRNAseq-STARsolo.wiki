## Table of Contents

- [Table of Contents](#table-of-contents)
- [Mapping reads to the genome](#mapping-reads-to-the-genome)
  - [BD Rhapsody](#bd-rhapsody)
  - [Drop-seq](#drop-seq)

## Mapping reads to the genome

This process will be slightly different depending on the scRNAseq system you used, but a couple of example scripts are given below. Ensure that `STAR` is in your `PATH` variable (as shown in the [setup](./Installation-and-setup#add-the-tool-to-the-path-variable)).

**Things to note:**

* The second file, i.e. `_R2` (or similar), should be the first input file. This is because the barcode needs to be included with the second file (i.e. it is present in the `_R1` file).
* The `genomeDir` variable shown below should be the path for your reference genome, and include the GTF file and indexed genome files created during [setup](./Installation-and-setup#download-your-genome).

### BD Rhapsody

`STARsolo_map_BDRhapsody.sh`

```bash
#!/bin/bash

genomeDir="{path_to_DB}/gencode/human"
seqDir="{/path/to/sequencing/files}"

STAR \
  --outFileNamePrefix "${seqDir}/sample1" \
  --genomeDir "${genomeDir}" \
  --runThreadN 20 \
  --readFilesIn "${seqDir}/data/sample1_R2.fastq.gz" "${seqDir}/data/sample1_R1.fastq.gz" \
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