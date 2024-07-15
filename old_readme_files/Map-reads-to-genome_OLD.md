## Table of Contents

- [Table of Contents](#table-of-contents)
- [Mapping reads to the genome](#mapping-reads-to-the-genome)
  - [FASTQ quality check](#fastq-quality-check)
  - [BD Rhapsody](#bd-rhapsody)
    - [BD Rhapsody Enhanced Beads](#bd-rhapsody-enhanced-beads)
    - [Original BD Rhapsody Beads](#original-bd-rhapsody-beads)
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

### FASTQ quality check

Before we run our samples through STARsolo, we will perform an extra FASTQ quality check with FastQC.

```bash
# Load the required modules
module load fastqc
module load gnuparallel

# Run FastQC in parallel across all FASTQ files
find "${FASTQ_DIR}" -name ".fastq.gz" | parallel -j 4 fastqc -o "${OUTPUT_DIR}" {}
```

### BD Rhapsody

BD Rhapsody changed the structure of their adapters in 2022 to the new Enhanced Beads, which have a slightly different oligo design. You should double check which version of beads the scRNAseq was performed with.

#### BD Rhapsody Enhanced Beads

Navigate to your project folder and create a new SBATCH script.

```bash
# Create new script file
touch STARsolo_map_BDRhapsody.sh
```

Then add the following code to the script. Fill in the following information:

* `genomeDir`: this is the full path to the genome you created during setup.
* `whitelistDir`: this is the full path to the downloaded whitelist files.
* `dir`: this is full path to the project directory.
* `fastq_dir`: this is the full path to the raw FASTQ files.

Double check that your files are named appropriately for the code. Adjust accordingly if required. For reference, the files being used in the example below look like this:

```bash
Sample1_R1.fastq.gz Sample1_R2.fastq.gz
Sample2_R1.fastq.gz Sample2_R2.fastq.gz
...
```

```bash
#!/bin/bash
#SBATCH --account=mf33
#SBATCH --no-requeue
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -t 24:00:00
#SBATCH --job-name=scRNAseq_BD_Rhapsody_Align

# Load STAR
module load star/2.7.10b

genomeDir=""
whitelistDir=""
dir=""
fastq_dir=""

while read SRA; do
	echo $SRA
	STAR \
        --runThreadN 16 \
        --runMode alignReads\
        --genomeDir $genomeDir \
        --readFilesIn "${fastq_dir}/${SRA}_R2.fastq.gz" "${fastq_dir}/${SRA}_R1.fastq.gz" \
        --readFilesCommand zcat \
        --outFileNamePrefix "${dir}/mapped_reads/${SRA}" \
        --soloType CB_UMI_Complex \
        --soloCBmatchWLtype EditDist_2 \
        --soloCBwhitelist "${whitelistDir}/BD_CLS1.txt" "${whitelistDir}/BD_CLS2.txt" "${whitelistDir}/BD_CLS3.txt" \
        --soloCBposition 2_0_2_8 2_13_2_21 3_1_3_9 \
        --soloUMIposition 3_10_3_17  \
        --soloAdapterSequence NNNNNNNNNGTGANNNNNNNNNGACA \
        --soloCellFilter EmptyDrops_CR \
        --soloFeatures Gene GeneFull_Ex50pAS Velocyto \
        --outSAMtype None

sleep 0.5
done < "${dir}/Samplesheet.txt"
```

Create the sample sheet file, and fill out the sample base names.

```bash
# Create a sample sheet
touch Samplesheet.txt
nano Samplesheet.txt
```

It should look something like this:

```
Sample1
Sample2
...
```

Now we can submit the job.

```bash
# Create the empty mapped_reads folder
mkdir mapped_reads

sbatch STARsolo_map_BDRhapsody.sh
```

#### Original BD Rhapsody Beads

Use the same steps as above, but change the STAR command accordingly:

```bash
STAR \
  --runThreadN 16 \
  --runMode alignReads \
  --genomeDir "${genomeDir}" \
  --readFilesIn "${fastq_dir}/${SRA}_R2.fastq.gz" "${fastq_dir}/${SRA}_R1.fastq.gz" \
  --readFilesCommand zcat \
  --outFileNamePrefix "${dir}/mapped_reads/${SRA}" \
  --soloType CB_UMI_Complex \
  --soloCBmatchWLtype EditDist_2 \
  --soloCBwhitelist "${genomeDir}/BD_CLS1.txt" "${genomeDir}/BD_CLS2.txt" "${genomeDir}/BD_CLS3.txt" \
  --soloUMIlen 8 \
  --soloCBposition 0_0_0_8 0_21_0_29 0_43_0_51 \
  --soloUMIposition 0_52_0_59 \
  --soloCellFilter EmptyDrops_CR \
  --soloFeatures Gene GeneFull_Ex50pAS Velocyto \
  --outSAMtype None
```

### Drop-seq

Use the same steps as above, but change the STAR command accordingly:

```bash
STAR \
  --runThreadN 16 \
  --runMode alignReads \
  --genomeDir "${genomeDir}" \
  --readFilesIn "${fastq_dir}/${SRA}_R2.fastq.gz" "${fastq_dir}/${SRA}_R1.fastq.gz" \
  --readFilesCommand zcat \
  --outFileNamePrefix "${dir}/mapped_reads/${SRA}" \
  --soloType Droplet \
  --soloCBwhitelist None \
  --soloCBstart 1 \
  --soloCBlen 12 \
  --soloUMIstart 13 \
  --soloUMIlen 13 \
  --soloCellFilter EmptyDrops_CR \
  --soloCellFeatures Gene GeneFull_Ex50pAS Velocyto \
  --outSAMtype None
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
    --soloUMIlen 8 \
    --soloCellFilter EmptyDrops_CR \
    --soloCellFeatures Gene GeneFull_Ex50pAS Velocyto
done < "${seqDir}/input/SRA_accessions.txt"
```

## Collect data for export

We will now collect both the raw and filtered outputs from STARsolo using the following script (`collect_for_export.sh`), created within the main project directory.

* `dir`: this is full path to the project directory.

```bash
# Create a new script file
touch collect_for_export.sh
nano collect_for_export.sh
```

```bash
#!/bin/bash
#SBATCH --account=mf33
#SBATCH --no-requeue
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -t 4:00:00
#SBATCH --partition=genomics
#SBATCH --qos=genomics
#SBATCH --job-name=scRNAseq_collect

module load gnuparallel/20190122

dir=""

while read SRA; do
  echo $SRA
  exportDir="${dir}/export_files/${SRA}"
  mkdir -p $exportDir

  cp -r "${dir}/mapped_reads/${SRA}Solo.out/Gene" $exportDir
  cp -r	"${dir}/mapped_reads/${SRA}Solo.out/Velocyto" $exportDir
  cp -r	"${dir}/mapped_reads/${SRA}Solo.out/GeneFull_Ex50pAS" $exportDir

done < "${dir}/Samplesheet.txt"

# Gzip each file individually in a recursive manner through sub-folders
cd "${dir}/export_files"; parallel -j8 gzip -r ::: *

# Create a tarball of the output files for easier export
tar -zcvf export_files.tar.gz export_files
```

The export tarball can then be exported from the cluster for downstream processing, quality control, and analysis. You can do this quickly by using an FTP client such as FileZilla.

Once you have transferred the files to your local computer, you can extract the tarball using the following command.

```bash
tar -zxvf export_files.tar.gz
```