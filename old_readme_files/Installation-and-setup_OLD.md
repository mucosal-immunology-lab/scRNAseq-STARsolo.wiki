## Table of contents

- [Table of contents](#table-of-contents)
- [Installation of STAR](#installation-of-star)
  - [Download STAR](#download-star)
    - [Download the latest release and decompress it](#download-the-latest-release-and-decompress-it)
    - [Compile the tool with Linux](#compile-the-tool-with-linux)
    - [Add the tool to the PATH variable](#add-the-tool-to-the-path-variable)
  - [Download your genome](#download-your-genome)
  - [Download scRNAseq whitespace files](#download-scrnaseq-whitespace-files)
    - [BD Rhapsody whitespace files](#bd-rhapsody-whitespace-files)
  - [CellRanger Filter](#cellranger-filter)
    - [Installation of CellRanger](#installation-of-cellranger)
    - [Run CellRanger filtering](#run-cellranger-filtering)
  - [Generate genome index files](#generate-genome-index-files)

## Installation of STAR

### Download STAR

Download and compile the latest version of [STAR](https://github.com/alexdobin/STAR). 

You can find the STAR manual [here](https://raw.githubusercontent.com/alexdobin/STAR/master/doc/STARmanual.pdf).

#### Download the latest release and decompress it

It is recommended that you download and install STAR on the project directory, in a dedicated tools folder or similar. The example below is given for version `2.7.10b`.

```bash
# Get latest STAR source from releases
wget https://github.com/alexdobin/STAR/archive/2.7.10b.tar.gz
tar -xzf 2.7.10b.tar.gz
```

#### Compile the tool with Linux

```bash
# Compile
cd STAR-2.7.10b/source
make STAR
```

#### Add the tool to the PATH variable

```bash
# Add a line to your .bashrc file
echo 'export PATH="$PATH:{path_to_toolsDB}/STAR-2.7.10b/source"' >> ~/.bashrc

# Export the PATH variable for this session
export PATH="$PATH:{path_to_toolsDB}/STAR-2.7.10b/source"
```

Ensure that you have added the tool to your `PATH` with the following command, which should return the designated directory. If not, you have not added the location to your `PATH` correctly.

```bash
which STAR
```

### Download your genome

Download the relevant species genome from ENSEMBL. You need to download both the FASTA (DNA) file and GTF file for your species. The most comprehensive annotations for your species is highly recommended (with soft masking).

An example for the **human genome**, we will create a new folder for our ENSEMBL genome files, and then prepare an SBATCH script to retrieve the appropriate files.

```bash
# Navigate to a database folder - perhaps on the project drive
cd {path_to_db}
mkdir ensembl; cd ensembl
mkdir human

# Create a blank script file
touch retrieve_assembly_human.sh
```

Add the following code to the script file:

```bash
#!/bin/bash
#SBATCH --job-name=Assembly_Retrieve
#SBATCH --account=mf33
#SBATCH --time=1:00:00
#SBATCH --mem-per-cpu=6G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --partition=genomics
#SBATCH --qos=genomics

#!/bin/bash

VERSION=111
wget -L ftp://ftp.ensembl.org/pub/release-$VERSION/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz -P human
wget -L ftp://ftp.ensembl.org/pub/release-$VERSION/gtf/homo_sapiens/Homo_sapiens.GRCh38.$VERSION.gtf.gz -P human
gunzip ./human/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
gunzip ./human/Homo_sapiens.GRCh38.$VERSION.gtf.gz
```

Then run the script:

```bash
# Submit SBATCH job
sbatch retrieve_assembly_human.sh
```

### Download scRNAseq whitespace files

For many scRNAseq systems, you are required to obtain whitespace files. For Drop-seq, this is not required, but an example of the process for the BD Rhapsody is explained below.

A whitespace file, or barcode whitelist, is a list of all known barcode sequences that have been included in the assay kit and are available during preparation. 
* For example, there are almost 1 million different combinations of the barcode sequences for the BD Rhapsody system.

#### BD Rhapsody whitespace files

The structure of the BD Rhapsody barcode sequences is explained [here](https://teichlab.github.io/scg_lib_structs/methods_html/BD_Rhapsody.html).

STARsolo requires all 3 BD Rhapsody whitespace files. Download the three files.

```bash
# Make a new folder to store your BD Rhapsody whitespace files inside your Databases folder
mkdir BD_Rhapsody; cd BD_Rhapsody

# Download whitespace files from our GitHub
wget https://raw.githubusercontent.com/wiki/mucosal-immunology-lab/scRNAseq-STARsolo/assets/01_BD_Rhapsody_Whitespace/BD_CLS1.txt
wget https://raw.githubusercontent.com/wiki/mucosal-immunology-lab/scRNAseq-STARsolo/assets/01_BD_Rhapsody_Whitespace/BD_CLS2.txt
wget https://raw.githubusercontent.com/wiki/mucosal-immunology-lab/scRNAseq-STARsolo/assets/01_BD_Rhapsody_Whitespace/BD_CLS3.txt
```

### CellRanger Filter

At this point we will filter our genome to remove certain biotypes of transcripts so that they cannot be considered during during.

#### Installation of CellRanger

We will begin by installing CellRanger using the provided [installation guide](https://www.10xgenomics.com/support/software/cell-ranger/latest/tutorials/cr-tutorial-in).

A new directory should be created to house everything we need &ndash; having a dedicated folder called `tools` can be a good way to keep things organised.

```bash
# Navigate to your tools directory
cd /home/user.name/mf33/tools

# Make a new CellRanger directory
mkdir cellranger; cd cellranger
```

Go to 10X Genomics' [download page for CellRanger](https://www.10xgenomics.com/support/software/cell-ranger/downloads#download-links), and fill out the download agreement. You will be immediately redirected back to the Downloads page, and provided with options for download. We will choose the `wget` option for the `tar.gz` compression.

It will look something like below, except that it will have an expiry time and a key etc.

```bash
# Download using the link provided by 10X Genomics
wget -O cellranger-8.0.0.tar.gz "https://cf.10xgenomics.com/releases/cell-exp/cellranger-8.0.0.tar.gz...etc."

# Unpack the tarball
tar -zxvf cellranger-8.0.0.tar.gz
rm -rf cellranger-8.0.0.tar.gz

# Add the folder to your PATH variable (via your .bashrc)
echo 'export PATH=$PATH:/home/user.name/mf33/tools/cellranger/cellranger/cellranger-8.0.0/' >> ~/.bashrc
```

Now if you exit and re-enter the cluster, CellRanger will be installed and ready to go. You can test this by entering the command `cellranger`, and you should see the following usage statement:

```bash
cellranger cellranger-8.0.0

Process 10x Genomics Gene Expression, Feature Barcode, and Immune Profiling data

Usage: cellranger <COMMAND>

Commands:
  count           Count gene expression and/or feature barcode reads from a single sample and GEM well
  multi           Analyze multiplexed data or combined gene expression/immune profiling/feature barcode data
...
```

#### Run CellRanger filtering

Next we need to make a new script file in the `ensembl` folder from above.

```bash
# Create a new script file for the CellRanger filtering
touch cellranger_filter_human.sh
```

Add the following code to the script file:

```bash
#!/bin/bash
#SBATCH --account=mf33
#SBATCH --no-requeue
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -t 24:00:00
#SBATCH --job-name=CellRanger_Create_Index

VERSION=111
cd human
cellranger mkgtf Homo_sapiens.GRCh38.$VERSION.gtf Homo_sapiens.GRCh38.$VERSION.filtered.gtf \
                   --attribute=gene_biotype:protein_coding \
                   --attribute=gene_biotype:lncRNA \
                   --attribute=gene_biotype:antisense \
                   --attribute=gene_biotype:IG_LV_gene \
                   --attribute=gene_biotype:IG_V_gene \
                   --attribute=gene_biotype:IG_V_pseudogene \
                   --attribute=gene_biotype:IG_D_gene \
                   --attribute=gene_biotype:IG_J_gene \
                   --attribute=gene_biotype:IG_J_pseudogene \
                   --attribute=gene_biotype:IG_C_gene \
                   --attribute=gene_biotype:IG_C_pseudogene \
                   --attribute=gene_biotype:TR_V_gene \
                   --attribute=gene_biotype:TR_V_pseudogene \
                   --attribute=gene_biotype:TR_D_gene \
                   --attribute=gene_biotype:TR_J_gene \
                   --attribute=gene_biotype:TR_J_pseudogene \
                   --attribute=gene_biotype:TR_C_gene

sleep 0.5

cellranger mkref --genome=Homo_sapiens_GRCh38 \
		 --fasta=Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa \
		 --genes=Homo_sapiens.GRCh38.$VERSION.filtered.gtf
```

And then submit the script as an SBATCH job. This can take several hours to run.

```bash
# Submit SBATCH job
sbatch cellranger_filter_human.sh
```

### Generate genome index files

This process is explained in greater detail in the [STAR manual](https://raw.githubusercontent.com/alexdobin/STAR/master/doc/STARmanual.pdf).

The basic options to generate your genome index are as follows:

```bash
--runThreadN NumberOfThreads
--runMode genomeGenerate
--genomeDir /path/to/genomeDir
--genomeFastaFiles /path/to/genome/fasta1 /path/to/genome/fasta2 ...
--sjdbGTFfile /path/to/annotations.gtf
--sjdbOverhang ReadLength-1
```

You will need to create the genome directory (`genomeDir`) prior to generating the genome index. Ensure that `STAR` is in your `PATH` variable (as shown [above](#add-the-tool-to-the-path-variable)), and that you have sufficient CPUs available (otherwise edit script accordingly).

An example of this process (for the human genome) is as follows (`genome_index78_human.sh`). The sequencing with the BD Rhapsody at least gives us read lengths of 78bp, so we need to use 77 for the `--sjdbOverhang` argument.

* The `genomeFastaFiles` and `--sjdbGTFfile` arguments we are setting relate to the CellRanger-filtered files we just created above. As specified in that step, the filtered outputs were placed in a folder called `Homo_sapiens_GRCh38`. Inside that, the genome file is stored inside `fasta`, and the filtered GTF file is stored inside `genes`.
* Just ensure that you have extracted the genes.gtf file &ndash; STAR will throw an error otherwise.
* The reason we go so high with the RAM here (supplied to the `--mem` argument for SBATCH) is by request from M3 Massive &ndash; we should aim to use a proportionate amount of RAM compared to the number of CPUs we request. I.e. there are 48 cores and 320GB RAM per node on the genomics partition, so if we are using half of the cores, we should also use half of the available RAM. This assists the scheduler with assigning when jobs can run.

```bash
# Extract GTF file
gunzip human/Homo_sapiens_GRCh38/genes/genes.gtf.gz
```

```bash
#!/bin/bash
#SBATCH --account=mf33
#SBATCH --no-requeue
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=160G
#SBATCH -t 4:00:00
#SBATCH --partition=genomics
#SBATCH --qos=genomics
#SBATCH --job-name=scRNAseq_Genome_Assemble78

# Load STAR
module load star/2.7.10b

genomeDir="/home/mmacowan/mf33/Databases/ensembl/human"

mkdir -p "${genomeDir}/STARgenomeIndex78"

STAR \
  --runThreadN 24 \
  --genomeDir "${genomeDir}/STARgenomeIndex78/" \
  --runMode genomeGenerate \
  --genomeFastaFiles "${genomeDir}/Homo_sapiens_GRCh38/fasta/genome.fa" \
  --sjdbGTFfile "${genomeDir}/Homo_sapiens_GRCh38/genes/genes.gtf" \
  --sjdbOverhang 77
```