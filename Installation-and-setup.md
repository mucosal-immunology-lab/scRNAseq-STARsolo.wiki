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

Download the relevant species genome from GENCODE (recommended &ndash; [https://www.gencodegenes.org/](https://www.gencodegenes.org/)) or ENSEMBL (latest release &ndash; [http://ftp.ensembl.org/pub/release-108/](http://ftp.ensembl.org/pub/release-108/)).

You need to download both the GTF file and FASTA (DNA) file for your species. The most comprehensive annotations for your species is highly recommended.

An example using the human GRCh38.p13 GENCODE release 42:

```bash
# Navigate to a database folder - perhaps on the project drive
# Then create a gencode folder, and an organism folder if not present
cd {path_to_db}
mkdir gencode; cd gencode
mkdir human; cd human

# Download the GTF file
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/gencode.v42.chr_patch_hapl_scaff.annotation.gtf.gz

# Download the FASTA file
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/GRCh38.p13.genome.fa.gz

# Decompress everything
gunzip *
```

### Download scRNAseq whitespace files

For many scRNAseq systems, you are required to obtain whitespace files. For Drop-seq, this is not required, but an example of the process for the BD Rhapsody is explained below.

A whitespace file, or barcode whitelist, is a list of all known barcode sequences that have been included in the assay kit and are available during preparation. 
* For example, there are almost 1 million different combinations of the barcode sequences for the BD Rhapsody system.

#### BD Rhapsody whitespace files

The structure of the BD Rhapsody barcode sequences is explained [here](https://teichlab.github.io/scg_lib_structs/methods_html/BD_Rhapsody.html).

STARsolo requires all 3 BD Rhapsody whitespace files.

```bash
# Do this in the same database folder as your downloaded genomes
wget https://teichlab.github.io/scg_lib_structs/data/BD_CLS1.txt
wget https://teichlab.github.io/scg_lib_structs/data/BD_CLS2.txt
wget https://teichlab.github.io/scg_lib_structs/data/BD_CLS3.txt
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

An example of this process (for the human genome) is as follows (`human_genome_index.sh`):

```bash
#!/bin/bash

genomeDir="{path_to_DB}/gencode/human"

STAR \
  --runThreadN 20 \
  --genomeDir "${genomeDir}" \
  --runMode genomeGenerate \
  --genomeFastaFiles "${genomeDir}/GRCh38.p13.genome.fa" \
  --sjdbGTFfile "${genomeDir}/gencode.v42.chr_patch_hapl_scaff.annotation.gtf" \
  --sjdbOverhang 99
```