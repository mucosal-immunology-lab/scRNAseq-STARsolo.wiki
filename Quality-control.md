## Table of contents

- [Quality control](#quality-control)
  - [0) SoupX correction](#0-soupx-correction)
    - [Extract your export files :outbox\_tray:](#extract-your-export-files-outbox_tray)
    - [Perform SoupX correction :ramen:](#perform-soupx-correction-ramen)
  - [1) Low-pass filtering and Seurat assembly](#1-low-pass-filtering-and-seurat-assembly)
    - [Scuttle :crab:](#scuttle-crab)
    - [Perform filtering and assembly :broom::building\_construction:](#perform-filtering-and-assembly-broombuilding_construction)
    - [1.1) Prepare Seurat object for Velocyto data](#11-prepare-seurat-object-for-velocyto-data)
  - [2) Basic clustering](#2-basic-clustering)
    - [Normalise and cluster](#normalise-and-cluster)

# Quality control

## 0) SoupX correction

In addition to cell-specific mRNAs of interest, droplet-based single-cell RNA sequencing experiments also capture ambient mRNAs that are present in the input solution. This contamination is ubiquitous and can vary hugely between experiments (2% - 50%), although ~10% is common.

To address this issue and remove this ambient mRNA as best as possible, we will use the [SoupX](https://github.com/constantAmateur/SoupX) R package.

An R function to handle this step is available here: [0_SoupX.R](./assets/scripts/01_Preprocessing/0_SoupX.R).

### Extract your export files :outbox_tray:

From the mapping step, we have an output archive called `export_files.tar.gz`, which contains the collected outputs from STARsolo and requires extraction. 

It is a good idea to start organising our data early, because pre-processing and analysis of scRNAseq data will results in a large number of files. Consider placing your export files similar to below for this step:

```bash
project_directory
├── scripts/
│   └── 01_Preprocessing/
│       └── 0_SoupX.R
└── input/
    └── 01_scRNAseq/
        └── export_files.tar.gz
```

Extract the archive as follows:

```bash
# Extract the gzip archive from the main project directory
tar -xzvf input/01_scRNAseq/export_files.tar.gz
```

### Perform SoupX correction :ramen:

The R function `soupX_correction()` will run SoupX on each run, and write the corrected read counts to a new directory inside each run folder called `soupX_corrected`.

**Function options**

| Parameter | Description |
| --- | --- |
| `export_directory` | The file path of your extracted `export_files.tar.gz`. |
| `data_option` | The STARsolo output subdirectory to use for count data. (Default: `GeneFull_Ex50pAS`) |
| `PCA_dims` | The PCA dimensions for SoupX data correction. (Default: `1:30`) |

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('here', 'SoupX', 'Seurat', 'DropletUtils')
pacman::p_load(char = pkgs)

# Load the script file
source(here('scripts', '01_Preprocessing', '0_SoupX.R'))

# Run SoupX correction
soupX_correction(export_directory = here('input', '01_scRNAseq', 'export_files'), 
                 data_option = 'GeneFull_Ex50pAS', 
                 PCA_dims = 1:30)
```

## 1) Low-pass filtering and Seurat assembly

Now that we have our SoupX-corrected data, we can begin with some low-pass filtering to remove poor quality cells, followed by assembly of a merged Seurat object that combines all runs.

The main goals of this step are to remove cells with:

* Very low RNA counts
* Very few different genes expressed
* High mitochondrial gene expression
* Low gene expression complexity

An R script with the functions to handle this step is available here: [1_Seurat_Assembly.R](./assets/scripts/01_Preprocessing/1_Seurat_Assembly.R).

### Scuttle :crab:

Regardless of your choice, Scuttle-generated information is added to the Seurat metadata. The choice comes down to whether you decide to use this as the means of filtering your cells &ndash; you may instead decide that a standard, hard threshold suits your data best. This is highly data dependent, and may require a few rounds of testing.

### Perform filtering and assembly :broom::building_construction:

The R function `filter_and_assemble_Seurat()` will create a Seurat object for each run (in parallel if multiple cores are provided), and add a range of QC metrics. It will then filter cells based on either Scuttle-defined or manual thresholds, and merge the Seurat objects together via the `scCustomize` R package.

**Function options**

| Parameter | Description |
| --- | --- |
| `export_directory` | The file path of your extracted `export_files.tar.gz`. |
| `output_file` | The file path of the Seurat RDS output (recommended value shown below). |
| `data_option` | The STARsolo output subdirectory to use for count data. This must match the value used for SoupX correction. (Default: `'GeneFull_Ex50pAS'`) |
| `project_name` | A name for the Seurat object. (Default: `'Project'`) |
| `cores` | The number of cores to be used for parallel processing. (Default: `1`) |
| `use_scuttle_thresholds` | Boolean option for whether to use the Scuttle-defined thresholds for cell filtering. Setting this to `TRUE` will mean none of the manual thresholds are used. (Default: `FALSE`) |
| `min_RNA_count` | The minimum RNA count for a cell to be retained. (Default: `1000`) |
| `min_RNA_features` | The minimum number of different genes for a cell to be retained. (Default: `300`) |
| `max_percent_Mito` | The maximum percentage of mitochondrial RNA to allow retention. (Default: `25`) |
| `min_log10GenesPerUMI` | The minimum RNA complexity for a cell to be retained. (Default: `0.8`) |

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- ('Seurat', 'doParallel', 'dplyr', 'data.table', 'here', 'Matrix', 'scuttle', 'SingleCellExperiment')
pacman::p_load(char = pkgs)

# Load the script file
source(here('script', '01_Preprocessing', '1_Seurat_Assembly.R'))

# Filter and assemble the Seurat object
filter_and_assemble_Seurat(export_directory = here('input', '01_scRNAseq', 'export_files'),
                           output_file = here('output', '01_Preprocessing', 'srat_step1.rds'),
                           data_option = 'GeneFull_Ex50pAS',
                           project_name = 'Silicosis Project',
                           cores = 4, 
                           use_scuttle_thresholds = FALSE,
                           min_RNA_count = 1000, 
                           min_RNA_features = 300, 
                           max_percent_Mito = 25, 
                           min_log10GenesPerUMI = 0.8)
```

### 1.1) Prepare Seurat object for Velocyto data

At this point, we should also prepare a Seurat object for the Velocyto spliced/unspliced counts. This will be important downstream for anything relating to RNA velocity or pseudotime etc.

The R function `assemble_Velocyto_Seurat()` will create a Seurat object with an assay element for each of the spliced and unspliced counts, then merge all runs together.

**Function options**

| Parameter | Description |
| --- | --- |
| `export_directory` | The file path of your extracted `export_files.tar.gz`. |
| `output_file` | The file path of the Seurat RDS output (recommended value shown below). |
| `project_name` | A name for the Seurat object. (Default: `'Project'`) |
| `cores` | The number of cores to be used for parallel processing. (Default: `1`) |

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('Seurat', 'doParallel', 'dplyr', 'data.table', 'here', 'Matrix')
pacman::p_load(char = pkgs)

# Load the script file
source(here('script', '01_Preprocessing', '1_Seurat_Assembly.R'))

# Assemble the Velocyto spliced/unspliced data
srat_spliced <- assemble_Velocyto_Seurat(export_directory = here('input', '01_scRNAseq', 'export_files'),
                                         output_file = here('output', '01_Preprocessing', 'srat_spliced_step1.1.rds'),
                                         project_name = 'Silicosis Project',
                                         cores = 4)
```

## 2) Basic clustering

We will now normalise our data using SCTransform from the Seurat package, and run PCA and UMAP calculations, followed by cluster detection.

* scTransform is a modeling framework for the normalization and variance stabilization of molecular count data from scRNA-seq experiments. It omits the need for heuristic steps including pseudocount addition or log-transformation and improves common downstream analytical tasks such as variable gene selection, dimensional reduction, and differential expression.
* **We will make use the updated scTransform version 2, which is the default in Seurat v5.**

An R script with the functions to handle this step is available here: [2_Basic_Clustering.R](./assets/scripts/01_Preprocessing/2_Basic_Clustering.R).

### Normalise and cluster

The R function `normalise_and_cluster()` will run scTransform normalisation of the input Seurat object, PCA and UMAP calculations, and detection of clusters. By default, the function will run the `Seurat::FindClusters()` function for resolutions between 0.5 &ndash; 5, at intervals of 0.5.

**Function options**

| Parameter | Description |
| --- | --- |
| `srat` | An input Seurat object |
| `PCA_dims` | The PCA dimensions to use. (Default: `1:30`) |
| `cluster_resolution` | Resolutions at which to detect clusters &ndash; either a single value, or a sequence. (Default: `seq(0.5, 5, 0.5)`) |
| `output_file` | The file path of the Seurat RDS output (recommended value shown below). |

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('here', 'Seurat', 'dplyr', 'doParallel', 'ggplot2', 'ggpubr')
pacman::p_load(char = pkgs)

# Load the script file
source(here('script', '01_Preprocessing', '2_Basic_Clustering.R'))

# Retrieve Seurat from previous step
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step1.rds'))

# Normalise and find clusters
srat <- normalise_and_cluster(srat,
                              PCA_dims = 1:30,
                              cluster_resolution = seq(0.5, 5, 5),
                              output_file = here('output', '01_Preprocessing', 'srat_step2.rds'))

# Prepare a DimPlot for each resolution to determine appropriate level for annotation
cluster_res_plots <- foreach(i = seq(0.5, 5, 0.5)) %do% {
    DimPlot(srat, 
            group.by = paste0('SCT_snn_res.', i), 
            label = TRUE, 
            label.size = 2) +
        theme_pubr(base_size = 6, legend = 'none')
}

# Save DimPlots to file (create directory if missing)
output_file <- here('figures', '01_Preprocessing', '2_cluster_resolution.png')
if(!dir.exists(dirname(output_file))) {
    dir.create(dirname(output_file), recursive = TRUE)
}
ggsave(output_file, ggarrange(plotlist = cluster_res_plots, nrow = 2, ncol = 5),
       width = 30, height = 12, units = 'cm')
```