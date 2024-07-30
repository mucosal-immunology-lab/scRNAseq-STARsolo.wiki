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
    - [ScType auto-annotation](#sctype-auto-annotation)
  - [3) Doublet detection](#3-doublet-detection)
    - [Run DoubletFilter](#run-doubletfilter)
    - [Inspect doublet distribution](#inspect-doublet-distribution)
  - [4) Remove doublets and lowly-expressed genes](#4-remove-doublets-and-lowly-expressed-genes)
  - [5) Batch correction](#5-batch-correction)
    - [5.1) FastMNN](#51-fastmnn)
    - [5.2) Harmony](#52-harmony)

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
pkgs <- c('Seurat', 'doParallel', 'dplyr', 'data.table', 'here', 'Matrix', 'scuttle', 'SingleCellExperiment')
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

### ScType auto-annotation

Next we can run [ScType](https://github.com/IanevskiAleksandr/sc-type) &ndash; this is a quick auto-annotation tool that uses marker genes. By default, the tool developers provide marker genes for a broad range of human cell types. However, this can in theory be adapted to any organism and any cell type with a custom marker set.

Once we have our gene set list prepared, shown below, the `auto_annotate()` function provided in `2_Basic_Clustering.R` will run ScType and add the annotations to the Seurat object.

**Function options**

| Parameter | Description |
| --- | --- |
| `srat` | The input Seurat object |
| `assay` | The name of the assay object you want to use for running ScType (default: `'SCT'`) |
| `gene_set_list` | A prepared ScType-formatted gene set list |
| `clusters` | The clusters to apply the ScType method - e.g. the names of one of clusters you identified above, such as `SCT_snn_res.1` |

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('here', 'Seurat', 'dplyr', 'ggplot2', 'ggpubr')
pacman::p_load(char = pkgs)

# Load the script file
source(here('script', '01_Preprocessing', '2_Basic_Clustering.R'))

# Retrieve Seurat from previous step
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step2.rds'))

# Load the gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")

# Load the cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

# Load the ScType database (HUMAN genes - you can substitute for your own list)
db <- 'https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx'
tissue <- c('Lung', 'Immune system')
gs_list <- gene_sets_prepare(db, tissue)

# Run the auto-annotation of the Seurat object
srat <- auto_annotate(srat, 
                      assay = 'SCT', 
                      gene_set_list = gs_list, 
                      clusters = 'SCT_snn_res.1')

# Plot the result
DimPlot(srat, 
        reduction = 'umap', 
        label = TRUE, 
        repel = TRUE, 
        group.by = 'Auto_Annotate') +
  theme_pubr(legend = 'right')

# Save the resulting Seurat to file
saveRDS(srat, here('output', '01_Preprocessing', 'srat_step2.1.rds'))
```

<div align="center">
<img src="assets/images/auto_annotate.png" width=80%>
</div>

It is important to note that the **automatic annotations can indeed be incorrect**, and could be influenced by other factors, such as doublets and batch effects to name just two. This is highlighted in the plot below, which shows that all cells are CD45+ cells (*PTPRC* is the human CD45 gene), despite the fact ScType identified fibroblasts and alveolar epithelial cells. Instead, these annotations are designed to offer a broad idea as to what cell types are likely present &ndash; other quick checks can include checking *EPCAM* for epithelial cells and *PTPRC* (CD45) for immune cells.

<div align="center">
<img src="assets/images/epcam_cd45.png" width=80%>
</div>

## 3) Doublet detection

Doublets are instances where two or more cells were encapsulated within a single well/droplet and therefore sequenced together, resulting in a combined gene expression profile. There are a few important reasons we require doublet filtering:

* **Preventing misclassification**: doublets can be mistaken for unique cell types or states, confounding interpretation downstream.
* **Enhancing data quality**: removing doublets improves the overall data quality by ensuring that each gene expression profile corresponds to a single cell.
* **Improving clustering and dimensionality reduction**: doublets can introduce noise and artifacts into clustering algorithms and dimensionality reduction techniques, potentially skewing results.
* **Ensuring accurate marker identification**: doublets can distort identification of marker genes specific to certain cell types, affecting characterisation of these cell populations.

### Run DoubletFilter

In order to remove these, we provide a script [`3_Doublet_Filtering.R`](assets/scripts/01_Preprocessing/3_Doublet_Filtering.R) that contains a function called `run_DoubletFinder_per_library()` that will identify doublets. 

As the name suggests, this is a wrapper function around the popular [DoubletFilter](https://github.com/chris-mcginnis-ucsf/DoubletFinder) R package *(image below is from their GitHub page)*. It handles the data preparation, parameter selection, and remerging of data for multiple library preparations. 

<img src="assets/images/DoubletFinderOverview.png">

This function requires a high degree of memory to run as a result of multiple SCTransform normalisation tasks &ndash; this is compounded further if you choose to run the function in parallel. Therefore, this is a task probably best run on the M3 MASSIVE cluster.

**Function options**

| Parameter | Description |
| --- | --- |
| `srat_file_path` | The file path to Seurat `.rds` object &ndash; in most cases this will be the output from Step 2 (or 2.1 if you ran the auto-annotation step) |
| `output_file` | The file path for the output Seurat object |
| `library_ids` | A character vector of the library run names to be run. These will be used to subset the Seurat object in order to run doublet filtering for each library separately |
| `library_subset_var` | The metadata variable that contains the library IDs you set above. Unless you specifically set another variable, this is probably just called `'sample'`, and was set when merging your individual Seurat runs. (Default: `'sample'`) |
| `resolution` | The resolution for finding clusters prior to pK identification (used for automated no ground-truth parameter selection). (Default: `5`) |
| `min_pc2` | Optional setting to override using the number of significant principle components for PCA and UMAP calculation, also prior to pK identification. (Default: `NULL`) |
| `project_name` | A name for the Seurat object. (Default: `'Project'`) |
| `cores` | The number of cores to be used for parallel processing. (Default: `1`) |

```R
# Install non-CRAN/Bioconductor packages
remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
remotes::install_github('samuel-marsh/scCustomize')

# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('here', 'Seurat', 'parallel', 'doParallel', 'readr',
          'DoubletFinder', 'scCustomize', 'stringr')
pacman::p_load(char = pkgs)

# Load the script file
source(here('script', '01_Preprocessing', '3_Doublet_Filtering.R'))

# Run custom DoubletFinder function to process each library independently
run_DoubletFinder_per_library(srat_file_path = here('output', '01_Preprocessing', 'srat_step2.1.rds'), 
                              output_file = here('output', '01_Preprocessing', 'srat_step3.rds'),
                              library_ids = library_ids, 
                              library_subset_var = 'sample',
                              resolution = 5,
                              project_name = 'Silicosis',
                              cores = 4)
```

### Inspect doublet distribution

From here, we can visualise the distribution of doublets on a UMAP plot.

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('here', 'Seurat', 'dplyr', 'ggplot2', 'ggpubr')
pacman::p_load(char = pkgs)

# Recover the Seurat object
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step3.rds'))

# Perform PCA and UMAP calculations
srat <- SCTransform(srat) %>%
  RunPCA(srat) %>%
  RunUMAP(srat, dims = 1:30)

# Plot the UMAP to visualise doublets
p <- DimPlot(srat, reduction = 'umap', 
             label = FALSE, group.by = 'Doublets', 
             cols = c('darkred', 'grey60')) +
        theme_pubr(legend = 'right')
ggsave(here('figures', '01_Preprocessing', '3_doublet_plot.png'), 
       p, width = 20, height = 18, units = 'cm')
```

<div align="center">
<img src="assets/images/doublet_plot.png" width=80%>
</div>

## 4) Remove doublets and lowly-expressed genes

We should now remove the identified doublets. While we are doing this we can also remove lowly expressed genes. For example, by default, the `keep_singlets()` function in the script file [`4_Remove_Doublets.R`](assets/scripts/01_Preprocessing/4_Remove_Doublets.R) will remove genes that are not expressed in at least 3 cells.

**Function options**

| Parameter | Description |
| --- | --- |
| `srat` | The input Seurat object |
| `min_gene_count` | The number of cells a gene should be expressed in to be retained |
| `PCA_dims` | The PCA dimensions to use. (Default: `1:30`) |
| `cluster_resolution` | Resolutions at which to detect clusters &ndash; either a single value, or a sequence. (Default: `seq(0.5, 5, 0.5)`) |
| `output_file` | The file path of the Seurat RDS output (recommended value shown below). |

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('here', 'Seurat', 'dplyr')
pacman::p_load(char = pkgs)

# Retrieve script
source(here('scripts', '01_Preprocessing', '4_Remove_Doublets.R'))

# Recover Seurat object
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step3.rds'))

# Remove doublets
keep_singlets(srat,
              min_gene_count = 3, 
              PCA_dims = 1:30, 
              cluster_resolution = seq(0.5, 5, 0.5),
              output_file = here('output', '01_Preprocessing', 'srat_step4.rds'))
```

## 5) Batch correction

There are 3 main types of batch correction:

1) Correction based on gene expression
2) Correction based on embedding
3) Correction based on integrating graphs

While the first option generally loses a lot of biological information, the latter two seem to perform well - the best option will however we data-dependent. 

Some examples of these approaches, along with a good summary can be found in this paper: https://www.nature.com/articles/s41592-021-01336-8.
The paper also reported the development of a snakemake pipeline for testing multiple methods on a single dataset (which has not been trialed by our lab to date).

For now, we will cover two embedding-based approaches: **FastMNN** and **Harmony**. The `RunFastMNN()` function from SeuratWrappers seems to have an [issue](https://github.com/satijalab/seurat-wrappers/issues/159) running, at least on Linux systems, so we have rewritten it slightly to hopefully address the problem. It is provided here in [`5_Batch_Correction.R`](assets/scripts/01_Preprocessing/5_Batch_Correction.R) as `run_FastMNN()`.

These steps are typically very memory intensive, particularly with larger numbers of runs. We will also place the outputs in a new folder to keep our outputs organised.

### 5.1) FastMNN

In preparation for FastMNN batch correction, you need to split your Seurat object by some metadata feature you wish to correct for. Here we are correcting for library differences, but this could be any categorical metadata value you need to correct for.

The `features` argument of `run_FastMNN()` sets the number of highly variable features that should be used for batch correction.

When running the UMAP set, it is wise to set the `reduction.name` to something other than `'umap'`. This way you won't lose the original UMAP which can be useful for comparison.

```R
# Load the required packages (ensure you have BiocManager and pacman installed)
pkgs <- c('here', 'Seurat', 'dplyr', 'batchelor', 'SummarizedExperiment')
pacman::p_load(char = pkgs)

# Retrieve script
source(here('scripts', '01_Preprocessing', '5_Batch_Correction.R'))

# Recover Seurat object
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step4.rds'))

# Run FastMNN batch correction
srat <- srat %>%
  SplitObject(split.by = 'sample') %>%
  run_FastMNN(assay = 'SCT', features = 2000) %>%
  RunUMAP(reduction = 'mnn', assay = 'SCT', dims = 1:30, reduction.name = 'mnn_umap') %>%
  FindNeighbors(reduction = 'mnn', dims = 1:30) %>%
  FindClusters()

# Save the corrected Seurat, creating the batch correction folder if needed
output_file <- here('output', '02_BatchCorrection', 'srat_step5_FastMNN.rds')
if(!dir.exists(dirname(output_file))) {
    dir.create(dirname(output_file), recursive = TRUE)
}
saveRDS(srat, output_file)
```

### 5.2) Harmony