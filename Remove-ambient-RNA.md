# Remove ambient RNA with SoupX

This step is not required for FACS-based single-cell RNAseq experimental methods, including the BD Rhapsody.

## Table of contents

- [Remove ambient RNA with SoupX](#remove-ambient-rna-with-soupx)
  - [Table of contents](#table-of-contents)
  - [Explanation](#explanation)
  - [SoupX](#soupx)
    - [R script to loop SoupX](#r-script-to-loop-soupx)
    - [SoupX steps explained](#soupx-steps-explained)

## Explanation

For droplet-based single-cell RNAseq experiments (such as Drop-seq and 10X Genomics), a certain amount of background mRNAs is present in the dilution that gets distributed into the droplets with cells and sequenced along with them. This produces a degree of background contamination, i.e. RNA contained in the cell solution, but not the cell itself.

These droplet-based methods count unique molecular identifiers (UMIs) for genes across multiple cells, aiming to identify the number of molecules for each gene per cell. Doublets, empty droplets, and cell-free RNA can violate this assumption.

Therefore it is important to correct our count matrixes for cell-free (or ambient) RNA.

## SoupX

To achieve this goal, we will use a tool called SoupX. This tool profiles the "soup" (i.e. the empty droplets) &ndash; that is, the STARsolo raw outputs. It then estimates the cell-specific contamination fraction, and corrects the expression matrix accordingly. You can find more detail about this process [here](https://github.com/constantAmateur/SoupX).

For this process, let's make sure our STARsolo output data is stored in the following way within our local project directory:

```bash
{starsolo_data_folder}
  |
  |---sample1
  |     |
  |     |---filtered
  |     |   |---barcodes.tsv.gz
  |     |   |---features.tsv.gz
  |     |   |---matrix.mtx.gz
  |     |
  |     |---raw
  |         |---barcodes.tsv.gz
  |         |---features.tsv.gz
  |         |---matrix.mtx.gz
  |
  |---sample2 etc.
```

### R script to loop SoupX

**Note**: You will need to install `DropletUtils` from GitHub directly, using the `remotes` package:

```R
remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
```

The R script to loop through the SoupX decontamination step is provided here, and we will go into more detail below.

```R
library(Seurat)
library(SoupX)
library(DropletUtils)

# Define the base folder path
base_fp <- here('path', 'to', 'your', 'starsolo_data')

# Loop through the different sequencing runs to perform the SoupX removal of ambient RNA
for (seq_id in list.files(base_fp)) {
  # Read in the filtered matrix (putative cells) and raw matrix (with empty droplets, a.k.a. "soup")
  # We get two objects of type dgCMatrix
  filt_matrix <- Read10X(data.dir = here(base_fp, seq_id, 'filtered'))
  raw_matrix <- Read10X(data.dir = here(base_fp, seq_id, 'raw'))
  # Create a Seurat object from the sparse matrix
  srat <- CreateSeuratObject(counts = filt_matrix)
  # Create the "SoupChannel" needed by SoupX
  soup_channel <- SoupChannel(raw_matrix, filt_matrix)
  # Create the clusters (in order to define marker genes) required by SoupX
  srat <- SCTransform(srat, verbose = FALSE)
  srat <- RunPCA(srat, verbose = FALSE)
  srat <- RunUMAP(srat, dims = 1:30, verbose = FALSE)
  srat <- FindNeighbors(srat, dims = 1:30, verbose = FALSE)
  srat <- FindClusters(srat, verbose = TRUE)
  # Add clusters to setClusters; setDR is useful for visualisation
  meta <- srat@meta.data
  umap <- srat@reductions$umap@cell.embeddings
  soup_channel <- setClusters(soup_channel, setNames(meta$seurat_clusters, rownames(meta)))
  soup_channel <- setDR(soup_channel, umap)
  # With defined clusters, run the main SoupX function, calculating ambient RNA profile
  # Genes with the highest background expression are typically those for ribosomal proteins
  soup_channel <- autoEstCont(soup_channel)
  # Use roundToInt to ensure you return an output integer matrix
  adj_matrix <- adjustCounts(soup_channel, roundToInt = TRUE)
  # Write the directory with corrected read counts
  DropletUtils::write10xCounts(here(base_fp, seq_id, 'soupX_corrected'), adj_matrix)
  # Gzip the files
  cmd <- paste0('cd ', here(base_fp, seq_id, 'soupX_corrected'), '; gzip -r .')
  system(cmd)
}
```

At the end of this, your STARsolo data folder should have the following structure:

```bash
{starsolo_data_folder}
  |
  |---sample1
  |     |
  |     |---filtered
  |     |   |---barcodes.tsv.gz
  |     |   |---features.tsv.gz
  |     |   |---matrix.mtx.gz
  |     |
  |     |---raw
  |     |   |---barcodes.tsv.gz
  |     |   |---features.tsv.gz
  |     |   |---matrix.mtx.gz
  |     |
  |     |---soupX_corrected
  |     |   |---barcodes.tsv.gz
  |     |   |---features.tsv.gz
  |     |   |---matrix.mtx.gz
  |
  |---sample2 etc.
```

### SoupX steps explained

(YET TO WRITE)