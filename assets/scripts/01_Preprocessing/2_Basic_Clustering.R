# Define a function to run scTransform and find clusters
normalise_and_cluster <- function(srat, PCA_dims = 1:30, cluster_resolution = seq(0.5, 5, 0.5),
                                  output_file) {
  # Check that required values are numeric
  if (!(class(PCA_dims)) == 'integer') { stop('PCA_dims should be a sequence of integer values.') }
  if (!(class(cluster_resolution)) == 'numeric') { stop('cluster_resolution should be a numeric vector.') }
  # Run SCTransform on the data if missing
  if (is.null(srat@assays[['SCT']])) {
    srat <- SCTransform(srat)
  }
  if (!DefaultAssay(srat) == 'SCT') {
    DefaultAssay(srat) <- 'SCT'
  }
  # Run the PCA, UMAP, and find clusters
  srat <- srat %>%
    RunPCA(npcs = max(PCA_dims)) %>%
    RunUMAP(dims = PCA_dims) %>%
    FindNeighbors(dims = PCA_dims) %>%
    FindClusters(resolution = cluster_resolution)
  # Save output
  if (!dir.exists(dirname(output_file))) {
    dir.create(dirname(output_file), recursive = TRUE)
  }
  saveRDS(srat, output_file)
}

# Define a function to automatically annotate clusters
auto_annotate <- function(srat, assay = 'SCT', gene_set_list, clusters) {
  es_max <- sctype_score(scRNAseqData = srat@assays[[assay]]@scale.data, 
                         scaled = TRUE, 
                         gs = gene_set_list$gs_positive,
                         gs2 = gene_set_list$gs_negative)
  # Merge results by cluster
  cluster_results <- do.call('rbind', lapply(unique(srat@meta.data[[clusters]]), function(cl) {
    es_max_cl <- sort(rowSums(es_max[, rownames(srat@meta.data[srat@meta.data[[clusters]] == cl, ])]),
                      decreasing = !0)
    head(data.frame(cluster = cl, type = names(es_max_cl), scores = es_max_cl,
                    ncells = sum(srat@meta.data[[clusters]] == cl)), 10)
  }))
  sctype_scores <- cluster_results %>%
    group_by(cluster) %>%
    top_n(n = 1, wt = scores)
  # Set low-confidence clusters (low ScType score) to 'Unknown'
  sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells / 4] <- 'Unknown'
  print(sctype_scores[,1:3])
  
  srat@meta.data$Auto_Annotate = ''
  for(j in unique(sctype_scores$cluster)) {
    cl_type <- sctype_scores[sctype_scores$cluster == j, ]
    srat@meta.data$Auto_Annotate[srat@meta.data[[clusters]] == j] <- as.character(cl_type$type[1])
  }
  srat@meta.data$Auto_Annotate <- factor(srat@meta.data$Auto_Annotate)
  # Return the Seurat object
  return(srat)
}
