# Define a function to wrap around FastMNN (rewritten to fix SeuratWrappers error)
run_FastMNN <- function(object.list, assay = 'SCT', features = 2000, reduction = 'mnn',
                        verbose = TRUE) {
  # Check that all elements in object.list are Seurat objects
  if (!all(sapply(X = object.list, FUN = inherits, what = "Seurat"))) {
    stop("'object.list' must be a list of Seurat objects", call. = FALSE)
  }
  # Ensure there are at least two Seurat objects for integration
  if (length(x = object.list) < 2) {
    stop("'object.list' must contain multiple Seurat objects for integration", call. = FALSE)
  }
  # Set the default assay for each Seurat object in the list
  for (i in 1:length(object.list)) {
    DefaultAssay(object = object.list[[i]]) <- assay
  }
  # Select integration features if 'features' is numeric
  if (is.numeric(x = features)) {
    if (verbose) {
      message(paste("Computing", features, "integration features"))
    }
    features <- SelectIntegrationFeatures(object.list = object.list, 
                                          nfeatures = features, 
                                          assay = rep(assay, length(x = object.list)))
  }
  # Convert Seurat objects to SingleCellExperiment objects and subset by features
  objects.sce <- lapply(X = object.list, FUN = function(x, f) {
    subsetted_obj <- tryCatch({
      subset(x = x, features = f)
    }, error = function(e) {
      stop("Error in subsetting: ", e$message)
    })
    return(as.SingleCellExperiment(x = subsetted_obj))
  }, f = features)
  # Merge the Seurat objects into a single integrated object
  integrated <- merge(x = object.list[[1]], y = object.list[2:length(x = object.list)])
  # Run FastMNN to perform batch correction
  out <- do.call(what = batchelor::fastMNN, args = objects.sce)
  # Set row and column names for the reduced dimensions
  rownames(x = SingleCellExperiment::reducedDim(x = out)) <- colnames(x = integrated)
  colnames(x = SingleCellExperiment::reducedDim(x = out)) <- paste0(paste0(reduction, '_'), 1:ncol(x = SingleCellExperiment::reducedDim(x = out)))
  # Create a DimReduc object and add it to the integrated Seurat object
  integrated[[reduction.name]] <- CreateDimReducObject(embeddings = SingleCellExperiment::reducedDim(x = out), 
                                                       loadings = as.matrix(SingleCellExperiment::rowData(x = out)), 
                                                       assay = DefaultAssay(object = integrated), key = paste0(reduction, '_'))
  # Extract assay data from the SingleCellExperiment object
  assay_data <- SummarizedExperiment::assay(x = out)
  # Convert the LowRankMatrix to a sparse matrix if necessary
  if (inherits(assay_data, "LowRankMatrix")) {
    rotation <- assay_data@seed@rotation
    components <- assay_data@seed@components
    dense_matrix <- rotation %*% t(components)
    sparse_matrix <- Matrix(dense_matrix, sparse = TRUE)
  } else {
    sparse_matrix <- as(object = assay_data, Class = "sparseMatrix")
  }
  # Create an assay object with the sparse matrix and add it to the integrated Seurat object
  integrated[[paste0(reduction, '.reconstructed')]] <- CreateAssayObject(counts = sparse_matrix)
  # Set the variable features for the new assay
  VariableFeatures(object = integrated[[paste0(reduction, '.reconstructed')]]) <- features
  # Add metadata from the SingleCellExperiment object to the Seurat object
  Tool(object = integrated) <- S4Vectors::metadata(x = out)
  # Log the Seurat command
  integrated <- LogSeuratCommand(object = integrated)
  return(integrated)
}
