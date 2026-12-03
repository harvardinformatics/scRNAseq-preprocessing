source("workflow/scripts/regression_utils.R")
opts <- parse_script_args(commandArgs(trailingOnly = TRUE))
args <- opts$positional
seurat <- args[1]
filtered_output <- args[2]
nclusters_output <- args[3]
cluster_ids_output <- args[4]

library("Seurat")
library("glmGamPoi")
library("scater")

options(future.globals.maxSize = 16 * 1024^3)

source("workflow/scripts/silhouette_utils.R")
WORKFLOW_SEED <- set_workflow_seed()

write_cluster_metadata <- function(seurat_obj, nclusters_output, cluster_ids_output) {
  cluster_ids <- levels(Idents(seurat_obj))
  if (is.null(cluster_ids) || length(cluster_ids) == 0) {
    cluster_ids <- sort(unique(as.character(Idents(seurat_obj))))
  }
  cluster_ids <- cluster_ids[!is.na(cluster_ids) & nzchar(cluster_ids)]
  writeLines(cluster_ids, con = cluster_ids_output)
  writeLines(as.character(length(cluster_ids)), con = nclusters_output)
}

seurat <- readRDS(seurat)
# The outliers are cells with few RNA counts or few detected genes, so the QC metrics are computed on the raw
# RNA counts. The input's default assay is SCT, and as.SingleCellExperiment() makes the default assay the main
# experiment: without assay = "RNA", perCellQCMetrics() would measure SCTransform's corrected counts.
sce <- as.SingleCellExperiment(seurat, assay = "RNA")
# No high-mitochondrial criterion: mitochondrial genes are recognisable by name in few species.
qc <- perCellQCMetrics(sce)
low_umi     <- isOutlier(qc$sum, nmads = 3, type = "lower")
low_feature <- isOutlier(qc$detected, nmads = 3, type = "lower")
discard <- low_umi | low_feature
cells_to_keep <- colnames(seurat)[!discard]
rm(sce)
gc(verbose = FALSE)
seurat_filtered<- subset(seurat, cells = cells_to_keep)
# subset() carries the upstream SCT assay, PCA/UMAP embeddings and neighbor graphs into the
# filtered object; this rule recomputes them from RNA counts below. DietSeurat drops that
# baggage (SCT assay, reductions, graphs) while preserving the RNA counts and full metadata.
# Results are unchanged.
DefaultAssay(seurat_filtered) <- "RNA"
seurat_filtered <- DietSeurat(seurat_filtered, assays = "RNA", dimreducs = NULL, graphs = NULL)
rm(seurat)
gc(verbose = FALSE)

# percent.mt is stored as metadata and never filtered on. It counts the mitochondrial features the upstream step
# mapped from the sample's mt_genes list (kept in the object) or, by default, the features matching "(?i)^mt-",
# which finds mitochondrial genes in few species, on the RNA counts; SCTransform regresses out only
# --vars-to-regress (none by default). See regression_utils.R.
seurat_filtered <- add_percent_mt(seurat_filtered, stored_mt_features(seurat_filtered), opts, context = "posthocfilter_mad")
require_min_cells_for_pca(seurat_filtered, context = "posthocfilter_mad")
check_regression_vars(seurat_filtered, opts, context = "posthocfilter_mad")
seurat_filtered <- SCTransform(seurat_filtered, vars.to.regress = opts$vars_to_regress, seed.use = WORKFLOW_SEED, verbose = FALSE)
seurat_filtered <- RunPCA(seurat_filtered, seed.use = WORKFLOW_SEED, verbose = FALSE)
seurat_filtered <- RunUMAP(seurat_filtered, dims = 1:30, seed.use = WORKFLOW_SEED)
seurat_filtered <- FindNeighbors(seurat_filtered, dims = 1:30)
seurat_filtered <- FindClusters(seurat_filtered, random.seed = WORKFLOW_SEED)
seurat_filtered <- add_silhouette_to_metadata(seurat_filtered)
saveRDS(seurat_filtered,file=filtered_output)
write_cluster_metadata(seurat_filtered, nclusters_output, cluster_ids_output)
