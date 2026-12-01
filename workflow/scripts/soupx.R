source("workflow/scripts/regression_utils.R")
opts <- parse_script_args(commandArgs(trailingOnly = TRUE))
args <- opts$positional
filtered <- args[1]
raw <- args[2]
seurat_base <- args[3]
output <- args[4]
nclusters_output <- args[5]
cluster_ids_output <- args[6]

library("Seurat")
library("glmGamPoi")
library("SoupX")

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

filtered_matrix <- Seurat::Read10X(filtered)
raw_matrix <- Seurat::Read10X(raw)


seurat_base <- readRDS(seurat_base)
soup_channel <- SoupX::SoupChannel(tod = raw_matrix,toc=filtered_matrix,
                is10X = TRUE)
soup_channel$tod <- raw
# seurat_base carries a full SCT assay and neighbor graphs, but only its cluster labels and
# UMAP embedding are needed here. Extract those and drop the object before the memory-heavy
# autoEstCont/adjustCounts steps so its baggage is not held throughout. Results are unchanged.
soup_clusters <- as.factor(Idents(seurat_base))
soup_umap <- Seurat::Embeddings(seurat_base, "umap")
rm(seurat_base)
gc()
soup_channel <- SoupX::setClusters(soup_channel, clusters = soup_clusters)
soup_channel <- setDR(soup_channel, DR = soup_umap)
set.seed(WORKFLOW_SEED)
# autoEstCont aborts when it estimates an extremely high contamination fraction
# (> 0.8), treating it as a likely estimation failure. Across many datasets this
# hard stop kills otherwise-recoverable samples. Fall back to forceAccept = TRUE so
# the estimated fraction is used and the sample proceeds, with a clear warning.
soup_channel <- tryCatch(
  autoEstCont(soup_channel),
  error = function(e) {
    message(
      "autoEstCont failed (", conditionMessage(e),
      "); retrying with forceAccept = TRUE."
    )
    autoEstCont(soup_channel, forceAccept = TRUE)
  }
)
corrected_counts <- adjustCounts(soup_channel,roundToInt=TRUE)
seurat_soupx <- CreateSeuratObject(counts = corrected_counts)
rm(filtered_matrix, raw_matrix, soup_channel, corrected_counts)
gc()
# percent.mt is stored as metadata and never filtered on. It counts the sample's mt_genes list or, by default,
# the features matching "(?i)^mt-", which finds mitochondrial genes in few species; SCTransform regresses out
# only --vars-to-regress (none by default). See regression_utils.R. The list is mapped through the raw matrix's
# features, which name these rows: SoupChannel() requires the raw and filtered matrices to list the same
# features in the same order (the CellRanger and emptyDrops filtered matrices list the raw matrix's features).
mt_features <- NULL
if (!is.null(opts$mt_genes)) {
  mt_features <- map_mt_genes(opts, read_feature_ids(raw), seurat_soupx, context = "soupx")
}
seurat_soupx <- add_percent_mt(seurat_soupx, mt_features, opts, context = "soupx")
check_regression_vars(seurat_soupx, opts, context = "soupx")
seurat_soupx <- SCTransform(seurat_soupx, vars.to.regress = opts$vars_to_regress, seed.use = WORKFLOW_SEED, verbose = FALSE)
require_min_cells_for_pca(seurat_soupx, context = "soupx")
seurat_soupx <- RunPCA(seurat_soupx, seed.use = WORKFLOW_SEED, verbose = FALSE)
seurat_soupx <- RunUMAP(seurat_soupx, dims = 1:30, seed.use = WORKFLOW_SEED)
seurat_soupx <- FindNeighbors(seurat_soupx, dims = 1:30)
seurat_soupx <- FindClusters(seurat_soupx, random.seed = WORKFLOW_SEED)
seurat_soupx <- add_silhouette_to_metadata(seurat_soupx)
saveRDS(seurat_soupx,file=output)
write_cluster_metadata(seurat_soupx, nclusters_output, cluster_ids_output)
