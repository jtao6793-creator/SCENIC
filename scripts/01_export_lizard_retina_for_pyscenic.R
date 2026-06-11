#!/usr/bin/env Rscript

# Export a Seurat lizard-retina object for pySCENIC.
# Input assumption: combined_clean is a Seurat object, or the RDS itself is a
# Seurat object, and combined_clean$cell_type contains AC/BC/HC/MG/Microglia/OL/
# RCVRN/RGC/RPE labels.

suppressPackageStartupMessages({
  library(Matrix)
})

required_packages <- c("Seurat", "optparse")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Install missing R packages first: ", paste(missing_packages, collapse = ", "))
}

option_list <- list(
  optparse::make_option(c("--seurat_rds"), type = "character", help = "RDS containing combined_clean or a Seurat object"),
  optparse::make_option(c("--outdir"), type = "character", default = "results/lizard_retina_scenic", help = "Output directory"),
  optparse::make_option(c("--assay"), type = "character", default = "RNA", help = "Seurat assay to export"),
  optparse::make_option(c("--slot"), type = "character", default = "counts", help = "Seurat layer/slot to export; use counts for SCENIC"),
  optparse::make_option(c("--cell_type_col"), type = "character", default = "cell_type", help = "Metadata column with cell-type labels"),
  optparse::make_option(c("--min_counts_per_gene"), type = "integer", default = 144, help = "Keep genes with total counts >= this value. Default is 3 counts in 1%% of 48,164 cells."),
  optparse::make_option(c("--min_cells_per_gene"), type = "integer", default = 482, help = "Keep genes detected in at least this many cells. Default is 1%% of 48,164 cells."),
  optparse::make_option(c("--max_cells_per_type"), type = "integer", default = NA, help = "Optional stratified downsampling per cell type; NA exports all cells"),
  optparse::make_option(c("--seed"), type = "integer", default = 123, help = "Random seed for downsampling")
)
opt <- optparse::parse_args(optparse::OptionParser(option_list = option_list))

if (is.null(opt$seurat_rds)) {
  stop("--seurat_rds is required")
}

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)

loaded <- readRDS(opt$seurat_rds)
if (inherits(loaded, "Seurat")) {
  combined_clean <- loaded
} else if (is.environment(loaded) && exists("combined_clean", envir = loaded)) {
  combined_clean <- get("combined_clean", envir = loaded)
} else if (is.list(loaded) && inherits(loaded$combined_clean, "Seurat")) {
  combined_clean <- loaded$combined_clean
} else {
  stop("The RDS must be a Seurat object, an environment containing combined_clean, or a list with combined_clean.")
}

if (!opt$cell_type_col %in% colnames(combined_clean@meta.data)) {
  stop("Metadata column not found: ", opt$cell_type_col)
}

DefaultAssay(combined_clean) <- opt$assay
counts <- Seurat::GetAssayData(combined_clean, assay = opt$assay, slot = opt$slot)
if (!inherits(counts, "dgCMatrix")) {
  counts <- as(counts, "dgCMatrix")
}

cell_info <- combined_clean@meta.data
cell_info$cell_id <- rownames(cell_info)
cell_info$cell_type <- as.character(cell_info[[opt$cell_type_col]])

if (!is.na(opt$max_cells_per_type)) {
  keep_cells <- unlist(lapply(split(cell_info$cell_id, cell_info$cell_type), function(cells) {
    if (length(cells) <= opt$max_cells_per_type) {
      cells
    } else {
      sample(cells, opt$max_cells_per_type)
    }
  }), use.names = FALSE)
  counts <- counts[, keep_cells, drop = FALSE]
  cell_info <- cell_info[keep_cells, , drop = FALSE]
}

message("Cell-type table after optional downsampling:")
print(table(cell_info$cell_type))

gene_total_counts <- Matrix::rowSums(counts)
gene_detected_cells <- Matrix::rowSums(counts > 0)
keep_genes <- names(gene_total_counts)[gene_total_counts >= opt$min_counts_per_gene & gene_detected_cells >= opt$min_cells_per_gene]
counts <- counts[keep_genes, , drop = FALSE]

message("Exporting ", nrow(counts), " genes x ", ncol(counts), " cells.")

# pySCENIC CLI expects a text expression matrix with cells as rows and genes as columns.
expr_t <- as.matrix(Matrix::t(counts))
expr_file <- file.path(opt$outdir, "expr_matrix.cells_x_genes.tsv")
write.table(expr_t, file = expr_file, sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

metadata_file <- file.path(opt$outdir, "cell_metadata.tsv")
write.table(cell_info[colnames(counts), , drop = FALSE], file = metadata_file, sep = "\t", quote = FALSE, row.names = FALSE)

gene_stats <- data.frame(
  gene = rownames(counts),
  total_counts = gene_total_counts[rownames(counts)],
  detected_cells = gene_detected_cells[rownames(counts)],
  stringsAsFactors = FALSE
)
write.table(gene_stats, file = file.path(opt$outdir, "gene_filter_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(rownames(counts), con = file.path(opt$outdir, "genes_kept.txt"))

message("Wrote: ", expr_file)
message("Wrote: ", metadata_file)
