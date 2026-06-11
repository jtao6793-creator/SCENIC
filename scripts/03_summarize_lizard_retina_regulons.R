#!/usr/bin/env Rscript

# Summarize pySCENIC regulon AUC by lizard-retina cell type and create a
# binary regulon activity matrix for cell-type-specific TF prioritization.

required_packages <- c("optparse")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Install missing R packages first: ", paste(missing_packages, collapse = ", "))
}

option_list <- list(
  optparse::make_option(c("--auc_csv"), type = "character", default = "results/lizard_retina_scenic/regulon_auc.csv", help = "pySCENIC AUCell CSV"),
  optparse::make_option(c("--metadata"), type = "character", default = "results/lizard_retina_scenic/cell_metadata.tsv", help = "Cell metadata TSV from 01_export_lizard_retina_for_pyscenic.R"),
  optparse::make_option(c("--outdir"), type = "character", default = "results/lizard_retina_scenic/summary", help = "Output directory"),
  optparse::make_option(c("--cell_type_col"), type = "character", default = "cell_type", help = "Cell-type column in metadata"),
  optparse::make_option(c("--top_n"), type = "integer", default = 20, help = "Number of top regulons to report per cell type")
)
opt <- optparse::parse_args(optparse::OptionParser(option_list = option_list))

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

read_auc <- function(path) {
  auc <- read.csv(path, check.names = FALSE, row.names = 1)
  auc <- as.matrix(auc)
  storage.mode(auc) <- "numeric"
  auc
}

auc_cells_x_regulons <- read_auc(opt$auc_csv)
metadata <- read.delim(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE)
if (!"cell_id" %in% colnames(metadata)) {
  stop("metadata must contain a cell_id column")
}
if (!opt$cell_type_col %in% colnames(metadata)) {
  stop("metadata column not found: ", opt$cell_type_col)
}
rownames(metadata) <- metadata$cell_id

# pySCENIC usually writes cells x regulons. If the matrix is regulons x cells,
# transpose by matching metadata cell IDs.
if (sum(rownames(auc_cells_x_regulons) %in% metadata$cell_id) < sum(colnames(auc_cells_x_regulons) %in% metadata$cell_id)) {
  auc_cells_x_regulons <- t(auc_cells_x_regulons)
}

common_cells <- intersect(rownames(auc_cells_x_regulons), metadata$cell_id)
if (length(common_cells) == 0) {
  stop("No overlapping cell IDs between AUC CSV and metadata")
}
auc_cells_x_regulons <- auc_cells_x_regulons[common_cells, , drop = FALSE]
metadata <- metadata[common_cells, , drop = FALSE]
cell_type <- metadata[[opt$cell_type_col]]

binarize_one_regulon <- function(x) {
  x <- as.numeric(x)
  if (length(unique(x[is.finite(x)])) < 3) {
    return(rep(FALSE, length(x)))
  }
  km <- kmeans(x, centers = 2, iter.max = 100, nstart = 25)
  centers <- sort(as.numeric(km$centers))
  threshold <- mean(centers)
  if (!is.finite(threshold) || threshold <= min(x) || threshold >= max(x)) {
    threshold <- as.numeric(stats::quantile(x, 0.95, na.rm = TRUE))
  }
  x >= threshold
}

binary_cells_x_regulons <- apply(auc_cells_x_regulons, 2, binarize_one_regulon)
if (is.null(dim(binary_cells_x_regulons))) {
  binary_cells_x_regulons <- matrix(binary_cells_x_regulons, ncol = 1, dimnames = list(common_cells, colnames(auc_cells_x_regulons)))
}
rownames(binary_cells_x_regulons) <- common_cells

mean_auc_by_type <- rowsum(auc_cells_x_regulons, group = cell_type) / as.vector(table(cell_type)[rownames(rowsum(auc_cells_x_regulons, group = cell_type))])
active_fraction_by_type <- rowsum(binary_cells_x_regulons + 0, group = cell_type) / as.vector(table(cell_type)[rownames(rowsum(binary_cells_x_regulons + 0, group = cell_type))])

normalize_prob <- function(x) {
  x <- pmax(as.numeric(x), 0)
  if (sum(x) == 0) {
    rep(1 / length(x), length(x))
  } else {
    x / sum(x)
  }
}
js_divergence <- function(p, q) {
  m <- 0.5 * (p + q)
  kl <- function(a, b) sum(ifelse(a == 0, 0, a * log2(a / b)))
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}
rss <- function(values_by_type) {
  p <- normalize_prob(values_by_type)
  vapply(seq_along(p), function(i) {
    q <- rep(0, length(p)); q[i] <- 1
    1 - sqrt(js_divergence(p, q))
  }, numeric(1))
}

rss_by_type <- t(apply(mean_auc_by_type, 2, rss))
colnames(rss_by_type) <- rownames(mean_auc_by_type)

write.csv(auc_cells_x_regulons, file = file.path(opt$outdir, "regulon_auc_cells_x_regulons.csv"), quote = FALSE)
write.csv(binary_cells_x_regulons + 0, file = file.path(opt$outdir, "binary_regulon_activity_cells_x_regulons.csv"), quote = FALSE)
write.csv(mean_auc_by_type, file = file.path(opt$outdir, "mean_regulon_auc_by_cell_type.csv"), quote = FALSE)
write.csv(active_fraction_by_type, file = file.path(opt$outdir, "active_fraction_by_cell_type.csv"), quote = FALSE)
write.csv(rss_by_type, file = file.path(opt$outdir, "regulon_specificity_score_by_cell_type.csv"), quote = FALSE)

top_tables <- do.call(rbind, lapply(colnames(rss_by_type), function(ct) {
  ord <- order(rss_by_type[, ct], decreasing = TRUE)
  regulons <- rownames(rss_by_type)[ord][seq_len(min(opt$top_n, nrow(rss_by_type)))]
  data.frame(
    cell_type = ct,
    rank = seq_along(regulons),
    regulon = regulons,
    rss = rss_by_type[regulons, ct],
    mean_auc = mean_auc_by_type[ct, regulons],
    active_fraction = active_fraction_by_type[ct, regulons],
    stringsAsFactors = FALSE
  )
}))
write.csv(top_tables, file = file.path(opt$outdir, "top_regulons_by_cell_type.csv"), row.names = FALSE, quote = FALSE)

if (requireNamespace("pheatmap", quietly = TRUE)) {
  selected <- unique(top_tables$regulon)
  pdf(file.path(opt$outdir, "top_regulons_mean_auc_heatmap.pdf"), width = 10, height = 12)
  pheatmap::pheatmap(t(scale(t(mean_auc_by_type[, selected, drop = FALSE]))), cluster_rows = TRUE, cluster_cols = TRUE)
  dev.off()
  pdf(file.path(opt$outdir, "top_regulons_active_fraction_heatmap.pdf"), width = 10, height = 12)
  pheatmap::pheatmap(active_fraction_by_type[, selected, drop = FALSE], cluster_rows = TRUE, cluster_cols = TRUE)
  dev.off()
}

message("Wrote summary files to: ", opt$outdir)
