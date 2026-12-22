# Figure 2A and 2B. File 6 supplies raw counts as well as the normalized
# counts used for display. Fit DESeq2 on the six integer count columns only.
rna_input <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  ids <- x[["gene"]]
  stopifnot(length(ids) == nrow(x), !anyNA(ids), !anyDuplicated(ids),
            all(nzchar(ids)), !anyDuplicated(names(x)), nrow(x) > 0L,
            identical(sort(x$source_row), seq_len(nrow(x))))
  x <- x[order(x$source_row), ]
  condition <- factor(rep(c("BF", "NBF"), each = 3), levels = c("BF", "NBF"))
  labs <- paste0(condition, "_", 1:3)
  cols <- paste0("count_", labs)
  if (!all(cols %in% names(x))) stop("Missing raw RNA count columns in File 6.")
  raw <- as.matrix(x[, cols, drop = FALSE])
  sample <- paste0("salivary_", labs)
  dimnames(raw) <- list(x$gene, sample)
  stopifnot(is.numeric(raw), all(is.finite(raw)), all(raw >= 0),
            all(raw == floor(raw)), max(raw) <= .Machine$integer.max)
  storage.mode(raw) <- "integer"
  metadata <- data.frame(sample = sample, condition = condition, replicate = rep(1:3, 2),
                         count_column = cols, library_size = colSums(raw), row.names = sample)
  list(raw = raw, metadata = metadata, table = x, labs = labs)
}

analyze_rna <- function(count_file) {
  data <- rna_input(count_file)
  raw <- data$raw
  metadata <- data$metadata
  sample <- metadata$sample
  ids <- rownames(raw)
  pass <- rowMeans(raw) > 3
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = raw[pass, , drop = FALSE],
    colData = metadata[, "condition", drop = FALSE], design = ~ condition
  )
  dds <- DESeq2::DESeq(dds, fitType = "mean", minReplicatesForReplace = 7,
                       parallel = FALSE, quiet = TRUE)
  # Preserve the original independent-filtering alpha. The subsequent
  # reporting threshold for the volcano and the DEG list is 0.05.
  res <- as.data.frame(DESeq2::results(dds, contrast = c("condition", "BF", "NBF"),
                                       alpha = 0.10, pAdjustMethod = "BH"))
  norm <- DESeq2::counts(dds, normalized = TRUE)
  metadata$size_factor <- DESeq2::sizeFactors(dds)[sample]
  stopifnot(identical(rownames(res), ids[pass]), identical(colnames(norm), sample))
  res$Sig <- ifelse(is.na(res$padj), NA_character_,
                    ifelse(res$padj < 0.05 & abs(res$log2FoldChange) >= 1,
                           ifelse(res$log2FoldChange > 0, "Up", "Down"), "None"))
  all <- data.frame(gene = ids, mean_raw_count = rowMeans(raw),
                    passed_mean_filter = pass, res[match(ids, rownames(res)), , drop = FALSE],
                    row.names = ids, check.names = FALSE)
  # Retain all genes with an adjusted P value, including nonsignificant ones.
  deg <- all[!is.na(all$padj), c("gene", names(res)), drop = FALSE]
  deg <- deg[order(deg$pvalue, -deg$log2FoldChange), , drop = FALSE]
  stopifnot(all(is.finite(deg$stat)), !anyDuplicated(deg$gene))
  list(deg = deg, all = all, norm = norm, raw = raw, metadata = metadata)
}
