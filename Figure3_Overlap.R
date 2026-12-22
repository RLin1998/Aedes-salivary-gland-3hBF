# Leading edges for modules with positive enrichment and BH < 0.05 in both assays.
read_table <- function(path) {
  if (!file.exists(path)) stop("Missing input file ", path)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
}
write_table <- function(x, path) write.csv(x, path, na = "", row.names = FALSE)
read_inputs <- function(root) {
  path <- function(k, file) {
    x <- file.path(root, paste0("MainFigure", k), "Supplementary", file)
    if (file.exists(x)) x else file.path(root, file)
  }
  mem <- read_table(path(1, "Supplementary_File_1_Gene_membership.csv"))
  r <- read_table(path(2, "Supplementary_File_3_RNA.csv"))
  p <- read_table(path(2, "Supplementary_File_4_Proteins.csv"))
  g <- read_table(path(2, "Supplementary_File_5_Module_GSEA.csv"))
  r <- r[r$in_2A_and_2B, ]
  p <- p[p$in_2D, ]
  stopifnot(!anyDuplicated(mem$gene_id), !anyDuplicated(r$gene),
            !anyDuplicated(p$AAEL), !anyNA(p$AAEL), !anyDuplicated(g[c("assay", "ID")]))
  positive <- function(assay) g$ID[g$assay == assay & g$NES > 0 & g$p.adjust < 0.05]
  selected <- intersect(positive("RNA"), positive("Protein"))
  order3 <- c("blue", "yellow", "green")
  if (!setequal(selected, order3)) stop("The Figure 2 module selection changed. Review Figure 3.")
  sets <- split(mem$gene_id, mem$figure_color)[order3]
  list(r = r, p = p, g = g, sets = sets, path = path)
}
rank_score <- function(value, id) {
  stopifnot(!anyDuplicated(id), all(is.finite(value)), !anyNA(id))
  score <- setNames(value, id)
  sort(score[order(id, method = "radix")], decreasing = TRUE)
}
# For a positive weighted enrichment score, take hits through the running maximum.
leading_peak <- function(x, genes) {
  hit <- names(x) %in% genes
  w <- abs(x) * hit
  stopifnot(sum(w) > 0, any(!hit))
  run <- cumsum(w / sum(w) - (!hit) / sum(!hit))
  k <- which.max(run)
  stopifnot(run[k] > -min(run))
  list(genes = intersect(names(x)[seq_len(k)], genes), rank = k, ES = run[k], n = sum(hit))
}
extract_core <- function(g, m, assay, members, ranks = NULL) {
  row <- g[g$ID == m & g$assay == assay, ]
  stopifnot(nrow(row) == 1L, !is.na(row$core_enrichment), row$NES > 0)
  ids <- strsplit(row$core_enrichment, "/", fixed = TRUE)[[1]]
  stopifnot(length(ids) > 0L, !anyDuplicated(ids), all(ids %in% members))
  if (!is.null(ranks)) {
    check <- leading_peak(ranks, members)
    stopifnot(identical(check$genes, ids), check$rank == row$rank, check$n == row$setSize,
              abs(check$ES - row$enrichmentScore) < 1e-9)
  }
  ids
}
get_cores <- function(x) {
  r <- rank_score(x$r$stat, x$r$gene)
  p <- rank_score(x$p$t, x$p$AAEL)
  out <- lapply(names(x$sets), function(m) {
    genes <- x$sets[[m]]
    a <- extract_core(x$g, m, "RNA", genes, r)
    b <- extract_core(x$g, m, "Protein", genes, p)
    list(rna = a, protein = b, shared = intersect(a, b))
  })
  setNames(out, names(x$sets))
}

# For the matched sensitivity analysis, restrict BOTH sets as well as the universe.
overlap_stats <- function(cores, sets, eligible = NULL) {
  tab <- do.call(rbind, lapply(names(sets), function(m) {
    bg <- sets[[m]]
    if (!is.null(eligible)) bg <- intersect(bg, eligible)
    a <- intersect(cores[[m]]$rna, bg)
    b <- intersect(cores[[m]]$protein, bg)
    N <- length(bg)
    R <- length(a)
    P <- length(b)
    K <- length(intersect(a, b))
    stopifnot(N > 0, R > 0, P > 0)
    data.frame(module = m, background_n = N, RNA_n = R, protein_n = P,
               shared_n = K, union_n = R + P - K, jaccard = K / (R + P - K),
               expected_n = R * P / N, RNA_shared_fraction = K / R,
               protein_shared_fraction = K / P,
               pvalue = phyper(K - 1, R, N - R, P, lower.tail = FALSE))
  }))
  tab$BH <- p.adjust(tab$pvalue, "BH")
  tab
}
overlap_summary <- function(x, cores, ids = x$p$AAEL) {
  rbind(data.frame(background = "All module genes", overlap_stats(cores, x$sets)),
        data.frame(background = "Ranked in both assays",
                   overlap_stats(cores, x$sets, intersect(x$r$gene, ids))))
}
feature_table <- function(x, cores) {
  do.call(rbind, lapply(names(cores), function(m) {
    a <- cores[[m]]$rna
    b <- cores[[m]]$protein
    ids <- union(a, b)
    r <- x$r[match(ids, x$r$gene), ]
    p <- x$p[match(ids, x$p$AAEL), ]
    data.frame(module = m, gene = ids, RNA_core = ids %in% a, protein_core = ids %in% b,
               shared = ids %in% intersect(a, b), RNA_ranked = !is.na(r$gene),
               protein_ranked = !is.na(p$AAEL), RNA_log2FC = r$log2FoldChange,
               RNA_BH = r$padj, RNA_call = r$Sig, Accession = p$Accession,
               protein_log2FC = p$logFC, protein_BH = p$adj.P.Val, protein_call = p$Sig,
               NBF_missing = p$WT_missing, BF_missing = p$BF_missing, row.names = NULL)
  }))
}
