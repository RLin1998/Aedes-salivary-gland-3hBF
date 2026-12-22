# Figure 2B and 2D. Select Figure 1C modules, then take the full gene
# membership of each module, including genes outside the UCell signatures.
read_modules <- function(fig1) {
  mem <- read.csv(file.path(fig1, "Supplementary_File_1_Gene_membership.csv"))
  sc <- read.csv(file.path(fig1, "Supplementary_File_2_UCell_by_annotation.csv"))
  stopifnot(!anyDuplicated(mem$gene_id), all(sc$shown_in_1C == (sc$tau >= 0.8)))
  keep <- sort(unique(sc$figure_color[sc$shown_in_1C]))
  stopifnot(length(keep) == 5L, all(keep %in% mem$figure_color))
  split(mem$gene_id, mem$figure_color)[keep]
}

module_gsea <- function(score, modules) {
  stopifnot(!anyDuplicated(names(score)), !anyNA(names(score)), all(is.finite(score)))
  # Deterministic input order for tied scores.
  score <- sort(score[order(names(score), method = "radix")], decreasing = TRUE)
  gs <- lapply(modules, intersect, names(score))
  stopifnot(all(lengths(gs) >= 10), all(lengths(gs) <= 2000))
  terms <- data.frame(term = rep(names(gs), lengths(gs)), gene = unlist(gs, use.names = FALSE))
  set.seed(42)
  out <- as.data.frame(clusterProfiler::GSEA(
    geneList = score, TERM2GENE = terms, exponent = 1, minGSSize = 10,
    maxGSSize = 2000, eps = 1e-10, pvalueCutoff = 1, pAdjustMethod = "BH",
    verbose = FALSE, seed = TRUE, by = "fgsea"
  ))
  stopifnot(setequal(out$ID, names(gs)), all(out$setSize == lengths(gs)[out$ID]))
  out$module_genes <- unname(lengths(modules)[out$ID])
  out$ranked_genes <- length(score)
  out$at_p_floor <- out$pvalue <= 1e-10
  out$leading_edge_n <- lengths(strsplit(out$core_enrichment, "/", fixed = TRUE))
  out[order(-out$NES), ]
}

protein_gsea <- function(z, modules) {
  z <- z[!is.na(z$AAEL) & nzchar(z$AAEL), ]
  module_gsea(setNames(z$t, z$AAEL), modules)
}

figure2_stats <- function(inputs) {
  BiocParallel::register(BiocParallel::SerialParam())
  modules <- read_modules(inputs$modules)
  rna <- analyze_rna(inputs$rna)
  r <- rna$deg
  rg <- module_gsea(setNames(r$stat, r$gene), modules)
  dat <- protein_input(inputs$protein)
  prot <- fit_protein(dat, seed = 42L)
  pg <- protein_gsea(prot$res, modules)
  sens <- protein_sensitivity(dat, modules, prot, pg)
  list(rna = rna, rg = rg, dat = dat, prot = prot, pg = pg, sens = sens, modules = modules)
}
