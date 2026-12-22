# Optional checks reusing the protein fit from Figure 2. Run from the package root.
# Rscript --vanilla Figure3_Sensitivity.R
sensitivity <- function(root, out) {
  x <- read_inputs(root)
  baseline <- get_cores(x)
  modules <- names(baseline)
  observed <- x$p$AAEL[x$p$BF_missing + x$p$WT_missing == 0L]
  cc <- read_table(x$path(2, "Figure_S2_source_data/Protein_GSEA_complete_only.csv"))
  cc$assay <- "Protein"
  complete <- baseline
  for (m in modules) {
    b <- extract_core(cc, m, "Protein", x$sets[[m]])
    stopifnot(all(b %in% observed))
    complete[[m]]$protein <- b
    complete[[m]]$shared <- intersect(baseline[[m]]$rna, b)
  }
  tab <- overlap_summary(x, complete, observed)
  seed_gsea <- read_table(x$path(2, "Figure_S2_source_data/Protein_GSEA_by_seed.csv"))
  include <- seed_gsea[seed_gsea$ID %in% modules, ]
  stopifnot(all(include$NES > 0 & include$p.adjust < 0.05), nrow(include) == 300L,
            all(table(include$seed, include$ID) == 1L))
  dat <- protein_input(x$path(2, "Supplementary_File_7_Protein_Expression.csv"))
  runs <- lapply(1:100, function(seed) {
    d <- fit_protein(dat, seed)$res
    d <- d[!is.na(d$AAEL), ]
    ranks <- rank_score(d$t, d$AAEL)
    edges <- baseline
    for (m in modules) {
      genes <- leading_peak(ranks, x$sets[[m]])$genes
      if (seed == 42L) stopifnot(identical(genes, baseline[[m]]$protein))
      edges[[m]]$protein <- genes
      edges[[m]]$shared <- intersect(edges[[m]]$rna, genes)
    }
    a <- overlap_summary(x, edges)
    a$seed <- seed
    a$shared_genes <- vapply(a$module, function(m) paste(edges[[m]]$shared, collapse="/"), "")
    if (seed %% 20L == 0L) message("Imputation ", seed, " / 100")
    a
  })
  d <- do.call(rbind, runs)
  freqs <- do.call(rbind, lapply(modules, function(m) {
    keep <- d$module == m & d$background == "All module genes"
    counts <- table(unlist(strsplit(d$shared_genes[keep], "/", fixed = TRUE)))
    data.frame(module = m, gene = names(counts), shared_runs = as.integer(counts),
               runs = sum(keep), primary_shared = names(counts) %in% baseline[[m]]$shared,
               complete_case_shared = names(counts) %in% complete[[m]]$shared)
  }))
  src <- file.path(out,"Supplementary","Figure_3_source_data")
  dir.create(src, recursive = TRUE, showWarnings = FALSE)
  write_table(tab, file.path(src, "Complete_case_overlap.csv"))
  write_table(d, file.path(src, "Overlap_by_seed.csv"))
  write_table(freqs, file.path(src, "Shared_gene_stability.csv"))
}
if (sys.nframe() == 0L) {
  arg <- commandArgs(trailingOnly = TRUE)
  here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
  root <- normalizePath(if (length(arg)) arg[1] else here, mustWork = TRUE)
  out <- if (length(arg) > 1L) arg[2] else file.path(root, "MainFigure3")
  source(file.path(here, "Figure3_Overlap.R"))
  source(file.path(here, "Figure2C_Protein.R"))
  sensitivity(root, out)
}
