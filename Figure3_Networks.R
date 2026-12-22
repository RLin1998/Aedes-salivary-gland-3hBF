# The compact TOM table contains all unordered pairs BEFORE network filtering.
# The order of the 6,374 genes comes from the Figure 1 network object.
# The sorted supplementary membership table is not a matrix index.
make_pairs <- function(tom, ids, m) {
  stopifnot(!anyDuplicated(ids), all(ids %in% rownames(tom)))
  u <- tom[ids, ids, drop = FALSE]
  stopifnot(isSymmetric(unname(u), tol = 1e-12))
  ix <- which(upper.tri(u), arr.ind = TRUE)
  data.frame(module = m, from = ids[ix[, 1]], to = ids[ix[, 2]], TOM = as.numeric(u[ix]))
}
extract_pairs <- function(network, cores, modules) {
  obj <- readRDS(file.path(network, "hdWGCNA_data", "hdWGCNA_test.rds"))
  genes <- colnames(obj@misc$Salivary$datExpr)
  stopifnot(length(genes) == 6374L, !anyDuplicated(genes))
  store <- new.env(parent = emptyenv())
  load(file.path(network, "TOM", "Salivary_TOM.rda"), envir = store)
  tom <- as.matrix(store$consTomDS)
  stopifnot(identical(dim(tom), rep(length(genes), 2L)))
  dimnames(tom) <- list(genes, genes)
  do.call(rbind, lapply(modules, function(m) make_pairs(tom, cores[[m]]$shared, m)))
}

network_table <- function(pairs, m, ids) {
  d <- pairs[pairs$module == m & pairs$from %in% ids & pairs$to %in% ids, ]
  a <- match(d$from, ids)
  b <- match(d$to, ids)
  stopifnot(length(ids) >= 5L, nrow(d) == choose(length(ids), 2),
            all(a != b), !anyDuplicated(paste(pmin(a,b), pmax(a,b))),
            all(is.finite(d$TOM)), all(d$TOM >= 0 & d$TOM <= 1))
  positive <- d$TOM[d$TOM > 0]
  stopifnot(length(positive) > 0L)
  cutoff <- unname(quantile(positive, 0.75, type = 7))
  d$cutoff <- cutoff
  d$retained <- d$TOM >= cutoff
  edges <- d[d$retained, ]
  counts <- table(factor(c(edges$from, edges$to), levels = ids))
  nodes <- data.frame(module = m, gene = ids, degree = as.integer(counts))
  stopifnot(sum(nodes$degree) == 2L * nrow(edges))
  list(nodes = nodes, pairs = d, edges = edges,
       summary = data.frame(module = m, nodes = nrow(nodes), pairs = nrow(d),
                            positive_pairs = length(positive), q75 = cutoff,
                            edges = nrow(edges), isolates = sum(nodes$degree == 0)))
}

network_data <- function(x, cores, stats, network = NULL) {
  modules <- stats$module[stats$BH < 0.05]
  stopifnot(setequal(modules, c("blue", "yellow")))
  pairs <- if (is.null(network)) {
    read_table(x$path(3, "Supplementary_File_9_TOM_pairs.csv"))
  } else extract_pairs(network, cores, modules)
  nets <- lapply(modules, function(m) network_table(pairs, m, cores[[m]]$shared))
  names(nets) <- modules
  bind <- function(field) do.call(rbind, unname(lapply(nets, "[[", field)))
  list(nodes = bind("nodes"), pairs = bind("pairs"), edges = bind("edges"), summary = bind("summary"))
}
