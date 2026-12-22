#!/usr/bin/env Rscript
# Figure 1A | Network analysis, dendrogram and shared plotting functions.
# Keep the four R scripts in one directory. No additional scripts are required.
# Full workflow from the repository root (choose a fresh output directory):
#   Rscript --vanilla Figure1A_hdWGCNA.R Data/t013_v2.h5ad MainFigure1 12
# Regenerate all plots, supplementary files and checks from a completed fit:
#   Rscript --vanilla Figure1A_hdWGCNA.R --from-results MainFigure1
#
# Source: Goldman et al., Cell (2025), https://doi.org/10.1016/j.cell.2025.10.008
# Atlas: https://mosquito.cells.ucsc.edu/ | female salivary glands, t013_s032
# H5AD SHA-256: a615e26b792892bf189422c8aa46ea1d43b37fc5b4c9657ffde9352b535b7811
# Tested versions (see QC/sessionInfo.txt in a run for the full environment):
#   R 4.3.2
#   BiocParallel 1.36.0
#   dplyr 1.1.4
#   FNN 1.1.4.1
#   hdWGCNA 0.4.12
#   Matrix 1.6-5
#   rhdf5 2.46.1
#   Seurat 4.4.0
#   SeuratObject 4.1.4
#   SingleCellExperiment 1.24.0
#   tibble 3.3.0
#   UCell 2.16.0
#   WGCNA 1.73
#   dynamicTreeCut 1.63-1
#   fastcluster 1.3.0
#   irlba 2.3.5.1
#   harmony 1.2.3
#   GeneOverlap 1.48.0

fit_network <- function(args) {
  input <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
  if (dir.exists(input)) stop("Expected an H5AD file as the first argument.")
  threads <- if (length(args) == 3L) args[3] else "12"
  if (!grepl("^[1-9][0-9]*$", threads) || is.na(suppressWarnings(as.integer(threads)))) {
    stop("threads must be a positive integer.")
  }
  threads <- as.integer(threads)

  # hdWGCNA writes a TOM and WGCNA scratch files relative to the working directory.
  # Refuse a previous run, including a partially completed one, before loading data.
  if (!dir.exists(args[2]) && !dir.create(args[2], recursive = TRUE)) {
    stop("Could not create the output directory.")
  }
  old_dir <- setwd(args[2])
  on.exit(setwd(old_dir), add = TRUE)
  for (folder in c("hdWGCNA_data", "TOM")) {
    if (file.exists(folder) && (!dir.exists(folder) || length(list.files(
      folder, all.files = TRUE, no.. = TRUE
    )) > 0L)) stop("Existing ", folder, " output. Choose a fresh output directory.")
  }
  if (length(Sys.glob("individualTOM-*.RData")) || file.exists("QC/sessionInfo.txt")) {
    stop("Found output from a previous run. Choose a fresh output directory.")
  }

  options(warn = 1, width = 125)
  suppressPackageStartupMessages({
    library(rhdf5)
    library(SingleCellExperiment)
    library(Seurat)
    library(hdWGCNA)
    library(WGCNA)
    library(dplyr)
    library(UCell)
    library(tibble)
  })
  for (folder in c("hdWGCNA_data", "QC")) {
    if (!dir.exists(folder) && !dir.create(folder)) stop("Cannot create ", folder)
  }
  write_table <- function(data, stem) {
    file <- file.path("hdWGCNA_data", paste0(stem, "_Global.csv"))
    write.csv(data, file, row.names = FALSE)
  }
  stamp <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

  # Input contract for t013_v2.h5ad: CSR raw counts, categorical annotations
  # and sample labels, and the original PCA and UMAP coordinates in obsm.
  read_atlas <- function(file) {
    read_vector <- function(path) as.vector(rhdf5::h5read(file, path))
    cell <- read_vector("obs/_index")
    gene <- read_vector("var/_index")
    raw <- h5readAttributes(file, "layers/raw_data")
    stopifnot(
      identical(raw[["encoding-type"]], "csr_matrix"),
      length(raw$shape) == 2L, all(raw$shape == c(length(cell), length(gene))),
      !anyDuplicated(cell), !anyDuplicated(gene)
    )

    # A nuclei-by-genes CSR matrix is a genes-by-nuclei CSC matrix in R.
    counts <- new(
      "dgCMatrix",
      i = as.integer(read_vector("layers/raw_data/indices")),
      p = as.integer(read_vector("layers/raw_data/indptr")),
      x = as.numeric(read_vector("layers/raw_data/data")),
      Dim = c(length(gene), length(cell)), Dimnames = list(gene, cell)
    )
    stopifnot(validObject(counts), all(is.finite(counts@x)), min(counts@x) >= 0,
              all(counts@x == floor(counts@x)))

    cols <- h5readAttributes(file, "obs")[["column-order"]]
    stopifnot(all(c("annotation", "sample") %in% cols))
    md <- lapply(cols, function(key) {
      y <- h5read(file, paste0("obs/", key))
      if (is.list(y)) {
        lev <- as.character(y$categories)
        factor(lev[ifelse(y$codes < 0, NA_integer_, y$codes + 1L)], levels = lev)
      } else if (is.factor(y) && all(levels(y) %in% c("FALSE", "TRUE"))) {
        as.logical(as.character(y))
      } else {
        as.vector(y)
      }
    })
    names(md) <- cols
    md <- as.data.frame(md, row.names = cell, check.names = FALSE)
    stopifnot(is.factor(md$annotation), !anyNA(md$annotation), !anyNA(md$sample))
    object <- CreateSeuratObject(counts = counts)
    object@meta.data <- md
    for (reduction in c("pca", "umap")) {
      coords <- t(h5read(file, paste0("obsm/X_", reduction)))
      stopifnot(nrow(coords) == length(cell), all(is.finite(coords)))
      rownames(coords) <- cell
      key <- if (reduction == "pca") "PC_" else "UMAP_"
      colnames(coords) <- paste0(key, seq_len(ncol(coords)))
      object[[reduction]] <- CreateDimReducObject(
        embeddings = coords, key = key, assay = "RNA"
      )
    }
    stopifnot(identical(colnames(object), cell), identical(rownames(object@meta.data), cell))
    object
  }

  tau_index <- function(x) {
    stopifnot(length(x) > 1L, all(is.finite(x)), all(x >= 0))
    if (max(x) == 0) 0 else sum(1 - x / max(x)) / (length(x) - 1)
  }

  set.seed(42)
  if (threads > 1L) enableWGCNAThreads(nThreads = threads) else disableWGCNAThreads()
  stamp("Reading ", basename(input))
  seu <- read_atlas(input)
  print(dim(seu))
  print(table(seu$annotation, seu$sample))
  if ("sex" %in% names(seu@meta.data)) print(table(seu$sex, seu$sample))

  # Gene selection uses detection across all nuclei. The variable-feature
  # calculation is retained from the original workflow, but does not select genes.
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
  seu <- SetupForWGCNA(
    seu, gene_select = "fraction", fraction = 0.05, wgcna_name = "Salivary"
  )
  stamp("Genes passing the 5% filter: ", length(seu@misc$Salivary$wgcna_genes))
  stamp("Constructing metacells")
  seu <- MetacellsByGroups(
    seu, group.by = c("annotation", "sample"), reduction = "pca",
    k = 25, max_shared = 10, ident.group = "annotation", min_cells = 100,
    mode = "average", target_metacells = 1000, max_iter = 5000
  )
  seu <- NormalizeMetacells(seu)
  mc <- GetMetacellObject(seu)
  mc_counts <- table(mc$annotation)
  all_cts <- names(mc_counts)[mc_counts >= 5]
  print(mc_counts)
  stopifnot(length(all_cts) > 1L)
  membership <- do.call(rbind, lapply(levels(seu$annotation), function(id) {
    selected <- as.character(mc$annotation) == id
    merged <- unique(unlist(strsplit(mc$cells_merged[selected], ",", fixed = TRUE)))
    data.frame(
      celltype = id, n_nuclei = sum(seu$annotation == id), n_metacells = sum(selected),
      unique_nuclei_in_metacells = length(merged), in_network = id %in% all_cts
    )
  }))
  write_table(membership, "CelltypeCoverage")
  net <- SetDatExpr(
    seu, group_name = all_cts, group.by = "annotation", assay = "RNA",
    slot = "data", layer = "data"
  )
  rm(seu, mc)
  invisible(gc())

  # Use the first tested power reaching R-squared 0.80, with the original fallback.
  stamp("Testing soft powers on ", paste(dim(net@misc$Salivary$datExpr), collapse = " x "))
  net <- TestSoftPowers(net, networkType = "signed")
  pt <- GetPowerTable(net)
  write_table(pt, "SoftPowers")
  eligible <- pt$Power[which(pt$SFT.R.sq >= 0.8)]
  if (!length(eligible)) warning("No power reached R-squared 0.80. Using power 5.")
  power <- if (length(eligible)) min(eligible) else 5
  stamp("Selected power: ", power)
  net <- ConstructNetwork(
    net, soft_power = power, overwrite_tom = FALSE, networkType = "signed",
    TOMType = "signed", corType = "pearson", randomSeed = 12345,
    deepSplit = 4, minModuleSize = 50, mergeCutHeight = 0.2
  )

  # There is a single sample identifier. No Harmony grouping is supplied.
  # hdWGCNA 0.4.12 can populate the hMEs slot with a copy of the original MEs
  # during ResetModuleNames. Use GetMEs(..., harmonized = FALSE) for plotting.
  stamp("Module eigengenes and connectivity")
  net <- ModuleEigengenes(net, verbose = FALSE)
  net <- ModuleConnectivity(net, group.by = "annotation", group_name = all_cts)
  net <- ResetModuleNames(net, new_name = "Global-M")
  mod <- GetModules(net)
  assigned <- mod[as.character(mod$module) != "grey", ]
  write_table(assigned, "Modules")
  write_table(GetHubGenes(net, n_hubs = 10), "HubGenes")
  hubs <- GetHubGenes(net, n_hubs = 25)
  write_table(hubs, "HubGenes_UCell25")
  signatures <- split(hubs[["gene_name"]], as.character(hubs$module))
  expr <- GetAssayData(net, assay = "RNA", slot = "data")
  stopifnot(all(lengths(signatures) == 25L), all(unlist(signatures) %in% rownames(expr)))

  # Score all nuclei, including annotations that did not meet the metacell filter.
  # SerialParam avoids unsupported fork-based workers on Windows and bounds memory.
  stamp("UCell scores across all nuclei")
  scores <- as.data.frame(ScoreSignatures_UCell(
    matrix = expr, features = signatures, maxRank = 1500, name = "_UCell",
    BPPARAM = BiocParallel::SerialParam()
  ))
  stopifnot(setequal(rownames(scores), colnames(net)), !anyDuplicated(rownames(scores)))
  scores <- scores[colnames(net), , drop = FALSE]
  colnames(scores) <- make.names(colnames(scores), unique = TRUE)
  keys <- make.names(paste0(names(signatures), "_UCell"))
  stopifnot(setequal(keys, names(scores)), all(is.finite(as.matrix(scores))))
  net@meta.data <- cbind(net@meta.data, scores)

  mean_by_type <- bind_rows(lapply(seq_along(keys), function(i) {
    tibble(celltype = net$annotation, score = scores[[keys[i]]]) %>%
      group_by(celltype) %>%
      summarise(
        mean_ucell = mean(score), median_ucell = median(score),
        n_cells = n(), .groups = "drop"
      ) %>%
      mutate(module = names(signatures)[i])
  })) %>% dplyr::select(celltype, module, everything()) %>% arrange(celltype, module)

  # The specificity index gives equal weight to each annotation group.
  by_type <- mean_by_type %>%
    group_by(module) %>%
    mutate(
      norm_mean_ucell = if (max(mean_ucell) > 0) mean_ucell / max(mean_ucell) else 0,
      tau = tau_index(mean_ucell)
    ) %>% ungroup()
  spec <- mean_by_type %>%
    group_by(module) %>% arrange(desc(mean_ucell), .by_group = TRUE) %>%
    summarise(
      tau = tau_index(mean_ucell),
      top_celltype = celltype[1], top_mean_ucell = mean_ucell[1],
      second_celltype = celltype[2], second_mean_ucell = mean_ucell[2],
      top_over_second = if (mean_ucell[2] > 0) mean_ucell[1] / mean_ucell[2] else NA_real_,
      .groups = "drop"
    )
  print(spec, width = Inf)
  write_table(by_type, "Module_UCell_byCelltype")
  write_table(spec, "Module_SpecificitySummary")

  # Tau-ranked display colors are shared across panels. Preserve the network's
  # original colors in Modules_Global.csv and keep a separate color crosswalk.
  ranked <- arrange(spec, desc(tau))
  map <- tibble(
    module = ranked$module, module_color = WGCNA::labels2colors(seq_len(nrow(ranked)))
  )
  color_key <- tibble(
    module = map$module,
    network_color = as.character(assigned$color[match(map$module, assigned$module)]),
    figure_color = map$module_color
  )
  stopifnot(!anyNA(color_key), !anyDuplicated(color_key$network_color))
  cell_order <- unique(c(
    as.character(ranked$top_celltype), as.character(ranked$second_celltype),
    as.character(by_type$celltype)
  ))
  write_table(map, "ModuleColorMap")
  write_table(color_key, "ModuleColors")
  write_table(tibble(celltype = cell_order), "CelltypeOrder")
  selected <- left_join(dplyr::filter(ranked, tau >= 0.8), map, by = "module")
  write_table(selected, "Figure1C_SelectedModules")

  # Make TOM lookup portable when the complete output directory is moved.
  stamp("Saving network object")
  tom <- "TOM/Salivary_TOM.rda"
  stopifnot(file.exists(tom), length(net@misc$Salivary$wgcna_net$TOMFiles) == 1L)
  net@misc$Salivary$wgcna_net$TOMFiles <- tom
  saveRDS(net, "hdWGCNA_data/hdWGCNA_test.rds")
  writeLines(capture.output(sessionInfo()), "QC/sessionInfo.txt")
  stamp("Finished")
}

# Shared graphics primitives. Coordinates are in points from the top left.
ink <- "#110E12"
muted <- "#425267"
light <- "#DCE2E7"
palette_modules <- c(turquoise="#5CBFB8",blue="#204A9A",brown="#A22B28",
                     yellow="#F2E83C",green="#70B62C",red="#E9151C",
                     black="#0B070A",grey="#BFBFBF")

txt <- function(x, y, s, sz=8, side=0, col=ink, b=FALSE, ang=0) {
  text(x, y, s, adj=c(side,0.5), cex=sz/10, col=col, font=if(b) 2 else 1, srt=ang)
}
boxfill <- function(x,y,w,h,fill,stroke=NA,lw=.8) {
  rect(x,y,x+w,y+h,col=fill,border=stroke,lwd=lw)
}
ln <- function(x,y,xx,yy,col=ink,lw=.75) segments(x,y,xx,yy,col=col,lwd=lw)
panel <- function(x,y,letter,title) {
  txt(x,y,letter,13,b=TRUE)
  txt(x+17,y,title,10,b=TRUE)
}
ramp <- function(cols) colorRampPalette(cols,space="Lab")(256)
shade <- function(v,cols) cols[1+round(pmin(1,pmax(0,v))*255)]
gradient_v <- function(x,y,width,h,clrs) {
  n <- length(clrs)
  boxfill(x,y+(0:(n-1))*h/n,width,h/n+.08,rev(clrs))
}
render <- function(name,width,height,fun,png=FALSE) {
  if(png) {
    grDevices::png(paste0(name,".png"),width=width/72,height=height/72,units="in",
      res=600,type="cairo",pointsize=10,bg="white")
  } else {
    grDevices::cairo_pdf(paste0(name,".pdf"),width=width/72,height=height/72,
      pointsize=10,family="sans",bg="white")
  }
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend="butt",xpd=NA,fg=ink)
  plot.new()
  plot.window(xlim=c(0,width),ylim=c(height,0))
  fun()
}

# Preserve the hierarchy and leaf order. Only the display palette changes.
plot_a <- function(x, y, tree, leaf_colors) {
  txt(x,y,"A",13,b=TRUE)
  txt(x+126,y+9,"Salivary Gland scRNA hdWGCNA Dendrogram",10.3,.5)
  x0 <- x+57
  x1 <- x+231
  y0 <- y+26
  y1 <- y+139
  n <- length(tree$order)
  stopifnot(length(leaf_colors)==n, !anyNA(leaf_colors))
  v <- tree$height
  low <- floor(min(v)*20)/20
  high <- ceiling(max(v)*100)/100+.004
  pos <- function(h) y1-(h-low)*(y1-y0)/(high-low)
  delta <- (x1-x0)/n
  j <- tree$merge
  # Negative indices denote single genes. Positive indices refer to merges.
  coord <- c(x0+(order(tree$order)-.5)*delta,rep(0,n-1))
  left <- ifelse(j[,1]<0,-j[,1],j[,1]+n)
  right <- ifelse(j[,2]<0,-j[,2],j[,2]+n)
  for(k in seq_len(n-1)) coord[n+k] <- (coord[left[k]]+coord[right[k]])/2
  h <- pos(v)
  leaves <- rep(y1,n)
  for(k in 1:2) leaves[-j[j[,k]<0,k]] <- pmin(y1,h[j[,k]<0]+3)
  ends <- c(leaves,h)
  ln(x0-6,y0,x0-6,y1)
  for(k in seq(low,high,by=.05)) ln(x0-10,pos(k),x0-6,pos(k))
  for(k in seq(low,high,by=.1)) txt(x0-15,pos(k),sprintf("%.2f",k),7.5,.5,ang=90)
  txt(x+10,(y0+y1)/2,"Height",9,.5,ang=90)
  guides <- seq(1,n,length.out=50)
  ix <- tree$order[round(guides)]
  segments(coord[ix],leaves[ix],coord[ix],y1+9,lty="14",lwd=.55,col="#666666")
  ln(coord[left],h,coord[right],h,ink,.42)
  ln(coord[left],h,coord[left],ends[left],ink,.42)
  ln(coord[right],h,coord[right],ends[right],ink,.42)
  runs <- rle(leaf_colors[tree$order])
  boxfill(x0,y1+10,x1-x0,25,palette_modules["grey"])
  boxfill(x0+(cumsum(runs$lengths)-runs$lengths)*delta,y1+10,
          runs$lengths*delta,25,palette_modules[runs$values])
  ln(x0,y1+10,x1,y1+10)
  ln(x0,y1+35,x1,y1+35)
  txt(x0-2,y1+22.5,"Module colors",8,1)
}

# Recalculate UCell scores independently from the original counts.

verify_ucell <- function(obj, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  md <- attr(obj, "meta.data")
  w <- attr(obj, "misc")$Salivary
  mt <- w$wgcna_modules
  cnt <- attr(attr(obj, "assays")$RNA, "counts")
  gn <- attr(cnt, "Dimnames")[[1]]
  cn <- attr(cnt, "Dimnames")[[2]]
  stopifnot(!anyDuplicated(gn), identical(cn, rownames(md)), !anyNA(md$annotation))
  modules <- sort(setdiff(as.character(unique(mt$module)), "grey"))
  nh <- 25L
  max_rank <- 1500L
  hub <- do.call(rbind, lapply(modules, function(m) {
      g <- mt[mt$module == m, , drop = FALSE]
      k <- g[[paste0("kME_", m)]]
      h <- head(order(k, decreasing = TRUE, na.last = NA), nh)
      data.frame(module=m, rank=seq_along(h), gene_name=g$gene_name[h], kME=k[h])
  }))
  gene_idx <- match(hub$gene_name, gn)
  stopifnot(!anyNA(gene_idx), !anyDuplicated(gene_idx), all(table(hub$module) == nh))

  # Seurat's LogNormalize transformation preserves the within-nucleus ranks
  # and ties of raw counts. Counts are stored in a compressed sparse column
  # matrix. The midrank of all zeros is always beyond the cutoff here.
  p <- attr(cnt, "p")
  i <- attr(cnt, "i")
  x <- attr(cnt, "x")
  stopifnot(min(x) > 0, (length(gn)+1)/2 > max_rank, min(diff(p)) > 0)
  rank_min_sum <- nh * (nh + 1) / 2
  scores <- t(vapply(seq_along(cn), function(j) {
      ix <- (p[j]+1L):p[j+1L]
      ranks <- rank(-x[ix], ties.method="average")
      h <- match(gene_idx, i[ix]+1L)
      r <- ranks[h]
      r[is.na(r) | r > max_rank] <- max_rank
      s <- colSums(matrix(r, nrow=nh))
      1 - (s - rank_min_sum) / (nh * max_rank - rank_min_sum)
  }, numeric(length(modules))))
  dimnames(scores) <- list(cn, modules)
  ref <- as.matrix(md[, make.names(paste0(modules, "_UCell")), drop=FALSE])
  err <- abs(scores-ref)
  check <- do.call(rbind, lapply(modules, function(m) {
      mu <- tapply(scores[,m], md$annotation, mean)
      tau <- sum(1 - mu/max(mu))/(length(mu) - 1)
      data.frame(module=m, n_genes=sum(hub$module==m),
                 n_nuclei=nrow(scores), max_absolute_error=max(err[,m]),
                 n_errors_above_1e_12=sum(err[,m] > 1e-12),
                 top_annotation=names(which.max(mu)), tau=tau)
  }))
  print(check, row.names=FALSE)
  write.csv(check, file.path(out, "UCell_validation.csv"), row.names=FALSE)
  write.csv(hub, file.path(out, "UCell_signatures_top25.csv"), row.names=FALSE)
  stopifnot(all(is.finite(err)), max(err) < 1e-12)

  # Sensitivity of annotation means and Tau only, conditional on the fitted network.
  flag <- md$predicted_doublet
  stopifnot(is.logical(flag),!anyNA(flag),all(flag==(md$predicted_doublet_as_str=="True")))
  grp <- md$annotation
  qc <- data.frame(celltype=levels(grp),n_all=as.integer(table(grp)),
                   flagged=as.integer(table(grp[flag])),retained=as.integer(table(grp[!flag])))
  stopifnot(all(qc$retained>0))
  write.csv(qc,file.path(out,"Doublet_flags_by_annotation.csv"),row.names=FALSE)
  tau_fn <- function(v) sum(1-v/max(v))/(length(v)-1)
  sensitivity <- do.call(rbind,lapply(modules,function(m) {
      a <- tapply(scores[,m],grp,mean)
      b <- tapply(scores[!flag,m],grp[!flag],mean)
      data.frame(module=m,tau_all=tau_fn(a),tau_unflagged=tau_fn(b),
         delta_tau=tau_fn(b)-tau_fn(a),same_selection=(tau_fn(a)>=.8)==(tau_fn(b)>=.8),
         top_all=names(which.max(a)),top_unflagged=names(which.max(b)),
         max_abs_change_mean=max(abs(a-b)))
  }))
  write.csv(sensitivity,file.path(out,"Tau_excluding_flagged_fixed_signatures.csv"),row.names=FALSE)
  print(sensitivity,row.names=FALSE)
}

# Regression checks apply to this atlas release and only run after fitting.

check_results <- function(out) {
  read_output <- function(file) {
    read.csv(file.path(out, file), check.names = FALSE, stringsAsFactors = FALSE)
  }
  summary <- read_output("hdWGCNA_data/Figure1_modules.csv")
  symbols <- read_output("Supplementary/Supplementary_File_1_Gene_membership.csv")
  stats <- read_output("Supplementary/Supplementary_File_2_UCell_by_annotation.csv")
  threshold <- read_output("Supplementary/Figure_S1_source_data/Soft_powers.csv")
  qc <- read_output("QC/UCell_validation.csv")
  sensitivity <- read_output("QC/Tau_excluding_flagged_fixed_signatures.csv")
  reference <- data.frame(
    color = c("turquoise", "blue", "brown", "yellow", "green", "red", "black"),
    size = c(190, 68, 1786, 138, 1181, 75, 123),
    tau = c(0.94548875, 0.89132605, 0.88723995, 0.83286157, 0.83250992, 0.76211593, 0.75162560)
  )
  coverage <- stats[stats$figure_color == "turquoise", ]
  stopifnot(
    nrow(symbols) == 6374L, !anyDuplicated(symbols$gene_id),
    sum(symbols$figure_color == "grey") == 2813L, sum(symbols$used_for_UCell) == 175L,
    nrow(summary) == 7L, identical(summary$figure_color, reference$color),
    all(summary$n_genes == reference$size), max(abs(summary$tau - reference$tau)) < 1e-6,
    nrow(stats) == 105L, sum(stats$shown_in_1C) == 75L,
    nrow(coverage) == 15L, sum(coverage$n_nuclei) == 10898L,
    sum(coverage$in_network) == 10L, sum(coverage$n_metacells) == 3458L,
    sum(coverage$unique_nuclei_in_metacells) == 10338L,
    sum(threshold$selected) == 1L, threshold$Power[threshold$selected] == 5L,
    abs(threshold$SFT.R.sq[threshold$selected] - 0.85530325) < 1e-6,
    sum(qc$n_nuclei) == 76286L, max(qc$max_absolute_error) < 1e-12,
    nrow(sensitivity) == 7L, all(sensitivity$same_selection),
    all(sensitivity$top_all == sensitivity$top_unflagged)
  )
  plots <- c("Figure1_Salivary_Gland_ScRNA.pdf", "Figure1_Salivary_Gland_ScRNA.png",
             "Panels/Figure1A.pdf", "Panels/Figure1B.pdf", "Panels/Figure1C.pdf",
             "Supplementary/Figure_S1.pdf")
  stopifnot(all(file.size(file.path(out, plots)) > 0))
  message("Figure 1 regression tests passed.")
}

# A completed run can be rendered without loading Seurat or any network package.
# The panel scripts call this same function when invoked separately.
render_figure1 <- function(out, here, target = c("all", "B", "C", "S1")) {
  target <- match.arg(target)
  out <- normalizePath(out, mustWork = TRUE)
  scripts <- c("Figure1B_TauSpecification.R", "Figure1C_hME.R", "FigureS1.R")
  for (script in scripts) {
    source(file.path(here, script), local = TRUE, encoding = "UTF-8")
  }
  d <- file.path(out,"hdWGCNA_data")
  dir.create(file.path(out,"Supplementary"),showWarnings=FALSE)
  dir.create(file.path(out,"Panels"),showWarnings=FALSE)
  obj <- readRDS(file.path(d,"hdWGCNA_test.rds"))
  # Read the stored matrices directly. This also permits plotting without
  # triggering a Seurat object upgrade in a different R session.
  md <- attr(obj,"meta.data")
  w <- attr(obj,"misc")$Salivary
  xy <- attr(attr(obj,"reductions")$umap,"cell.embeddings")
  mt <- w$wgcna_modules
  tree <- w$wgcna_net$dendrograms[[1]]
  stopifnot(length(w$wgcna_net$dendrograms)==1,
            identical(mt$gene_name,colnames(w$datExpr)),
            identical(mt$gene_name,names(w$wgcna_net$colors)),
            identical(as.character(mt$color),as.character(w$wgcna_net$colors)))
  b <- load_specificity(d,mt)
  if (target != "B") a <- prepare_maps(w,md,xy,b$spec,d)
  write.csv(b$spec,file.path(d,"Figure1_modules.csv"),row.names=FALSE)
  mt$figure_color <- b$spec$figure_color[match(mt$module,b$spec$module)]
  mt$figure_color[mt$module=="grey"] <- "grey"
  names(mt)[names(mt)=="color"] <- "network_color"
  stopifnot(!anyNA(mt$figure_color))
  write.csv(mt,file.path(d,"ModuleAssignments_withGrey_Global.csv"),row.names=FALSE)
  if (target == "all") {
    full <- function() {
      plot_a(27,35,tree,mt$figure_color)
      plot_b(276,35,b)
      plot_c(27,307,a)
    }
    base <- file.path(out,"Figure1_Salivary_Gland_ScRNA")
    render(base,595.276,658,full)
    render(base,595.276,658,full,png=TRUE)
    render(file.path(out,"Panels/Figure1A"),260,207,function() plot_a(11,18,tree,mt$figure_color))
  }
  if (target %in% c("all","B")) {
    render(file.path(out,"Panels/Figure1B"),316,291,function() plot_b(7,18,b))
  }
  if (target %in% c("all","C")) {
    render(file.path(out,"Panels/Figure1C"),560,336,function() plot_c(13,14,a))
  }
  if (target %in% c("all","S1")) {
    render(file.path(out,"Supplementary/Figure_S1"),525,687,
           function() draw_supplement(w,md,xy,b$groups,d))
    export_supplement(out)
  }
  if (target == "all") {
    verify_ucell(obj, file.path(out,"QC"))
    check_results(out)
  }
  message("Finished Figure 1 (", target, ") in ", out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- paste(
    "Rscript --vanilla Figure1A_hdWGCNA.R input.h5ad out_dir [threads]",
    "Rscript --vanilla Figure1A_hdWGCNA.R --from-results out_dir", sep = "\n"
  )
  if (length(args) == 1L && args[1] %in% c("-h", "--help")) {
    cat(usage, "\n")
    quit(status = 0L)
  }
  if (!length(args) %in% 2:3 || any(!nzchar(args))) stop(usage, call. = FALSE)
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
  self <- normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
  here <- dirname(self)
  if (args[1] == "--from-results") {
    if (length(args) != 2L) stop(usage, call. = FALSE)
    render_figure1(args[2], here)
  } else {
    fit_network(args)
    invisible(gc())
    # Isolate the plotting code from attached Bioconductor and WGCNA namespaces.
    runner <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    status <- system2(runner, c("--vanilla", shQuote(self), "--from-results", shQuote(args[2])))
    if (status != 0L) stop("Plotting or validation failed. Re-run with --from-results.")
  }
}
