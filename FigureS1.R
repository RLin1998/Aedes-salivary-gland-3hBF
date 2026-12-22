#!/usr/bin/env Rscript
# Run after Figure 1A, or let Figure 1A call this file automatically.
# Rscript --vanilla FigureS1.R MainFigure1

# Network diagnostics and atlas annotations for Supplementary Figure S1.
draw_supplement <- function(w,md,xy,groups,d) {
  pt <- w$wgcna_powerTable
  power <- w$wgcna_params$power
  draw_diagnostic <- function(x,y,i) {
    keys <- c("SFT.R.sq","mean.k.","median.k.","max.k.")
    titles <- c("Scale-free topology fit","Mean connectivity","Median connectivity","Maximum connectivity")
    panel(x,y,LETTERS[i+1L],titles[i])
    x0 <- x+32
    x1 <- x+232
    y0 <- y+23
    y1 <- y+144
    vx <- pt$Power
    vy <- pt[[keys[i]]]
    p <- function(k) x0+(x1-x0)*k/31
    q <- function(k) y1-(y1-y0)*k/if(i==1) 1.04 else 3600
    ix <- which(vx==power)
    ticks <- if(i==1) (0:5)/5 else (0:3)*1000
    ln(x0,q(ticks),x1,q(ticks),light,.5)
    for(j in ticks) txt(x0-5,q(j),format(j,big.mark=","),7,1,muted)
    ln(x0,y0,x0,y1,muted)
    ln(x0,y1,x1,y1,muted)
    for(j in c(1,5,10,15,20,25,30)) {
      ln(p(j),y1,p(j),y1+2,muted)
      txt(p(j),y1+8,j,7,.5,muted)
    }
    txt((x0+x1)/2,y1+21,"Soft-thresholding power",8,.5)
    accent <- "#BA4723"
    segments(p(power),y0,p(power),y1,col=accent,lty=2,lwd=.9)
    if(i==1) segments(x0,q(.8),x1,q(.8),col=accent,lty=2,lwd=.9)
    lines(p(vx),q(vy),col="#345E87",lwd=1.15)
    points(p(vx),q(vy),pch=16,cex=.68,col="#345E87")
    points(p(power),q(vy[ix]),pch=21,cex=1.1,bg=accent,col="white")
    txt(x1-4,y0+if(i==1) 46 else 8,
      paste0("Power ",power,"     ",if(i==1) "R-squared " else "k ",
      format(round(vy[ix],if(i==1) 3 else 1),trim=TRUE)),8,1,accent,b=TRUE)
  }
  # This reference panel only uses atlas annotations, not inferred cell identities.

  cov <- read.csv(file.path(d,"CelltypeCoverage_Global.csv"))
  cov <- cov[match(groups,cov$celltype),]
  panel(10,16,"A","Salivary gland atlas")
  txt(27,31,paste(format(nrow(md),big.mark=","),"nuclei in",length(groups),"annotation groups"),8,col=muted)
  chip <- vapply(groups,function(ct) as.character(md$annotation_color[which(md$annotation==ct)[1]]),character(1))
  col <- chip[as.character(md$annotation)]
  if(!all(grepl("^#[0-9A-Fa-f]{6}$",chip))) {
    chip <- setNames(hcl.colors(15,"Dark 3"),groups)
    col <- chip[as.character(md$annotation)]
  }
  plot_xy <- sweep(xy,2,apply(xy,2,min),"-")
  plot_xy <- plot_xy*244/max(plot_xy[,1])
  points(15+plot_xy[,1],274-plot_xy[,2],col=col,pch=16,cex=.47)
  txt(301,21,"Annotation",8,b=TRUE)
  txt(448,21,"Nuclei",8,1,b=TRUE)
  txt(513,21,"Metacells",8,1,b=TRUE)
  for(i in 1:15) {
    k <- 39+17*(i-1)
    ix <- which(md$annotation==groups[i])
    xx <- 15+median(plot_xy[ix,1])
    yy <- 274-median(plot_xy[ix,2])
    # Use small leader lines where labels would cover a rare group.
    if(length(ix)<180) {
      dx <- if(xx<150) 14 else -14
      dy <- if(yy<160) -10 else 9
      ln(xx,yy,xx+dx,yy+dy,muted,.55)
      xx <- xx+dx
      yy <- yy+dy
    }
    points(xx,yy,pch=21,bg="white",col=ink,lwd=.5,cex=2.5)
    txt(xx,yy,i,6.8,.5,b=TRUE)
    boxfill(275,k-4,8,8,chip[i])
    txt(288,k,i,7.4,b=TRUE)
    txt(301,k,groups[i],7.4)
    txt(448,k,format(cov$n_nuclei[i],big.mark=","),7.5,1)
    txt(513,k,format(cov$n_metacells[i],big.mark=","),7.5,1)
  }
  for(i in 1:4) draw_diagnostic(12+258*((i-1)%%2),307+195*((i-1)%/%2),i)
}

# Export the two supplementary tables and the diagnostic source data.
export_supplement <- function(out) {
  dest <- file.path(out, "Supplementary")
  read_result <- function(name) {
    path <- file.path(out, "hdWGCNA_data", paste0(name, ".csv"))
    if (!file.exists(path)) stop("Missing ", basename(path), ". Run the network and plotting scripts first.")
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  }

  genes <- read_result("ModuleAssignments_withGrey_Global")
  signatures <- read_result("HubGenes_UCell25_Global")
  map <- read_result("ModuleColorMap_Global")
  spec <- read_result("Module_SpecificitySummary_Global")
  scores <- read_result("Module_UCell_byCelltype_Global")
  coverage <- read_result("CelltypeCoverage_Global")
  groups <- read_result("CelltypeOrder_Global")$celltype
  power <- read_result("SoftPowers_Global")
  nuclei <- read_result("Nucleus_coordinates_ME_UCell")
  limits <- read_result("ME_display_limits")

  spec <- spec[order(-spec$tau), ]
  ids <- spec$module
  colors <- setNames(map$module_color, map$module)[ids]
  stopifnot(!anyDuplicated(ids), !anyDuplicated(map$module), !anyDuplicated(colors),
            !anyNA(colors), !anyDuplicated(genes$gene_name), !anyDuplicated(groups),
            setequal(ids, map$module), setequal(genes$module, c(ids, "grey")),
            setequal(ids, scores$module), setequal(groups, scores$celltype),
            !anyDuplicated(coverage$celltype), setequal(groups, coverage$celltype),
            all(table(scores$module, scores$celltype) == 1L),
            !anyDuplicated(nuclei$nucleus), length(unique(nuclei$sample)) == 1L,
            setequal(groups, nuclei$annotation), !anyDuplicated(limits$module),
            setequal(ids, limits$module), all(is.finite(spec$tau)),
            all(is.finite(power$SFT.R.sq)))

  # File 1. Keep every gene, including grey. Match the actual signature list
  # before checking its rank, rather than inferring the list from a rank cutoff.
  assigned <- genes$module != "grey"
  stopifnot(all(genes$figure_color[assigned] == colors[genes$module[assigned]]),
            all(genes$figure_color[!assigned] == "grey"),
            all(genes$network_color[!assigned] == "grey"))
  by_module <- unique(genes[c("module", "network_color")])
  stopifnot(!anyDuplicated(by_module$module), !anyDuplicated(by_module$network_color))
  kme <- genes[paste0("kME_", ids)]
  stopifnot(all(is.finite(as.matrix(kme))))
  own <- rep(NA_real_, nrow(genes))
  rank_in_module <- rep(NA_integer_, nrow(genes))
  for (j in seq_along(ids)) {
    take <- genes$module == ids[j]
    own[take] <- kme[[j]][take]
    rank_in_module[take] <- rank(-own[take], ties.method = "first")
  }
  idx <- match(signatures$gene_name, genes$gene_name)
  used <- genes$gene_name %in% signatures$gene_name
  stopifnot(!anyNA(idx), !anyDuplicated(idx), all(genes$module[idx] == signatures$module),
            all(table(factor(signatures$module, levels = ids)) == 25L),
            all(abs(own[idx] - signatures$kME) < 1e-12),
            all(used == (assigned & rank_in_module <= 25L)))
  names(kme) <- paste0("kME_", colors)
  file1 <- data.frame(
    gene_id = genes$gene_name, figure_color = genes$figure_color,
    module_id = genes$module, network_color = genes$network_color,
    assigned_kME = own, within_module_rank = rank_in_module, used_for_UCell = used,
    kme, check.names = FALSE
  )
  file1 <- file1[order(match(file1$module_id, c(ids, "grey")), rank_in_module, file1$gene_id), ]

  # File 2. Use the atlas annotation as the key. One record is one heatmap tile.
  scores <- scores[order(match(scores$module, ids), match(scores$celltype, groups)), ]
  coverage <- coverage[match(groups, coverage$celltype), ]
  limits <- limits[match(ids, limits$module), ]
  if ("figure_color" %in% names(limits)) stopifnot(all(limits$figure_color == colors))
  coverage_idx <- match(scores$celltype, groups)
  stopifnot(all(scores$n_cells == coverage$n_nuclei[coverage_idx]),
            all(as.integer(table(factor(nuclei$annotation, levels = groups))) == coverage$n_nuclei))
  score_rank <- integer(nrow(scores))
  for (j in seq_along(ids)) {
    take <- scores$module == ids[j]
    values <- nuclei[[make.names(paste0(ids[j], "_UCell"))]]
    stopifnot(length(values) == nrow(nuclei), all(is.finite(values)), all(values >= 0 & values <= 1))
    x <- tapply(values, nuclei$annotation, mean)[groups]
    med <- tapply(values, nuclei$annotation, median)[groups]
    scaled <- if (max(x) > 0) x / max(x) else x
    tau <- if (max(x) > 0) sum(1 - scaled) / (length(x) - 1L) else 0
    score_rank[take] <- rank(-x, ties.method = "first")
    top <- order(-x)[1:2]
    stopifnot(all(abs(scores$mean_ucell[take] - x) < 1e-12),
              all(abs(scores$median_ucell[take] - med) < 1e-12),
              all(abs(scores$norm_mean_ucell[take] - scaled) < 1e-12),
              all(abs(scores$tau[take] - tau) < 1e-12), abs(spec$tau[j] - tau) < 1e-12,
              identical(groups[top], c(spec$top_celltype[j], spec$second_celltype[j])),
              all(abs(x[top] - c(spec$top_mean_ucell[j], spec$second_mean_ucell[j])) < 1e-12),
              all(abs(quantile(nuclei[[ids[j]]], c(.05, .95)) -
                      c(limits$ME_p05[j], limits$ME_p95[j])) < 1e-10))
  }
  file2 <- data.frame(
    figure_color = unname(colors[scores$module]), module_id = scores$module,
    annotation = scores$celltype, n_nuclei = scores$n_cells,
    mean_UCell = scores$mean_ucell, median_UCell = scores$median_ucell,
    relative_mean_UCell = scores$norm_mean_ucell, annotation_rank = score_rank,
    tau = scores$tau, shown_in_1C = scores$tau >= .80,
    in_network = coverage$in_network[coverage_idx],
    n_metacells = coverage$n_metacells[coverage_idx],
    unique_nuclei_in_metacells = coverage$unique_nuclei_in_metacells[coverage_idx]
  )
  eligible <- power$Power[which(power$SFT.R.sq >= .80)]
  stopifnot(length(eligible) > 0L, !anyDuplicated(power$Power))
  power$selected <- power$Power == min(eligible)

  # Write numerical results at CSV precision. Round only in the reading guide.
  count <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
  gene_counts <- as.integer(table(genes$module)[ids])
  summary_rows <- sprintf("| %s | %s | %s | %.4f | %s (%.3f) | %s (%.3f) |",
                          colors, ids, count(gene_counts), spec$tau, spec$top_celltype,
                          spec$top_mean_ucell, spec$second_celltype, spec$second_mean_ucell)
  selected <- spec$tau >= .80
  endpoints <- sprintf("| %s | %.4f | %.4f |", colors, limits$ME_p05, limits$ME_p95)
  guide <- c(
    "# Figure 1 supplementary data", "",
    sprintf(paste("The female *Aedes aegypti* salivary gland atlas contains %s nuclei from one",
                  "sample (%s) across %d annotations. Of these, %d annotations contributed %s",
                  "metacells to the network. All annotations contributed to UCell scoring."),
            count(nrow(nuclei)), unique(nuclei$sample), length(groups),
            sum(coverage$in_network), count(sum(coverage$n_metacells))), "",
    "| Figure color | Module ID | Genes | Tau | Highest mean UCell | Second-highest mean UCell |",
    "|---|---|---:|---:|---|---|", summary_rows, "",
    "## Supplementary File 1. Gene membership and UCell signatures", "",
    sprintf("Each row represents one of %s network genes. Grey marks %s unassigned genes.",
            count(nrow(genes)), count(sum(!assigned))), "",
    "- `gene_id` is the atlas gene identifier. Use `module_id` to join the two files.",
    "- `figure_color` identifies the module in Figure 1. `network_color` is the original hdWGCNA assignment.",
    "- `kME_<color>` is the correlation of gene expression with the eigengene for that figure color.",
    "- `assigned_kME` and `within_module_rank` refer to the assigned module. Rank 1 is the largest kME. Both fields are blank for unassigned genes.",
    "- `used_for_UCell` marks the 25 signature genes per module. Filter on TRUE to recover the scoring lists.", "",
    "## Supplementary File 2. UCell scores by annotation", "",
    "Rows follow Figure 1B, first by module and then by annotation. Each row corresponds to one tile.", "",
    "- `mean_UCell` and `median_UCell` summarize per-nucleus scores from 0 to 1. Figure 1B displays the mean.",
    "- `relative_mean_UCell` divides each mean by the largest mean for that module. `annotation_rank` orders groups from highest to lowest mean.",
    "- For each module, sum (1 - relative_mean_UCell) across groups and divide by the number of groups minus one to recover `tau`. Groups have equal weight. `shown_in_1C` marks tau of 0.80 or higher.",
    "- `n_nuclei` counts all scored nuclei in the annotation. `in_network` records eligibility for network fitting. `n_metacells` counts overlapping metacells and `unique_nuclei_in_metacells` counts distinct nuclei represented in them. These counts repeat across modules. Sum them for one module only.", "",
    "## Figure 1C display limits", "",
    "The hME label refers to the stored module eigengene values. No Harmony adjustment was applied to this single sample. The minus and plus signs mark the lower and upper color limits for each module.", "",
    "| Figure color | 5th percentile | 95th percentile |",
    "|---|---:|---:|", endpoints[selected], "",
    "## Figure S1 source data", "",
    "The annotation counts in Supplementary File 2 correspond to the UMAP in panel A.",
    "In `Figure_S1_source_data/Soft_powers.csv`, each row records one tested power. `SFT.R.sq`, `slope` and `truncated.R.sq` describe the scale-free topology fit. The three k columns report mean, median and maximum connectivity.",
    sprintf("The smallest power with a fit of at least 0.80 was %d (R-squared %.4f), marked by `selected`.",
            power$Power[power$selected], power$SFT.R.sq[power$selected])
  )
  src <- file.path(dest, "Figure_S1_source_data")
  dir.create(src, recursive = TRUE, showWarnings = FALSE)
  write.csv(file1, file.path(dest, "Supplementary_File_1_Gene_membership.csv"), row.names = FALSE, na = "")
  write.csv(file2, file.path(dest, "Supplementary_File_2_UCell_by_annotation.csv"), row.names = FALSE)
  write.csv(power, file.path(src, "Soft_powers.csv"), row.names = FALSE)
  writeLines(enc2utf8(guide), file.path(dest, "README.md"), useBytes = TRUE)
  message("Exported ", nrow(file1), " genes and ", nrow(file2), " module-by-annotation records.")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript --vanilla FigureS1.R out_dir")
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
  here <- dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE))
  source(file.path(here, "Figure1A_hdWGCNA.R"), encoding = "UTF-8")
  render_figure1(args[1], here, target = "S1")
}
