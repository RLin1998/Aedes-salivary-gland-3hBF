# Run with Rscript --vanilla Figure2_S2.R [--plot-only]
# Full analysis reads Supplementary Files 1, 2, 6 and 7.
# --plot-only reads Files 3-7 and requires only base R and ragg.
# Optionally pass a project root or flat CSV folder, then an output directory.
# The three sibling R files contain the analysis routines.

write_table <- function(x, where, name) {
  write.csv(x, file.path(where, paste0(name, ".csv")), row.names = FALSE, na = "")
}

s2_data <- function(z) {
  r <- z$rna$deg
  p <- z$prot$res
  ids <- intersect(r$gene, na.omit(p$AAEL))
  r <- r[match(ids, r$gene), ]
  p <- p[match(ids, p$AAEL), ]
  stopifnot(identical(r$gene, p$AAEL), !anyDuplicated(ids))
  group <- c("Neither", "RNA only", "Protein only", "Both")
  category <- group[1L + (r$Sig != "None") + 2L * (p$Sig != "None")]
  matched <- data.frame(AAEL = ids, Accession = p$Accession,
                        RNA_log2FC = r$log2FoldChange, RNA_FDR = r$padj, RNA_call = r$Sig,
                        protein_log2FC = p$logFC, protein_FDR = p$adj.P.Val,
                        protein_call = p$Sig, class = factor(category, levels = group),
                        WT_missing = p$WT_missing, BF_missing = p$BF_missing)
  ct <- cor.test(matched$RNA_log2FC, matched$protein_log2FC, method = "spearman", exact = FALSE)
  make_pca <- function(x, assay, condition) {
    fit <- prcomp(t(x), center = TRUE, scale. = FALSE)
    pct <- 100 * fit$sdev^2 / sum(fit$sdev^2)
    # Orient PC1 for display only, with the BF group on the right.
    sign1 <- if (mean(fit$x[condition == "BF", 1]) < 0) -1 else 1
    data.frame(assay = assay, sample = colnames(x), condition = condition, replicate = rep(1:3, 2),
               n_features = nrow(x), PC1 = sign1 * fit$x[, 1], PC2 = fit$x[, 2],
               PC1_percent = pct[1], PC2_percent = pct[2], row.names = NULL)
  }
  pcs <- rbind(make_pca(log2(z$rna$norm + 1), "RNA", as.character(z$rna$metadata$condition)),
               make_pca(z$prot$expr, "Protein", rep(c("NBF", "BF"), each = 3)))
  d <- z$sens$features
  d <- d[d$calls > 0, ]
  d <- d[order(-d$up_calls, -d$down_calls, d$AAEL), ]
  list(pcs = pcs, matched = matched, freq = d,
       cor = data.frame(n = length(ids), Spearman_rho = unname(ct$estimate), P_value = ct$p.value))
}

export_stats <- function(z, s, supp, src, qc) {
  r <- z$rna$all
  r$in_2A_and_2B <- !is.na(r$padj) & is.finite(r$stat)
  r$analysis_status <- ifelse(!r$passed_mean_filter, "Mean count <= 3",
                              ifelse(r$in_2A_and_2B, "Included", "Missing adjusted P"))
  p <- z$dat$info
  fit <- z$prot$res
  for (col in setdiff(names(fit), names(p))) p[[col]] <- fit[[col]][match(p$Accession, fit$Accession)]
  p$in_2D <- p$retained & !is.na(p$AAEL)
  p$group_all_missing <- p$WT_missing == 3 | p$BF_missing == 3
  a <- z$sens$features
  cc <- z$sens$complete
  for (id in c("n_seeds", "up_calls", "down_calls")) p[[id]] <- a[[id]][match(p$Accession, a$Accession)]
  for (id in c("logFC", "t", "P.Value", "adj.P.Val", "Sig")) {
    p[[paste0("complete_only_", id)]] <- cc[[id]][match(p$Accession, cc$Accession)]
  }
  colors <- setNames(rep(names(z$modules), lengths(z$modules)), unlist(z$modules))
  r$figure_color <- unname(colors[r$gene])
  p$figure_color <- unname(colors[p$AAEL])
  g <- rbind(data.frame(assay = "RNA", z$rg), data.frame(assay = "Protein", z$pg))
  g$significant <- g$p.adjust < .05
  g$both_positive <- g$ID %in% joint_positive(z)
  write_table(r, supp, "Supplementary_File_3_RNA")
  write_table(p, supp, "Supplementary_File_4_Proteins")
  write_table(g, supp, "Supplementary_File_5_Module_GSEA")
  write_table(s$pcs, src, "S2AB_PCA")
  write_table(s$matched, src, "S2C_matched_effects")
  write_table(s$cor, src, "S2C_correlation")
  write_table(s$freq, src, "S2D_protein_calls")
  write_table(z$sens$seeds, src, "S2D_counts_by_seed")
  write_table(z$sens$gsea, src, "Protein_GSEA_by_seed")
  write_table(z$sens$complete_gsea, src, "Protein_GSEA_complete_only")
  write_table(z$rna$metadata, qc, "RNA_sample_information")
  write_table(data.frame(sample = colnames(z$dat$log),
                         n_missing_retained = colSums(is.na(z$dat$log)),
                         n_observed_retained = colSums(!is.na(z$dat$log))), qc, "Protein_sample_information")
  alt <- z$rna$all[is.finite(z$rna$all$stat), ]
  write_table(module_gsea(setNames(alt$stat, alt$gene), z$modules), qc, "RNA_GSEA_all_finite_Wald")
  invisible(NULL)
}

joint_positive <- function(z) {
  pos <- function(a) a$ID[a$NES > 0 & a$p.adjust < 0.05]
  intersect(pos(z$rg), pos(z$pg))
}

save_figure <- function(base, width, height, draw) {
  for (fmt in c("pdf", "png")) {
    path <- paste0(base, ".", fmt)
    if (fmt == "pdf") {
      pdf(path, width = width, height = height, family = "Helvetica",
          pointsize = 10, useDingbats = FALSE, bg = "white", title = basename(base))
    } else {
      ragg::agg_png(path, width = width, height = height, units = "in", res = 450,
                    pointsize = 10, background = "white")
    }
    tryCatch(draw(), finally = dev.off())
  }
}

ink <- "#20252B"
muted <- "#46505A"
vol_cols <- c(Down = "#546DE5", None = "#C9D2DC", Up = "#FF4757")
# Coordinates below are fractions of the page. Draw all labels as vector text.
panel <- function(rect, xl, yl, tag, title, label_x, label_y, title_y = .050, main_size = 1) {
  par(fig = rect, mar = rep(0, 4), xaxs = "i", yaxs = "i", new = tag != "A",
      cex = 1, las = 1, xpd = FALSE, col = ink, fg = ink, col.axis = muted)
  plot.new()
  plot.window(xlim = xl, ylim = yl)
  text(grconvertX(label_x, "ndc"), grconvertY(label_y, "ndc"), tag,
       adj = c(0, .5), font = 2, cex = 1.23, xpd = NA)
  outside(.5, 1 + title_y, title, cex = main_size)
}
outside <- function(x, y, label, ...) {
  u <- par("usr")
  text(u[1] + x * diff(u[1:2]), u[3] + y * diff(u[3:4]), labels = label, xpd = NA, ...)
}
axes <- function(xt, yt, xlab, ylab = "") {
  axis(1, at = xt, mgp = c(0, .36, 0), tck = -.012, lwd = .55, cex.axis = .8)
  if (length(yt)) axis(2, at = yt, mgp = c(0, .38, 0), tck = -.012, lwd = .55, cex.axis = .8)
  box(lwd = .65)
  outside(.5, -.133, xlab, cex = .94)
  if (nzchar(ylab)) outside(-.135, .5, ylab, srt = 90, cex = .94)
}

volcano <- function(df, rna) {
  x <- if (rna) df$log2FoldChange else df$logFC
  y <- -log10(if (rna) df$padj else df$adj.P.Val)
  cut <- if (rna) 1 else .378
  lim <- max(if (rna) 12 else 5, ceiling(max(abs(x))))
  top <- max(if (rna) 60 else 4.5, 1.05 * max(y))
  panel(c(.093, .430, if (rna) c(.560, .905) else c(.082, .427)),
        c(-1, 1) * lim * 1.06, c(-.046, 1.025) * top, if (rna) "A" else "C",
        paste(if (rna) "Transcriptome" else "Proteome", "Differential Expression"),
        .019, if (rna) .961 else .483)
  xt <- if (rna) seq(-10, 10, 5) else seq(-5, 5, 2.5)
  yt <- if (rna) seq(0, top, 20) else seq(0, top, 1)
  abline(v = xt, h = yt, col = "#E2E5E8", lwd = .7)
  for (sig in c("None", "Down", "Up")) {
    i <- df$Sig == sig
    points(x[i], y[i], pch = 16, cex = if (rna) .94 else 1.05,
           col = adjustcolor(vol_cols[sig], if (sig == "None") .45 else .50))
  }
  abline(v = c(-cut, cut), h = -log10(.05), lty = 4, col = "#212327", lwd = 1.2)
  axes(xt, yt, "log2FC", "-log10(P.adjust)")
  legend("topleft", inset = .045, legend = names(vol_cols), pch = 16,
         col = adjustcolor(vol_cols, .72), pt.cex = 1.04, cex = .82, y.intersp = 1.17,
         bg = "#FFFFFFE5", box.lwd = .6, box.col = ink)
}

bubble <- function(g, shared, rna) {
  # Keep the row order from the original assembled figure.
  order_top <- if (rna) c("blue", "yellow", "turquoise", "green", "brown") else
                         c("blue", "yellow", "green", "brown", "turquoise")
  stopifnot(setequal(g$ID, order_top))
  g <- g[match(rev(order_top), g$ID), ]
  panel(c(.530, .858, if (rna) c(.560, .905) else c(.082, .427)),
        if (rna) c(-.13, 2.39) else c(-1.84, 2.42), c(.40, 5.60),
        if (rna) "B" else "D",
        paste(if (rna) "Transcriptome" else "Proteome", "GSEA of Co-expression Module"),
        .451, if (rna) .961 else .483, main_size = .96)
  xt <- if (rna) seq(0, 2, .5) else -1:2
  abline(v = xt, col = "#E1E4E7", lwd = .7)
  abline(v = 0, lty = 2, col = "#818991", lwd = .9)
  axes(xt, NULL, "Normalized Enrichment Score (NES)")
  ramp <- colorRampPalette(c("#F22B2D", "#F15A50", "#E88980", "#A4CFD8"))(220)
  scale_q <- function(q) pmax(0, pmin(1, (log10(q) + 6) / (log10(.05) + 6)))
  hue <- ifelse(g$p.adjust < .05, ramp[1 + round(219 * scale_q(g$p.adjust))], "#C9CBCD")
  size <- function(n) .62 + 1.95 * sqrt(n / 1750)
  for (i in seq_len(nrow(g))) {
    outside(-.022, (i - .4) / 5.2, g$ID[i], adj = c(1, .5), col = muted, cex = .82,
            font = if (g$ID[i] %in% shared) 2 else 1)
    points(g$NES[i], i, pch = 16, cex = size(g$setSize[i]), col = hue[i])
  }
  outside(1.047, .893, "p.adjust", adj = c(0, .5), cex = .79)
  u <- par("usr")
  xf <- function(t) u[1] + diff(u[1:2]) * t
  yf <- function(t) u[3] + diff(u[3:4]) * (.482 + .346 * t)
  xx <- xf(c(1.047, 1.096))
  yy <- yf(seq(0, 1, length.out = 221))
  rect(xx[1], yy[-221], xx[2], yy[-1], col = ramp, border = NA, xpd = NA)
  rect(xx[1], min(yy), xx[2], max(yy), border = ink, lwd = .6, xpd = NA)
  labs <- c("1e-6", "1e-5", "1e-4", "0.001", "0.01", "0.05")
  ty <- yf(scale_q(as.numeric(labs)))
  segments(xx[2], ty, xf(1.107), ty, lwd = .5, xpd = NA)
  text(xf(1.12), ty, labs, adj = c(0, .5), cex = .68, xpd = NA)
  outside(1.047, .365, "Gene set size", adj = c(0, .5), cex = .78)
  n <- c(100, 500, 1000, 1500)
  center <- c(.295, .229, .151, .058)
  points(rep(xf(1.076), 4), u[3] + diff(u[3:4]) * center, pch = 16,
         col = ink, cex = size(n), xpd = NA)
  outside(1.126, center, n, adj = c(0, .5), cex = .72)
}
draw_main <- function(z) {
  shared <- joint_positive(z)
  volcano(z$rna$deg, TRUE)
  bubble(z$rg, shared, TRUE)
  volcano(z$prot$res, FALSE)
  bubble(z$pg, shared, FALSE)
}

draw_pca <- function(s, rna) {
  d <- s$pcs[s$pcs$assay == if (rna) "RNA" else "Protein", ]
  padded <- function(v, f) range(v) + c(-1, 1) * diff(range(v)) * f
  panel(c(if (rna) c(.095, .448) else c(.598, .951), .590, .914),
        padded(d$PC1, .215), padded(d$PC2, .17), if (rna) "A" else "B",
        if (rna) "Transcriptome PCA" else "Proteome PCA", if (rna) .016 else .515,
        .963, main_size = 1.07)
  xt <- pretty(d$PC1, 4)
  yt <- pretty(d$PC2, 4)
  abline(h = yt, v = xt, col = "#E5E9ED", lwd = .7)
  axes(xt, yt, sprintf("PC1 (%.1f%%)", d$PC1_percent[1]), sprintf("PC2 (%.1f%%)", d$PC2_percent[1]))
  cols <- c(NBF = "#236889", BF = "#C75029")
  lab <- paste0(d$condition, d$replicate)
  pos <- if (rna) c(4, 4, 4, 2, 2, 2) else c(2, 2, 4, 4, 2, 2)
  points(d$PC1, d$PC2, pch = ifelse(d$condition == "NBF", 16, 17),
         cex = 1.2, col = cols[d$condition])
  text(d$PC1, d$PC2, lab, col = cols[d$condition], pos = pos, offset = .56, cex = .77, xpd = NA)
}

draw_pairs <- function(s) {
  d <- s$matched
  panel(c(.095, .448, .098, .431), c(-11.2, 10), c(-2.65, 4.4), "C",
        "RNA and protein effect sizes", .016, .486, title_y = .099, main_size = 1.05)
  outside(.5, 1.029, bquote(.(format(s$cor$n, big.mark = ","))~genes~~~~
          Spearman~italic(r)[s] == .(sprintf("%.3f", s$cor$Spearman_rho))~~~~
          italic(P) == .(sprintf("%.2g", s$cor$P_value))), cex = .77, col = muted)
  xt <- seq(-10, 10, 5)
  yt <- -2:4
  abline(h = yt, v = xt, col = "#E7EBEE", lwd = .6)
  abline(h = 0, v = 0, col = "#838D96", lty = 2, lwd = .7)
  cols <- c("#B1B9C2", "#236889", "#D35421", "#752D9A")
  for (i in 1:4) {
    a <- d[as.integer(d$class) == i, ]
    points(a$RNA_log2FC, a$protein_log2FC, col = adjustcolor(cols[i], c(.36, .7, 1, 1)[i]),
           cex = c(.38, .50, .83, 1.1)[i], pch = 16)
  }
  both <- d[d$class == "Both", ]
  if (nrow(both) == 1L) {
    segments(both$RNA_log2FC + .16, both$protein_log2FC + .07, 2, 2.05, col = cols[4], lwd = .8)
    text(2.12, 2.11, both$AAEL, adj = c(0, .5), col = cols[4], cex = .75)
  }
  legend("topleft", legend = paste0(levels(d$class), " (", format(as.integer(table(d$class)),
         big.mark = ",", trim = TRUE), ")"), col = cols, pch = 16, bty = "n", cex = .74,
         x.intersp = .72, y.intersp = 1.13)
  axes(xt, yt, "RNA log2FC", "Protein log2FC")
}

draw_calls <- function(s) {
  d <- s$freq
  n <- nrow(d)
  panel(c(.639, .885, .098, .431), c(0, 100), c(.3, n + .7), "D",
        "", .515, .486)
  outside(.43, 1.099, "Protein calls across imputations", cex = 1.05)
  outside(-.045, 1.032, "Protein", adj = c(1, .5), cex = .72, col = muted)
  outside(c(1.15, 1.33), 1.032, c("NBF", "BF"), cex = .72, col = muted)
  outside(.50, 1.032, "Significant runs", cex = .72, col = muted)
  outside(1.24, 1.097, "Missing", cex = .72, col = muted)
  at <- seq(0, 100, 25)
  abline(v = at, col = "#E5E9ED", lwd = .7)
  y <- n:1
  cols <- ifelse(d$up_calls > 0, "#D35421", "#236889")
  pct <- 100 * d$calls / d$n_seeds
  rect(0, y - .29, pct, y + .29, col = cols, border = NA)
  text(-4.5, y, ifelse(is.na(d$AAEL), d$Accession, d$AAEL), adj = c(1, .5),
       xpd = NA, cex = .70, col = ink)
  for (i in seq_along(pct)) {
    high <- pct[i] > 80
    text(if (high) pct[i] - 3 else pct[i] + 3, y[i], paste0(pct[i], "%"),
         adj = c(as.numeric(high), .5), xpd = NA, cex = .65, col = if (high) "white" else ink)
  }
  for (k in 1:2) {
    miss <- if (k == 1) d$WT_missing else d$BF_missing
    text(c(115, 133)[k], y, miss, col = ifelse(miss > 0, "#AE462B", "#687584"),
         cex = .75, xpd = NA)
  }
  axis(1, at = at, mgp = c(0, .36, 0), tck = -.012, lwd = .55, cex.axis = .8)
  outside(.48, -.133, "Runs passing both thresholds (%)", cex = .87)
  outside(.21, -.217, "Up", col = "#D35421", font = 2, cex = .82)
  outside(.66, -.217, "Down", col = "#236889", font = 2, cex = .82)
}
draw_s2 <- function(s) {
  draw_pca(s, TRUE)
  draw_pca(s, FALSE)
  draw_pairs(s)
  draw_calls(s)
}


# The release supports the manuscript tree or one folder containing downloaded CSVs.
locate_tables <- function(root) {
  file6 <- "Supplementary_File_6_RNA_Expression.csv"
  flat <- file.exists(file.path(root, file6))
  supp <- if (flat) root else file.path(root, "MainFigure2", "Supplementary")
  modules <- if (flat) root else file.path(root, "MainFigure1", "Supplementary")
  inputs <- list(rna = file.path(supp, file6),
                 protein = file.path(supp, "Supplementary_File_7_Protein_Expression.csv"),
                 modules = modules, supp = supp, flat = flat)
  for (f in c(inputs$rna, inputs$protein)) if (!file.exists(f)) stop("Missing file ", f)
  inputs
}

# Optional fast path. Recompute both PCAs from the published processed
# matrices and use the released differential and enrichment tables for 2A-D.
read_for_plot <- function(inputs) {
  get_table <- function(stem) {
    path <- file.path(inputs$supp, paste0("Supplementary_File_", stem, ".csv"))
    if (!file.exists(path)) stop("Plot-only mode requires ", path)
    read.csv(path, check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
  }
  r <- rna_input(inputs$rna)
  p <- protein_input(inputs$protein)
  a <- get_table("3_RNA")
  b <- get_table("4_Proteins")
  g <- get_table("5_Module_GSEA")
  stopifnot(!anyDuplicated(a$gene), !anyDuplicated(b$Accession),
            setequal(a$gene, rownames(r$raw)), setequal(b$Accession, rownames(p$raw)))
  a <- a[match(rownames(r$raw), a$gene), ]
  b <- b[match(rownames(p$raw), b$Accession), ]
  pass <- rowMeans(r$raw) > 3
  keep <- p$info$retained
  stopifnot(all(a$passed_mean_filter == pass), all(b$retained == keep),
            all(b$WT_missing == p$info$WT_missing), all(b$BF_missing == p$info$BF_missing),
            identical(b$AAEL, p$info$AAEL), all(r$table$passed_mean_filter == pass),
            all(p$table$retained == keep))
  norm <- as.matrix(r$table[pass, paste0("normalized_", r$labs)])
  dimnames(norm) <- list(a$gene[pass], colnames(r$raw))
  imp <- as.matrix(p$table[keep, paste0("log2_imputed_", p$labs)])
  dimnames(imp) <- dimnames(p$log)
  stopifnot(all(is.finite(norm)), all(is.finite(imp)),
            max(abs(rowMeans(norm) - a$baseMean[pass])) < 1e-6,
            max(abs(imp - p$log), na.rm = TRUE) < 1e-8,
            max(abs(rowMeans(imp) - b$AveExpr[keep])) < 1e-8)
  deg <- a[a$in_2A_and_2B, ]
  deg <- deg[order(deg$pvalue, -deg$log2FoldChange), ]
  fit <- b[keep, ]
  freq <- fit[, c("Accession", "AAEL", "WT_missing", "BF_missing", "Sig",
                  "n_seeds", "up_calls", "down_calls")]
  freq$calls <- freq$up_calls + freq$down_calls
  list(rna = list(deg = deg, norm = norm, metadata = r$metadata),
       prot = list(res = fit, expr = imp), sens = list(features = freq),
       rg = g[g$assay == "RNA", ], pg = g[g$assay == "Protein", ])
}

build_figure2 <- function(inputs, out, plot_only = FALSE) {
  supp <- file.path(out, "Supplementary")
  dir.create(supp, recursive = TRUE, showWarnings = FALSE)
  z <- if (plot_only) read_for_plot(inputs) else figure2_stats(inputs)
  s <- s2_data(z)
  if (!plot_only) {
    src <- file.path(supp, "Figure_S2_source_data")
    qc <- file.path(out, "Verification")
    for (x in c(src, qc)) dir.create(x, recursive = TRUE, showWarnings = FALSE)
    export_stats(z, s, supp, src, qc)
  }
  save_figure(file.path(out, "Figure2_Salivary_Gland_Transcriptome_and_Proteome"),
              7.6, 7.1, function() draw_main(z))
  save_figure(file.path(supp, "Figure_S2"), 7.6, 6.9, function() draw_s2(s))
  if (!plot_only) writeLines(capture.output(sessionInfo()), file.path(qc, "sessionInfo.txt"))
  message("Finished Figure 2 and Figure S2 in ", normalizePath(out))
  invisible(z)
}

if (sys.nframe() == 0L) {
  arg <- commandArgs(trailingOnly = TRUE)
  plot_only <- "--plot-only" %in% arg
  arg <- arg[arg != "--plot-only"]
  if (length(arg) > 2L || any(startsWith(arg, "--"))) {
    stop("Usage: Rscript Figure2_S2.R [project_or_csv_directory] [output_directory] [--plot-only]")
  }
  here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
  for (f in c("Figure2A_RNA.R", "Figure2C_Protein.R", "Figure2BD_GSEA.R")) source(file.path(here, f))
  root <- normalizePath(if (length(arg)) arg[1] else here, mustWork = TRUE)
  inputs <- locate_tables(root)
  out <- if (length(arg) >= 2L) arg[2] else file.path(root, "MainFigure2")
  build_figure2(inputs, out, plot_only)
}
