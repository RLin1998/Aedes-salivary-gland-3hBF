# Juhn et al. (2011), Parasites & Vectors 4, 1. doi:10.1186/1756-3305-4-1
# The published groups are mutually exclusive. DL denotes the authors' DL
# group and does not require anatomical exclusivity. PL = proximal-lateral,
# DL = distal-lateral, M = medial. Use AAEL010235 from the Results text
# (see Fig. 3D,F), AAEL000726 from the Results and AAEL008305 from Fig. 5F.
juhn_reference <- function() read.table(text = "
gene        pattern  source_panel
AAEL000392  PL       2A
AAEL009670  PL       2B
AAEL006719  PL       2C
AAEL009081  PL       2D
AAEL015294  PL       2E
AAEL004597  PL       2F
AAEL009808  PL       2G
AAEL007777  PL       2H
AAEL007986  PL       2I
AAEL010893  PL       2J
AAEL004522  PL       2K
AAEL005596  PL       2L
AAEL003053  DL       3A
AAEL006423  DL       3B
AAEL010228  DL       3C
AAEL010235  DL       3D,3F
AAEL000793  DL       3E
AAEL000229  M        4A
AAEL000726  M        4B
AAEL000533  M        4C
AAEL008310  M        4D
AAEL009852  M        4E
AAEL003182  DL+M     5A
AAEL006347  DL+M     5B
AAEL006417  DL+M     5C
AAEL006424  DL+M     5D
AAEL006485  DL+M     5E
AAEL008305  DL+M     5F
AAEL003601  DL+M     5G
AAEL003600  DL+PL    5H
", header = TRUE, stringsAsFactors = FALSE)

# Reconstruct Supplementary File 10 from the reference and current membership.
# Only exact AAEL matches are used. A missing identifier has unknown status.
localization_data <- function(x, nodes) {
  ref <- juhn_reference()
  mem <- read_table(x$path(1, "Supplementary_File_1_Gene_membership.csv"))
  stopifnot(!anyDuplicated(ref$gene), !anyDuplicated(nodes$gene),
            !anyDuplicated(mem$gene_id), nrow(ref) == 30L)
  ref$doi <- "10.1186/1756-3305-4-1"
  ref$note <- ifelse(ref$gene == "AAEL010235",
    "Additional signal at the distal tip of PL and in the intermediate region", "")
  i <- match(ref$gene, mem$gene_id)
  j <- match(ref$gene, nodes$gene)
  ref$module_by_direct_ID <- mem$figure_color[i]
  ref$used_for_UCell <- mem$used_for_UCell[i]
  ref$in_Fig3BC <- !is.na(j)
  ref$network <- nodes$module[j]
  ref$alias_in_Fig3BC <- nodes$gene_alias[j]
  z <- ref[ref$in_Fig3BC, ]
  mods <- c("blue", "yellow")
  patterns <- c("DL", "DL+PL", "DL+M")
  stopifnot(all(z$network == z$module_by_direct_ID), setequal(z$network, mods),
            setequal(z$pattern, patterns))
  z <- z[order(match(z$network, mods), match(z$pattern, patterns)), ]
  tab <- with(z, table(module = factor(network, mods), pattern = factor(pattern, patterns)))
  if (!all(rowSums(tab) == 5L)) stop("Revisit the layout for the new number of matched genes.")
  counts <- data.frame(module = mods, total_nodes = as.integer(table(factor(nodes$module, mods))),
                       matched = as.integer(rowSums(tab)), unclass(tab),
                       row.names = NULL, check.names = FALSE)

  list(reference = ref, shown = z, counts = counts, patterns = patterns)
}

# A stylized gland viewed from the common duct at the base. The narrow neck
# connects each proximal segment to its distal tip. The dark fill identifies
# the published distribution class. All drawings use the same contours.
draw_gland <- function(x, y, pattern) {
  active <- strsplit(pattern, "+", fixed = TRUE)[[1]]
  # Local coordinates in typographic points. Positive v runs towards the duct.
  tissue <- function(u, v, name, side = 1) {
    dark <- name %in% active
    xspline(x + u*side, y + v, shape = -.62, open = FALSE,
            col = if (dark) "#344C61" else "#E7EDF2",
            border = if (dark) "#243A4D" else "#889BAC", lwd = .64)
  }
  canal <- function(u,v,side,col,w) {
    xspline(x + u*side, y + v, shape = -.65, open = TRUE, border = col, lwd = w)
  }
  shade <- function(name) if (name %in% active) "#98ADBB" else "#B3C2CF"
  light <- function(name) if (name %in% active) "#637E93" else "#FAFCFD"
  # Common duct and the three fine branches at its junction.
  for (col in c("#748B9B", "#F6F9FC")) {
    w <- if (col == "#748B9B") 2.2 else .85
    canal(c(.7,.45,-.48,0,0),c(16.7,14.9,11.8,9.5,6.8),1,col,w)
    for (s in c(-1, 1)) canal(c(0,1.4,3),c(10,8.9,7),s,col,w)
  }
  for (s in c(-1,1)) {
    # The lobes diverge as they leave the junction.
    tissue(c(1.1,1.7,3.4,4.2,5.9,6.8,8.3,9.8,10.8,11.8,11.8,11.2,10.5,9.0,
             7.7,6.4,5.3,3.5,2.0),
           c(8.5,6.5,5.3,3.8,2.9,1.4,.5,-.9,-1.3,.2,1.7,3.2,4.4,5.0,
             6.8,7.1,8.2,8.4,9.0),"PL",s)
    tissue(c(9.7,9.0,8.5,8.9,8.7,9.3,9.55,10.7,10.9,12.0,13.4,14.9,
             16.4,16.65,17.1,16.85,17.0,16.4,16.0,14.9,14.4,13.4,12.2,11.45),
           c(-.5,-1.9,-3.8,-5.1,-6.8,-8.3,-10.1,-11.5,-12.8,-14.4,-15.6,-15.8,
             -14.3,-13.1,-11.5,-9.5,-8.1,-6.2,-5.2,-4,-2.9,-2.1,-1.5,-.55),"DL",s)
    canal(c(1.75,5.1,8.2,10.65),c(8.4,5.7,3.4,-.6),s,shade("PL"),.63)
    canal(c(10.65,12.7,13.7,13.6,14.4),c(-.6,-4.1,-7.4,-10.8,-14.5),s,shade("DL"),.63)
    canal(c(12.65,11.8,10.6,10.1,9.85),c(-13.6,-11.8,-9.9,-7.5,-5.6),s,light("DL"),.78)
    canal(c(2.6,4.3,6.8),c(6.95,5.1,3.4),s,light("PL"),.68)
  }
  tissue(c(-.9,-1.4,-2.8,-3.5,-3.55,-4.2,-4.0,-4.4,-4.15,-3.4,-3.25,-2.3,-1.6,.2,
           1.95,2.8,3.0,3.8,3.6,4.2,4.0,4.25,3.85,3.6,2.4,1.3,.9),
         c(7,4.8,3.25,1.8,.2,-1.4,-3.0,-4.5,-6.2,-7.5,-9.3,-11.2,-12.2,-12.9,
           -12,-10.6,-9.1,-7.3,-6.1,-4.5,-3.0,-1.2,.1,1.8,3.9,5.6,7),"M")
  canal(c(0,.23,-.25,.25,.06),c(7.6,4.1,-1.8,-7.7,-11),1,shade("M"),.65)
  canal(c(-1.65,-2.63,-2.65,-2.1),c(-9.5,-6.4,-2.7,.4),1,light("M"),.7)
}

draw_localization <- function(spatial) {
  z <- spatial$shown
  module_color <- c(blue = "#324FAF", yellow = "#E6EA30")
  label(330.3,274.3,"D",12,0,font=2)
  edges <- c(338,400,454,508,562)
  centers <- (head(edges,-1)+tail(edges,-1))/2
  label(mean(range(edges)),276.5,"RNA Localization (Juhn et al., 2011)",10,font=1)
  cols <- centers[-1]
  for (k in seq_along(cols)) draw_gland(cols[k],303,spatial$patterns[k])
  label(centers,327,c("Gene","DL","DL + PL","DL + M"),7.5)
  bounds <- c(334,393,452)
  segments(edges[1],bounds,edges[5],bounds,col="#000000",lwd=.72)
  segments(edges[2:4],334,edges[2:4],452,col="#000000",lwd=.6)
  for (k in 1:2) {
    lines_y <- bounds[k]+11.8*(1:4)
    segments(edges[1],lines_y,edges[5],lines_y,col="#000000",lwd=.5)
  }
  for (k in seq_len(nrow(z))) {
    yy <- 339.9+(k-1)*11.8
    label(centers[1],yy,z$gene[k],7.4)
    edge <- if (z$network[k] == "blue") "#203B8F" else "#939620"
    disc(cols[match(z$pattern[k],spatial$patterns)],yy,3.25,module_color[z$network[k]],edge,.65)
  }
}

