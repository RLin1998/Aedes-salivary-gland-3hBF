# Layout and data for Figure 3A-D. Run Build_Figure3.R to build the entire figure.
# Direct execution of this earlier entry point also builds A-E and S3.
if (sys.nframe()==0L) {
  where <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
  source(file.path(where,"Build_Figure3.R"), encoding="UTF-8")
}
stem <- "Figure3_Salivary_Gland_Distal_medial_proteins"
page <- c(595.276, 497)
ink <- "#161619"
label <- function(x, y, value, size = 7, adj = .5, col = ink, font = 1) {
  text(x,y,labels=value,adj=c(adj,.5),cex=size/10,col=col,font=font)
}
disc <- function(x,y,r,fill,outline=NA,lwd=1) {
  symbols(x,y,circles=r,add=TRUE,inches=FALSE,bg=fill,fg=outline,lwd=lwd)
}

# Gene and label coordinates in points, measured from the upper left.
anchors <- function() {
  # Both diagrams use the same radius. Angular positions are for display only.
  # B has ten neighbours of AAEL003100 and two isolates above the ring.
  radius <- 75
  blue_hub <- data.frame(id="003100",x=450,y=131,tx=450,ty=142)
  angle <- (0:9)*pi/5
  blue_ring <- data.frame(
    id=c("022638","003600","010242","004899","000793",
         "026165","006423","010228","007394","006406"),
    x=blue_hub$x+radius*sin(angle),y=blue_hub$y-radius*cos(angle),
    tx=blue_hub$x+c(0,48,99,99,61,0,-57,-100,-100,-48),
    ty=blue_hub$y+c(-86,-71,-27,27,72,86,72,27,-27,-71))
  blue_isolates <- data.frame(id=c("010235","023746"),x=c(369,531),
                              y=c(54,54),tx=c(369,531),ty=c(45,45))
  tab <- rbind(blue_hub,blue_ring,blue_isolates)
  # C has one hub joined to all twelve other non-isolated nodes.
  # Node placement is for display only. The four corners hold degree-zero genes.
  hub <- data.frame(id="009993",x=162,y=363,tx=162,ty=374)
  theta <- (0:11)*pi/6
  ring <- data.frame(
    id=c("003107","003182","014644","006347","006333","003601",
         "006485","013138","002656","008619","026571","006417"),
    x=hub$x+radius*sin(theta),y=hub$y-radius*cos(theta),
    tx=hub$x+c(0,51,95,121,95,51,0,-51,-95,-104,-95,-51),
    ty=hub$y+c(-86,-76,-42,0,42,76,86,76,42,0,-42,-76))
  isolated <- data.frame(id=c("019596","000931","021554","006321"),
                         x=c(56,268,56,268),y=c(296,296,430,430),
                         tx=c(56,268,56,268),ty=c(288,288,438,438))
  tab <- rbind(tab,hub,ring,isolated)
  tab$gene <- paste0("AAEL",tab$id)
  tab
}
# Manual annotations from the manuscript figure. These fields do not enter
# the statistical tests or the topology filter.
artwork_labels <- function(ids) {
  red <- paste0("AAEL",c("010235","007394","003600","000793","006423"))
  orange <- paste0("AAEL",c("006333","006347","006485"))
  alias <- c(AAEL010235="Aegyptin",AAEL000793="AaVA-1",AAEL006347="Apyrase")
  data.frame(gene_alias=unname(alias[ids]),
             figure_annotation=ifelse(ids %in% red, "Venom allergen",
                               ifelse(ids %in% orange, "Phosphohydrolase", NA_character_)))
}
draw_overlap <- function(a) {
  label(33,33.8,"A",12,0,font=2)
  label(152.6,41.3,"Cross-omics Leading-edge Concordance",10)
  x <- function(j) 69.45 + 320.85*j
  y <- c(75.74,133.14,190.44)
  xt <- seq(0,.5,.1)
  segments(x(xt+.05)[1:5],50,x(xt+.05)[1:5],225,col="#E3E3E3",lwd=.6)
  segments(x(xt),50,x(xt),225,col="#E3E3E3",lwd=1.2)
  segments(65.85,y,237.5,y,col="#E3E3E3",lwd=1.2)
  rect(65.85,50,237.5,225,border=ink,lwd=.9)
  segments(63.5,y,65.85,y,lwd=.72)
  segments(x(xt),225,x(xt),227,lwd=.72)
  label(62.25,y,a$module,8,1,col="#45454C")
  label(x(xt),229.7,sprintf("%.1f",xt),7,col="#45454C")
  label(152.5,239.8,"Jaccard similarity coefficient",8)
  palette <- colorRampPalette(c("#F02125","#F05652","#E17E7B","#B5B1B1"))(150)
  clr <- ifelse(a$BH<.05, palette[1L+round(149*pmin(1,a$BH/.05))],"#7B7F84")
  size <- function(n) 3.51+4.72*sqrt((n-min(a$shared_n))/diff(range(a$shared_n)))
  disc(x(a$jaccard),y,size(a$shared_n),clr)
  label(241.6,57.6,"Hypergeometric FDR",7,0)
  rasterImage(as.raster(matrix(rev(palette),ncol=1)),246.6,115,256.2,66.95,interpolate=TRUE)
  at <- seq(115,66.95,length.out=6)
  segments(246.6,at,248.5,at,col="white",lwd=.5)
  segments(254.3,at,256.2,at,col="white",lwd=.5)
  label(259.1,at,sprintf("%.2f",seq(0,.05,.01)),6,0)
  label(239.6,129.6,"Shared leading-edge genes",7,0)
  n <- c(15,20,25,30,35)
  yl <- c(146.53,159.72,175.60,193.41,212.83)
  disc(rep(251.63,5),yl,size(n),"#1C1C1D")
  label(264.7,yl,n,7,0)
}

draw_network <- function(net,m) {
  blue <- m=="blue"
  col <- if (blue) "#324FAF" else "#E6EA30"
  ring <- if (blue) "#E81F25" else "#F29F28"
  n <- net$nodes[net$nodes$module==m,]
  e <- net$edges[net$edges$module==m,]
  map <- anchors()
  d <- map[match(n$gene,map$gene),]
  stopifnot(!anyNA(d$x),identical(n$gene,d$gene))
  if (blue) {
    stopifnot(nrow(n)==13L, nrow(e)==20L,
      n$gene[which.max(n$degree)]=="AAEL003100", max(n$degree)==10,
      setequal(n$gene[n$degree==0],paste0("AAEL",c("010235","023746"))))
  } else {
    stopifnot(nrow(n)==17L, nrow(e)==34L,
      n$gene[which.max(n$degree)]=="AAEL009993", max(n$degree)==12,
      setequal(n$gene[n$degree==0],paste0("AAEL",c("019596","000931","021554","006321"))))
  }
  i <- match(e$from,n$gene)
  j <- match(e$to,n$gene)
  w <- (e$TOM-min(e$TOM))/diff(range(e$TOM))
  segments(d$x[i],d$y[i],d$x[j],d$y[j],lwd=(.43+3.41*w)/.75,col="#5C60695A")
  r <- if (blue) 2.08+4.20*sqrt(n$degree/10) else 2.20+3.62*sqrt(n$degree/11)
  for(k in seq_len(nrow(n))) {
    if (!is.na(n$figure_annotation[k])) {
      width <- if (n$degree[k]==0) 1 else if (n$degree[k]<4 || n$gene[k]=="AAEL006333") 2 else 3
      disc(d$x[k],d$y[k],r[k]+width/2-.25,ring)
      disc(d$x[k],d$y[k],r[k]-width/2-.25,col)
    } else disc(d$x[k],d$y[k],r[k],col)
  }
  for(k in seq_len(nrow(n))) {
    gene <- n$gene[k]
    alias <- n$gene_alias[k]
    if (gene %in% c("AAEL009993","AAEL003100")) {
      # Keep the hub label clear of spokes, retaining the full network underneath.
      half <- strwidth(gene,cex=.7)/2 + .7
      rect(d$tx[k]-half,d$ty[k]-3.7,d$tx[k]+half,d$ty[k]+3.7,
           border=NA,col="#FFFFFFED")
    }
    if(is.na(alias)) {
      label(d$tx[k],d$ty[k],gene)
    } else {
      a <- paste0(gene," ")
      b <- paste0("(",alias,")")
      wa <- strwidth(a,cex=.7)
      wb <- strwidth(b,cex=.7,font=3)
      start <- d$tx[k]-(wa+wb)/2
      label(start,d$ty[k],a,7,0)
      label(start+wa,d$ty[k],b,7,0,font=3)
    }
  }
  if (blue) {
    label(330.3,33.8,"B",12,0,font=2)
    disc(497,220,4.93,"white",ring,2/.75)
    label(505.75,220,"Venom allergen",8,0,ring,3)
  } else {
    label(33,274.3,"C",12,0,font=2)
    disc(206,451,4.93,"white",ring,2/.75)
    label(214.82,451,"Phosphohydrolase",8,0,ring,3)
  }
}

draw_abcd <- function(supp, src, stage) {
  load_table <- function(s) read_table(file.path(src,s))
  a <- load_table("Figure_3A_overlap.csv")
  a <- a[a$background=="All module genes", ]
  net <- list(nodes=load_table("Figure_3BC_nodes.csv"),edges=load_table("Figure_3BC_retained_edges.csv"))
  ref <- read_table(file.path(supp,"Supplementary_File_10_RNA_localization.csv"))
  z <- ref[ref$in_Fig3BC, ]
  pat <- c("DL","DL+PL","DL+M")
  z <- z[order(match(z$network,c("blue","yellow")),match(z$pattern,pat)), ]
  spatial <- list(shown=z,patterns=pat)
  stopifnot(nrow(a)==3L,nrow(z)==10L,nrow(net$nodes)==30L,nrow(net$edges)==54L,
            !anyNA(match(z$gene,net$nodes$gene)),identical(z$network,rep(c("blue","yellow"),each=5)))
  cairo_pdf(file.path(stage,"Figure3_ABCD.pdf"),width=page[1]/72,height=page[2]/72,
            family="Arial",pointsize=10,bg="white")
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",fg=ink,family="Arial")
  plot.new()
  plot.window(c(0,page[1]),c(page[2],0),asp=1)
  draw_overlap(a)
  draw_network(net,"blue")
  draw_network(net,"yellow")
  draw_localization(spatial)
}

compute_abcd <- function(root,out,network=NULL) {
  x <- read_inputs(root)
  cores <- get_cores(x)
  a <- overlap_stats(cores,x$sets)
  net <- network_data(x,cores,a,network)
  supp <- file.path(out,"Supplementary")
  src <- file.path(supp,"Figure_3_source_data")
  dir.create(src,recursive=TRUE,showWarnings=FALSE)
  f <- feature_table(x,cores)
  idx <- match(net$nodes$gene,f$gene)
  stopifnot(all(f$shared[idx]),setequal(anchors()$gene,net$nodes$gene))
  net$nodes$imputed_n <- f$NBF_missing[idx]+f$BF_missing[idx]
  net$nodes <- cbind(net$nodes,artwork_labels(net$nodes$gene))
  hit <- match(f$gene,net$nodes$gene)
  f$network_degree <- net$nodes$degree[hit]
  f$gene_alias <- net$nodes$gene_alias[hit]
  f$figure_annotation <- net$nodes$figure_annotation[hit]
  write_table(f,file.path(supp,"Supplementary_File_8_Leading_edge_genes.csv"))
  dest <- file.path(supp,"Supplementary_File_9_TOM_pairs.csv")
  if (!is.null(network) || !file.exists(dest)) {
    full <- net$pairs
    full$TOM <- sprintf("%.17g",full$TOM)
    full$cutoff <- sprintf("%.17g",full$cutoff)
    write_table(full,dest)
  }
  write_table(overlap_summary(x,cores),file.path(src,"Figure_3A_overlap.csv"))
  write_table(net$nodes,file.path(src,"Figure_3BC_nodes.csv"))
  write_table(net$edges,file.path(src,"Figure_3BC_retained_edges.csv"))
  write_table(net$summary,file.path(src,"Figure_3BC_network_summary.csv"))
  spatial <- localization_data(x,net$nodes)
  write_table(spatial$reference, file.path(supp,"Supplementary_File_10_RNA_localization.csv"))
  write_table(spatial$counts, file.path(src,"Figure_3D_pattern_counts.csv"))
  print(a[,c("module","RNA_n","protein_n","shared_n","jaccard","BH")])
  print(net$summary)
}
