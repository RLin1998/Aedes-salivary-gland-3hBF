#!/usr/bin/env Rscript
# Run after Figure 1A, or let Figure 1A call this file automatically.
# Rscript --vanilla Figure1B_TauSpecification.R MainFigure1

# Use the Tau-ranked display colors throughout the figure.
# The heatmap uses unscaled group means on the UCell scale, never row z-scores.
load_specificity <- function(d, mt) {
  get_csv <- function(key) read.csv(file.path(d,paste0(key,"_Global.csv")),
                                    check.names=FALSE, stringsAsFactors=FALSE)
  spec <- get_csv("Module_SpecificitySummary")
  spec <- spec[order(-spec$tau),]
  map <- get_csv("ModuleColorMap")
  groups <- get_csv("CelltypeOrder")$celltype
  long <- get_csv("Module_UCell_byCelltype")
  stopifnot(!anyDuplicated(map$module), !anyDuplicated(map$module_color),
            !anyDuplicated(groups), !anyDuplicated(spec$module),
            all(table(long$module,long$celltype)==1),
            setequal(spec$module,map$module),setequal(groups,long$celltype))
  spec$figure_color <- map$module_color[match(spec$module,map$module)]
  spec$network_color <- mt$color[match(spec$module,mt$module)]
  spec$hex <- unname(palette_modules[spec$figure_color])
  spec$n_genes <- as.integer(table(mt$module)[spec$module])
  spec$shown_in_C <- spec$tau>=.80
  score <- xtabs(mean_ucell~module+celltype,long)[spec$module,groups]
  tau_check <- apply(score,1,function(v) {
    if(max(v)==0) 0 else sum(1-v/max(v))/(length(v)-1)
  })
  stopifnot(nrow(spec)==7L, length(groups)==15L, nrow(long)==length(score),
            !anyNA(spec$hex), all(score>=0 & score<=1),
            max(abs(spec$tau-tau_check))<1e-12)
  list(spec=spec,score=score,groups=groups)
}

plot_b <- function(x,y,b) {
  txt(x,y,"B",13,b=TRUE)
  txt(x+167,y+9,"Cell-Type Mean UCell Scores for Modules",10.3,.5)
  x0 <- x+82
  y0 <- y+24
  dy <- 21.6
  dx <- 11.9
  heat <- ramp(c("#FFFFFF","#FBD9CB","#F39C80","#E8492F","#CD1D16"))
  for(i in seq_len(nrow(b$spec))) {
    m <- b$spec[i,]
    cy <- y0+dy*(i-.5)
    txt(x+42,cy,m$figure_color,8.1,1)
    boxfill(x+45,cy-6.2,34,12.4,m$hex,if(m$shown_in_C) ink else NA,1.2)
    fg <- if(m$figure_color=="yellow") "black" else "white"
    txt(x+62,cy,sprintf("Tau=%.2f",m$tau),6.4,.5,fg)
    boxfill(x0+(seq_along(b$groups)-1)*dx,cy-dy/2+.35,dx-.6,dy-.7,
            shade(b$score[i,],heat))
  }
  y_end <- y0+dy*nrow(b$spec)
  ln(x0-1,y_end+1,x0+length(b$groups)*dx+.5,y_end+1,lw=1.3)
  for(i in seq_along(b$groups)) {
    cx <- x0+(i-.5)*dx
    ln(cx,y_end+1,cx,y_end+2.2,lw=.9)
    txt(cx,y_end+5,b$groups[i],7.8,1,ang=45)
  }
  txt(x+282,y+75,"UCell Scores",6.3,.5)
  gradient_v(x+274,y+82,7,43,heat)
  for(z in (1:4)/5) {
    ln(x+279,y+82+43*(1-z),x+281,y+82+43*(1-z),"white",.5)
    txt(x+283,y+82+43*(1-z),sprintf("%.1f",z),6)
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript --vanilla Figure1B_TauSpecification.R out_dir")
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
  here <- dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE))
  source(file.path(here, "Figure1A_hdWGCNA.R"), encoding = "UTF-8")
  render_figure1(args[1], here, target = "B")
}
