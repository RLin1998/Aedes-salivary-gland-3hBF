#!/usr/bin/env Rscript
# Run after Figure 1A, or let Figure 1A call this file automatically.
# Rscript --vanilla Figure1C_hME.R MainFigure1

# Retain the artwork's hME label. This single-sample atlas has no Harmony
# correction. ResetModuleNames stores the same values in both slots.
prepare_maps <- function(w,md,xy,spec,d) {
  if(!is.null(w$hMEs) && !identical(w$MEs,w$hMEs)) {
    stop("The ordinary and harmonized eigengenes differ. Check the sample design.")
  }
  stopifnot(identical(rownames(md),rownames(xy)),identical(rownames(md),rownames(w$MEs)),
            length(unique(md$sample))==1, all(spec$module %in% colnames(w$MEs)))
  me <- as.matrix(w$MEs[,spec$module,drop=FALSE])
  limits <- apply(me,2,quantile,c(.05,.95))
  stopifnot(all(is.finite(limits)),all(limits[2,]>limits[1,]))
  write.csv(data.frame(module=spec$module,figure_color=spec$figure_color,
                       ME_p05=limits[1,],ME_p95=limits[2,]),
            file.path(d,"ME_display_limits.csv"),row.names=FALSE)
  write.csv(data.frame(nucleus=rownames(md),annotation=md$annotation,sample=md$sample,
                       xy,me,md[,make.names(paste0(spec$module,"_UCell"))],check.names=FALSE),
            file.path(d,"Nucleus_coordinates_ME_UCell.csv"),row.names=FALSE)
  # Guard the atlas-specific callouts against a changed network or sample.
  chosen <- spec[spec$shown_in_C,]
  expected <- c(turquoise="Medial lobes",blue="Distal-lateral lobes",
                brown="Fat tissue, CECN",yellow="Distal-lateral lobes",
                green="Proximal-lateral lobes")
  if(!identical(chosen$figure_color,names(expected)) ||
     !all(chosen$top_celltype==unname(expected)) ||
     !all(chosen$second_celltype[3:4]==c("Fat tissue","Medial lobes"))) {
    stop("Module specificity has changed. Review the Figure 1C annotation labels.")
  }
  list(xy=xy,me=me,limits=limits,chosen=chosen)
}

plot_c <- function(x,y,a) {
  txt(x,y,"C",13,b=TRUE)
  centers <- x+c(91,264,437,177.5,350.5)
  origins <- y+c(10,10,10,168,168)
  loc <- sweep(a$xy,2,apply(a$xy,2,min),"-")
  loc <- loc*129/max(loc[,1])
  for(i in seq_len(nrow(a$chosen))) {
    m <- a$chosen[i,]
    module <- m$module
    cx <- centers[i]
    top <- origins[i]
    txt(cx,top,m$figure_color,10.3,.5)
    clrs <- ramp(c("#E6E6E6",m$hex))
    limits <- a$limits[,module]
    value <- (a$me[,module]-limits[1])/diff(limits)
    o <- order(value)
    points(cx-64.5+loc[o,1],top+14+max(loc[,2])-loc[o,2],pch=16,
           col=shade(value[o],clrs),cex=.35)
    # Signs mark the endpoints of the clipped display scale (P05, P95).
    txt(cx+79,top+55,"hME",8,.5)
    gradient_v(cx+74,top+64,3.3,21,clrs)
    txt(cx+81,top+64,"+",8,.5)
    txt(cx+81,top+85,"\u2212",8,.5)
    switch(m$figure_color,
      turquoise=txt(cx-28,top+11,"Medial lobes",8,1,"#298F88"),
      blue=txt(cx-23,top+126,"Distal-lateral lobes",8,.5,m$hex),
      brown=txt(cx+32,top+11,"Fat tissue",8,0,"#924F20"),
      yellow={
        txt(cx-28,top+11,"Medial lobes",8,1,"#BE8000")
        txt(cx-23,top+126,"Distal-lateral lobes",8,.5,"#BE8000")
      },
      green=txt(cx+24,top+138,"Proximal-lateral lobes",8,.5,"#518C20")
    )
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript --vanilla Figure1C_hME.R out_dir")
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
  here <- dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE))
  source(file.path(here, "Figure1A_hdWGCNA.R"), encoding = "UTF-8")
  render_figure1(args[1], here, target = "C")
}
