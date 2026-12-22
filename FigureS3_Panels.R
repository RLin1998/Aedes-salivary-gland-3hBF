ink <- "#191C21"
faint <- "#DBE0E6"
quiet <- "#46505B"
case <- c(NBF="#4768A4",BF="#BD502F")
mods <- c(yellow="#E6EA30",green="#70B62C")
txt <- function(x,y,s,sz=8,a=.5,co=ink,bold=FALSE,angle=0)
  text(x,y,s,cex=sz/10,adj=c(a,.5),col=co,font=if (bold) 2 else 1,srt=angle)
dot <- function(x,y,r,fill,fg=NA,lwd=.6)
  symbols(x,y,circles=r,inches=FALSE,bg=fill,fg=fg,add=TRUE,lwd=lwd)
render <- function(stem,w,h,draw) {
  for(ext in if (stem=="Figure_S3") c("pdf","png") else "pdf") {
    file <- file.path(stage,paste0(stem,".",ext))
    if (ext=="pdf") cairo_pdf(file,w/72,h/72,pointsize=10,family="Arial",bg="white")
    else ragg::agg_png(file,width=w/72,height=h/72,units="in",res=450,pointsize=10,background="white")
    tryCatch({
      par(mar=rep(0,4),xaxs="i",yaxs="i",family="Arial",fg=ink)
      plot.new()
      plot.window(c(0,w),c(h,0),asp=1)
      draw()
    },finally=dev.off())
  }
}
images <- lapply(jc$sample,function(x) png::readPNG(file.path(src,"Display",paste0(x,".png"))))
key <- read("image_key.csv")
key <- key[match(jc$sample,key$sample),]
stopifnot(identical(key$sample,jc$sample), all(key$size_x==key$size_y), all(key$pixel_um>0))
stopifnot(all(v$sample %in% jc$sample),all(v$file==jc$file[match(v$sample,jc$sample)]))
show_field <- function(i,x,y,s,review=FALSE){
  a <- images[[i]]
  if (review) a <- pmin(a*65535/22000,1)
  # Identical linear scale across all individuals in each display.
  lut <- if(review) gray(0:255/255) else rgb(0:255/255*.62,0:255/255,0:255/255*.78)
  rasterImage(as.raster(matrix(lut[1+round(a*255)],nrow(a))),x,y+s,x+s,y,interpolate=TRUE)
  if (review) {
    u <- v[v$sample==jc$sample[i],]
    for(k in c("T1","T2","B1","B2","B3")){
      p <- u[u$roi==k,]
      xx <- x+s*p$x/2304
      yy <- y+s*p$y/2304
      if(startsWith(k,"T")) {
        polygon(xx,yy,border="#000000AA",lwd=1.7)
        polygon(xx,yy,border="#3AE2EF",lwd=1.05)
      } else {
        rect(xx,yy,xx+s*160/2304,yy+s*160/2304,border="#FFBB44",lwd=1.05)
      }
    }
  }
  # Scale the physical length to the displayed width of this full field.
  bar_width <- s*200/(key$size_x[i]*key$pixel_um[i])
  cx <- x+s-if(review) (6+bar_width/2) else 15.4
  cy <- y+s-5.8
  segments(cx-bar_width/2,cy,cx+bar_width/2,cy,col="white",lwd=2.15,lend=1)
  if (!review) txt(cx,cy-6,"200 \u00b5m",6.2,.5,"white")
}
qc <- function(){
  txt(18,19,"JC-10 green fluorescence",14,0,ink,TRUE)
  txt(18,35,"ROI review across six salivary gland fields",9,0,quiet)
  rect(373,16,384,27,col="#283D45",border="#09BACA",lwd=1.4)
  txt(390,21.5,"Tissue",8,0)
  rect(440,16,451,27,col="#283D45",border="#FFB039",lwd=1.4)
  txt(457,21.5,"Background",8,0)
  for (i in 1:6){
    x <- 18+((i-1)%%3)*196
    y <- 65+floor((i-1)/3)*250
    txt(x,y-10,jc$file[i],9,0,ink,TRUE)
    txt(x+184,y-10,group_text[jc$group[i]],8,1,case[jc$group[i]],TRUE)
    show_field(i,x,y,184,TRUE)
    txt(x,y+195,sprintf("Area %.1f%%     Saturated %.3f%%",jc$field_percent[i],jc$pct_65535[i]),7.7,0,quiet)
    txt(x,y+207,sprintf("Corrected mean   %s a.u.",format(round(jc$corrected_mean[i]),big.mark=",")),8,0)
  }
  segments(18,539,594,539,col=faint)
  txt(18,552,"Each field contains two candidate tissue outlines and three background squares. Scale bars represent 200 \u00b5m.",8,0)
  txt(18,565,"All panels use a common 0 to 22,000 display range for contour review. Measurements use the original 16-bit values.",8,0)
  txt(18,578,"Area is the percentage of the field covered by the two outlines. Saturation is the percentage of ROI pixels at 65,535.",8,0)
}
go_panel <- function(g) {
  stopifnot(nrow(g)<=10)
  txt(32,17,"A",12,0,ink,TRUE)
  dot(56,17,3.8,mods["green"],"#515843",.4)
  txt(65,17,"Green module GO-GSEA",10,0)
  txt(292,17,"Transcriptome",9)
  txt(469,17,"Proteome",9)
  txt(51,34,"Aspect",7.25)
  txt(71,34,"Gene Ontology term",7.8,0)
  txt(c(292,469),34,"NES",7.8)
  txt(c(374,551),34,expression("BH adj. "*italic(P)),7.4)
  yy <- 50+(seq_len(nrow(g))-1)*14.1
  end <- max(yy)+7
  segments(39,43,566,43,col="#98A5B2",lwd=.72)
  segments(39,end,566,end,col="#98A5B2",lwd=.72)
  segments(68,yy[-1]-7.05,566,yy[-1]-7.05,col="#E2E7EC",lwd=.61)
  for (a in unique(g$aspect)) {
     wh <- which(g$aspect==a)
     if (min(wh)>1) segments(39,yy[min(wh)]-7.05,566,yy[min(wh)]-7.05,col="#A0ACB5",lwd=.88)
     txt(51,mean(yy[wh]),a,8,.5,quiet,TRUE)
  }
  for(i in seq_len(nrow(g))) {
    # Fit long official GO names without abbreviating them.
    pt <- min(7.7,7.7*160/strwidth(g$term[i],cex=.77))
    txt(71,yy[i],g$term[i],pt,0)
  }
  for (k in 1:2) {
    xz <- c(292,469)[k]
    fx <- function(v) xz+v*22.6
    score <- if(k==1)g$RNA_NES else g$protein_NES
    fdr <- if(k==1)g$RNA_BH_within_assay else g$protein_BH_within_assay
    stopifnot(all(is.finite(score)),max(abs(score))<2.5)
    ticks <- -2:2
    segments(fx(ticks),43,fx(ticks),end,col=ifelse(ticks==0,"#8694A1","#E5EAF0"),
             lwd=ifelse(ticks==0,1,.6))
    txt(fx(ticks),end+8,ticks,7,.5,quiet)
    for(i in seq_along(yy)) {
      v <- score[i]
      col <- if(v>0)case["BF"] else case["NBF"]
      segments(xz,yy[i],fx(v),yy[i],col=col,lwd=1.25,lend=1)
      dot(fx(v),yy[i],2.8,col,col,1.1)
      txt(xz+82,yy[i],sprintf("%.3f",fdr[i]),7.45,.5,ink,fdr[i]<.05)
    }
  }
}

# For display only. Choose up to three BP, one CC and one MF term per assay.
# Reduce near-duplicate labels by Jaccard overlap of green membership within aspect.
select_go_terms <- function(supp,src) {
  res <- read.csv(file.path(supp,"Supplementary_File_12_green_GO_GSEA.csv"),stringsAsFactors=FALSE)
  tg <- read.csv(file.path(src,"GO_green_term_gene.csv"),stringsAsFactors=FALSE)
  sets <- split(tg$gene,tg$GO_ID)
  similarity <- function(t1,t2) {
    x <- sets[[t1]]
    y <- sets[[t2]]
    length(intersect(x,y))/length(union(x,y))
  }
  pick <- function(assay,ont,n) {
    sub <- res[res$assay==assay & res$aspect==ont,]
    ids <- sub$GO_ID[order(sub$raw_P,sub$GO_ID,method="radix")]
    chosen <- character()
    for(id in ids) {
      if(all(vapply(chosen,similarity,numeric(1),t2=id)<0.7)) chosen <- c(chosen,id)
      if(length(chosen)>=n) break
    }
    chosen
  }
  order_ids <- character()
  for(z in c("BP","CC","MF")) for(a in c("RNA-seq","Protein"))
      order_ids <- unique(c(order_ids,pick(a,z,if(z=="BP") 3 else 1)))
  table <- res[match(order_ids,res$GO_ID),c("aspect","GO_ID","term")]
  for(a in c("RNA-seq","Protein")) {
    t <- res[res$assay==a,]
    z <- t[match(order_ids,t$GO_ID),c("set_size","NES","raw_P","BH_within_assay")]
    names(z) <- paste(if (a=="RNA-seq") "RNA" else "protein",names(z),sep="_")
    rownames(z) <- NULL
    table <- cbind(table,z)
  }
  rownames(table) <- NULL
  write.csv(table,file.path(src,"S3A_selected_GO.csv"),row.names=FALSE,na="")
  table
}
