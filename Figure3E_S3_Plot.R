# Render the RT-qPCR and supplementary panels from Supplementary Files 3, 11 and 12.
read <- function(name) read.csv(file.path(src,name),check.names=FALSE,stringsAsFactors=FALSE)
suppressPackageStartupMessages(library(ggplot2))
jc <- read("JC10_samples.csv")
v <- read("ROI_vertices.csv")
sys.source(file.path(here,"FigureS3_Panels.R"),envir=environment())
g <- select_go_terms(supp,src)
# Reuse the same one-to-one join as the cross-assay tests.
e <- panel_e
test <- read("JC10_t_test.csv")
stopifnot(nrow(e)==12,!anyDuplicated(e$gene),nrow(test)==1L,nrow(jc)==6)
rna_col <- "#2C5A9E"
box_edge <- "#292B2C"
group_text <- c(NBF="NBF",BF="3hBF")

paper <- function(){
    theme_bw(base_size=8.3,base_family="Arial") +
        theme(panel.border=element_rect(linewidth=.37,colour="#333333"),
              panel.grid.minor=element_blank(),
              panel.grid.major=element_line(colour="#E6E6E6",linewidth=.25),
              axis.ticks=element_line(linewidth=.28,colour=ink),
              axis.ticks.length=grid::unit(2,"pt"),
              axis.title=element_text(size=8.3,colour=ink),
              axis.text=element_text(size=7.3,colour=ink),
              plot.background=element_rect(fill="white",colour=NA),
              legend.position="none")
}
# Viewport coordinates are measured in big points from the top left of the page.
locate <- function(gg,x,y,w,h){
    vp <- grid::viewport(x=grid::unit(x,"bigpts"),y=grid::unit(1,"npc")-grid::unit(y,"bigpts"),
                         width=grid::unit(w,"bigpts"),height=grid::unit(h,"bigpts"),
                         just=c("left","top"),clip="off")
    print(gg,vp=vp,newpage=FALSE)
}
qpcr_stars <- function(p) {
    stopifnot(all(is.finite(p)),all(p>=0 & p<=1))
    as.character(cut(p,breaks=c(-Inf,.0001,.001,.01,.05,Inf),
                     labels=c("****","***","**","*",""),right=FALSE))
}
comparison <- function(){
    z <- e[order(match(e$module,c("yellow","green")),-e$RNA_log2FC),]
    stopifnot(identical(z$module,rep(c("yellow","green"),c(6,6))))
    z$module <- factor(z$module,levels=c("yellow","green"))
    # Keep all genes equally spaced and join transcriptome estimates across modules.
    z$index <- seq_len(nrow(z))
    z$x <- z$index+.165
    z$stars <- qpcr_stars(z$RT_qPCR_raw_P)
    flags <- z[nzchar(z$stars),]
    obs <- do.call(rbind,lapply(1:3,function(i)
        data.frame(gene=z$gene,module=z$module,x=z$index-.165,val=z[[paste0("qPCR_neg_ddCt_BF_",i)]],
                   jitter=c(-.084,.084,0)[i])))
    lim <- c(-3.05,13.45)
    breaks <- seq(-2,12,by=2)
    star_y <- lim[2]-.063*diff(lim)
    stopifnot(min(obs$val,z$RNA_error_low)>lim[1],max(obs$val,z$RNA_error_high)<star_y)
    # Only small horizontal offsets separate the two assays. Both axes share zero
    # and a log2 unit. Stars are based only on raw two-sided RT-qPCR P values.
    p <- ggplot() +
        geom_hline(yintercept=0,colour="#878787",linewidth=.28,linetype="dashed") +
        geom_boxplot(data=obs,aes(x=x,y=val,group=gene,fill=module),width=.31,linewidth=.31,
                     colour=box_edge,outlier.shape=NA) +
        scale_fill_manual(values=mods) +
        geom_line(data=z,aes(x=x,y=RNA_log2FC,group=1),linewidth=.41,colour=rna_col) +
        geom_point(data=obs,aes(x=x+jitter,y=val),shape=21,size=1.05,stroke=.14,
                   colour="white",fill=box_edge) +
        geom_errorbar(data=z,aes(x=x,ymin=RNA_error_low,ymax=RNA_error_high),
                      linewidth=.36,width=.16,colour=rna_col) +
        geom_point(data=z,aes(x=x,y=RNA_log2FC),shape=21,colour="white",fill=rna_col,
                   size=1.65,stroke=.2) +
        geom_text(data=flags,aes(x=index-.165,label=stars),y=star_y,
                  colour="#EDBD00",size=4.75,fontface="bold",family="Arial",vjust=.7) +
        scale_x_continuous(breaks=z$index,labels=z$gene,limits=c(.26,max(z$index)+.63),expand=c(0,0)) +
        scale_y_continuous(breaks=breaks,expand=c(0,0),
             sec.axis=sec_axis(~.,breaks=breaks,name="Transcriptome Log2FC")) +
        coord_cartesian(ylim=lim,clip="on",expand=FALSE) +
        labs(x=NULL,y="RT-qPCR  (\u2212\u0394\u0394Ct)") +
        paper() +
        theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=7.6),
              axis.text.y.right=element_text(colour=rna_col),
              axis.title.y.right=element_text(colour=rna_col,size=8.3,margin=margin(l=3.5)),
              axis.title.y.left=element_text(margin=margin(r=3.5)),
              plot.margin=margin(11,5.165,5,5))
    # Check all quartiles as actually used by the ggplot2 box layer.
    layers <- ggplot_build(p)$data
    drawn <- layers[[2]]
    ref <- read("qPCR_boxplot_summary.csv")
    ref <- ref[match(z$gene,ref$gene),]
    stopifnot(nrow(drawn)==nrow(z), max(abs(as.matrix(drawn[c("ymin","lower","middle","upper","ymax")])-
         as.matrix(ref[c("minimum","q1","median","q3","maximum")])))<1e-7)
    stopifnot(all(drawn$fill==unname(mods[as.character(z$module)])),
              identical(as.integer(table(layers[[3]]$group)),12L),
              all(abs(diff(layers[[3]]$x)-1)<1e-8),
              all(abs(layers[[3]]$y-z$RNA_log2FC)<1e-8),
              all(abs(layers[[5]]$ymin-z$RNA_error_low)<1e-8),
              all(abs(layers[[5]]$ymax-z$RNA_error_high)<1e-8),
              identical(as.character(layers[[7]]$label),flags$stars),
              all(layers[[7]]$y < lim[2]))
    p
}
panel_gene <- function() {
    locate(comparison(),0,0,301,250)
    txt(4,9.5,"E",12,0,ink,TRUE)
}
fluor_plot <- function(){
    jc$group <- factor(jc$group,levels=c("NBF","BF"))
    jc$x <- as.numeric(jc$group)+rep(c(-.115,.115,-.115),2)
    summ <- data.frame(x=1:2,mu=c(test$NBF,test$BF),se=c(test$SEM_NBF,test$SEM_BF))
    ggplot() +
        geom_point(data=jc,aes(x=x,y=corrected_mean,fill=group),
                   shape=21,colour="white",size=2.5,stroke=.23) +
        geom_errorbar(data=summ,aes(x=x,ymin=mu-se,ymax=mu+se),width=.13,linewidth=.4) +
        geom_segment(data=summ,aes(x=x-.118,xend=x+.118,y=mu,yend=mu),linewidth=.58) +
        annotate("segment",x=c(1,1,2),xend=c(2,1,2),y=c(22900,22900,22900),
                 yend=c(22900,22100,22100),linewidth=.28) +
        annotate("text",x=1.5,y=24500,
                 label=sprintf("italic(t)*'-test,'~~italic(P) == '%.4f'",test$P),parse=TRUE,family="Arial",size=2.93) +
        scale_fill_manual(values=case) +
        scale_x_continuous(limits=c(.5,2.5),breaks=1:2,labels=unname(group_text),expand=c(0,0)) +
        scale_y_continuous(limits=c(0,26000),breaks=0:4*6000,expand=c(0,0),
                           labels=function(v)format(v,big.mark=",",trim=TRUE)) +
        labs(x=NULL,y="Background-corrected mean (a.u.)") + paper() +
        theme(axis.text.x=element_text(size=8),plot.margin=margin(2,7,3,4))
}
fluorescence <- function(){
    txt(32,226,"B",12,0,ink,TRUE)
    txt(379,226,"C",12,0,ink,TRUE)
    for(i in 1:6){
        j <- (i-1)%%3
        k <- (i-1)%/%3
        x <- 77+j*94
        y <- 221+k*94
        show_field(i,x,y,92)
        txt(x+6,y+9,as.character(j+1),7.5,0,"white")
    }
    txt(69,c(267,361),unname(group_text),8,1,case,TRUE)
    locate(fluor_plot(),388,219,180,204)
}
render("Figure3E",301,250,panel_gene)
render("Figure_S3",595,437,function(){
    go_panel(g)
    fluorescence()
})
render("ROI_review",612,591,qc)
