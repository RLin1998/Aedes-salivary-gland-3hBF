# Within-green GO enrichment, run by Build_Figure3.R. Use --refresh-go to remap the GAF.
df <- function(name) file.path(src,name)
out <- function(dat,name) write.csv(dat,df(name),row.names=FALSE,na="")
ranks <- read.csv(df("green_ranks.csv"),stringsAsFactors=FALSE)
stopifnot(nrow(ranks)==1181,!anyDuplicated(ranks$gene))
basis <- "GO_green_term_gene.csv"
if (!file.exists(df(basis)) || refresh_go) {
    suppressPackageStartupMessages(library(GO.db))
    source <- GO.db::GO_dbInfo()
    gaf <- read.delim(gzfile(file.path(project,"Data","VectorBase-68_AaegyptiLVP_AGWG_GO.gaf.gz")),
        header=FALSE,comment.char="!",quote="",fill=TRUE,stringsAsFactors=FALSE)
    stopifnot(ncol(gaf)==17L,nrow(gaf)==117892)
    allowed <- gaf$V2 %in% ranks$gene & !grepl("(^|[|])NOT([|]|$)",gaf$V4) &
        gaf$V7!="ND" & gaf$V9 %in% c("P","C","F")
    pairs <- unique(data.frame(gene=gaf$V2[allowed],ID=gaf$V5[allowed],
                               aspect=unname(c(P="BP",F="MF",C="CC")[gaf$V9[allowed]])))
    all_terms <- as.list(GOTERM)
    roots <- c("GO:0008150","GO:0005575","GO:0003674")
    edges <- c(as.list(GOBPPARENTS),as.list(GOCCPARENTS),as.list(GOMFPARENTS))
    # Crosswalk exact synonym IDs in the installed ontology. Record unmapped terms.
    alt <- unlist(lapply(all_terms,function(a) {
        aliases <- a@Secondary
        if(length(aliases)) setNames(rep(a@GOID,length(aliases)),aliases) else NULL
    }) |> unname())
    pairs$mapped <- ifelse(pairs$ID %in% names(all_terms),pairs$ID,unname(alt[pairs$ID]))
    out(pairs,"GO_green_direct.csv")
    print(table(pairs$aspect, !is.na(pairs$mapped)))
    pairs <- pairs[!is.na(pairs$mapped) & !pairs$mapped %in% roots,]
    memo <- new.env(parent=emptyenv())
    inherits_go <- function(key) {
        if(key %in% roots || !key %in% names(all_terms)) return(character())
        if(!is.null(memo[[key]])) return(memo[[key]])
        x <- edges[[key]]
        parent <- unname(x[names(x) %in% c("isa","part of")])
        memo[[key]] <- unique(c(key,unlist(lapply(parent,inherits_go),use.names=FALSE)))
        memo[[key]]
    }
    sets <- split(pairs$gene,pairs$mapped)
    tg <- unique(do.call(rbind,lapply(names(sets),function(id)
        expand.grid(GO_ID=inherits_go(id),gene=sets[[id]],stringsAsFactors=FALSE))))
    terms <- all_terms[unique(tg$GO_ID)]
    tg$term <- unname(vapply(terms,function(a) a@Term,character(1))[tg$GO_ID])
    tg$aspect <- unname(vapply(terms,function(a) a@Ontology,character(1))[tg$GO_ID])
    tg <- tg[order(tg$GO_ID,tg$gene,method="radix"),]
    out(tg,basis)
    out(source,"GO_metadata.csv")
}
tg <- read.csv(df(basis),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(tg[c("GO_ID","gene")]),all(tg$gene %in% ranks$gene))
set_list <- split(tg$gene,tg$GO_ID)
# Keep a record of untested terms. A missing result is not a nonsignificant test.
terms <- tg[match(names(set_list),tg$GO_ID),c("GO_ID","term","aspect")]
for (col in c("RNA_Wald","protein_t")) {
    pool <- ranks$gene[is.finite(ranks[[col]])]
    size <- vapply(set_list,function(x) sum(x %in% pool),integer(1))
    terms[[paste0(col,"_n")]] <- size
    terms[[paste0(col,"_status")]] <- ifelse(size<10,"Under 10",ifelse(size>500,"Over 500","Tested"))
}
out(terms,"GO_set_eligibility.csv")
run_one <- function(nm,col,seed) {
    keep <- is.finite(ranks[[col]])
    score <- setNames(ranks[[col]][keep],ranks$gene[keep])
    score <- sort(score[order(names(score),method="radix")],decreasing=TRUE,method="radix")
    # All genes with a Figure 2 score stay in the ranking, including unannotated genes.
    stopifnot(!anyDuplicated(names(score)),!anyDuplicated(score))
    set.seed(seed)
    res <- as.data.frame(fgsea::fgseaMultilevel(pathways=set_list,stats=score,
        minSize=10,maxSize=500,eps=1e-10,sampleSize=201,nPermSimple=20000,
        scoreType="std",gseaParam=1,BPPARAM=BiocParallel::SerialParam()))
    stopifnot(nrow(res)>0L,all(is.finite(res$pval)),all(is.finite(res$NES)),
              all(abs(res$padj-p.adjust(res$pval,"BH"))<1e-10))
    meta <- tg[match(res$pathway,tg$GO_ID),]
    cat(nm, length(score),"ranked /",sum(names(score) %in% tg$gene),"with GO /",
        nrow(res),"tests /",sum(res$padj<.05),"BH<0.05\n")
    data.frame(assay=nm,GO_ID=res$pathway,aspect=meta$aspect,term=meta$term,
        n_ranked=length(score),n_GO_in_rank=sum(names(score) %in% tg$gene),
        set_size=res$size,ES=res$ES,NES=res$NES,raw_P=res$pval,
        BH_within_assay=res$padj,log2err=res$log2err,
        leading_edge_n=lengths(res$leadingEdge),
        leading_edge=vapply(res$leadingEdge,paste,character(1),collapse="/"))
}
res <- rbind(run_one("RNA-seq","RNA_Wald",42),run_one("Protein","protein_t",43))
res$BH_both_assays <- p.adjust(res$raw_P,"BH")
stopifnot(setequal(res$GO_ID[res$assay=="RNA-seq"],terms$GO_ID[terms$RNA_Wald_status=="Tested"]),
          setequal(res$GO_ID[res$assay=="Protein"],terms$GO_ID[terms$protein_t_status=="Tested"]))
res <- res[order(res$assay,res$BH_within_assay,res$raw_P,res$GO_ID,method="radix"),]
write.csv(res,file.path(supp,"Supplementary_File_12_green_GO_GSEA.csv"),row.names=FALSE,na="")
for(a in unique(res$assay)){
   print(head(res[res$assay==a,c("assay","aspect","GO_ID","term","set_size","NES","raw_P","BH_within_assay")],12),row.names=FALSE,digits=3)
}
writeLines(capture.output(sessionInfo()),df("GSEA_session.txt"))
