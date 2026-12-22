#!/usr/bin/env Rscript
# Rscript --vanilla Figure3E_Correlation.R
# The unit is a gene. Only one contrast estimate per gene and assay is used.
# Match by AAEL ID while preserving the RT-qPCR table order.
read_figure3e <- function(project,supp,src) {
  z <- read.csv(file.path(supp,"Supplementary_File_11_RT_qPCR.csv"),
                check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(nrow(z)==12L,!anyDuplicated(z$gene),sum(z$gene=="AAEL007090")==1L,
            all(is.finite(z$RT_qPCR_log2FC)),!any(grepl("^RNA_",names(z))))
  qmean <- rowMeans(z[paste0("qPCR_neg_ddCt_BF_",1:3)])
  # Allow for rounding of the exported replicate values in Supplementary File 11.
  stopifnot(max(abs(qmean-z$RT_qPCR_log2FC))<1e-8)
  sf3 <- file.path(project,"MainFigure2","Supplementary","Supplementary_File_3_RNA.csv")
  if (file.exists(sf3)) {
    a <- read.csv(sf3,stringsAsFactors=FALSE)
    ref <- data.frame(gene=a$gene,module=a$figure_color,RNA_log2FC=a$log2FoldChange,RNA_SE=a$lfcSE)
  } else {
    if (dir.exists(file.path(project,"MainFigure2"))) stop("Missing Supplementary File 3: ",sf3)
    message("Using archived DESeq2 estimates in the standalone Figure 3 release.")
    ref <- read.csv(file.path(src,"omics_selection.csv"),stringsAsFactors=FALSE)
  }
  ix <- match(z$gene,ref$gene)
  stopifnot(!anyNA(ix),!anyDuplicated(ref$gene),all(z$module==ref$module[ix]))
  z$RNA_log2FC <- ref$RNA_log2FC[ix]
  z$RNA_SE <- ref$RNA_SE[ix]
  stopifnot(all(is.finite(z$RNA_log2FC)),all(is.finite(z$RNA_SE)),all(z$RNA_SE>0))
  z$RNA_error_low <- z$RNA_log2FC-z$RNA_SE
  z$RNA_error_high <- z$RNA_log2FC+z$RNA_SE
  z
}

# Exact paired-identifier permutation test. Hold one vector fixed, reassign
# the second to the genes, and include both tails and ties, |T| >= |Tobs|.
# The denominator of both CCC and rank correlation is constant over permutations.
# Split the dot product into two halves, enumerate assignments to the first
# half, and count qualifying sums with sorted partial products for the second.
permutation_index <- function(n) {
  if (n==1L) return(matrix(1L,1L,1L))
  sub <- permutation_index(n-1L)
  do.call(rbind,lapply(seq_len(n),function(i) {
    rest <- seq_len(n)[-i]
    cbind(i,matrix(rest[sub],nrow=nrow(sub)))
  }))
}
permutation_tail <- function(x,y) {
  n <- length(x)
  a <- n %/% 2L
  left <- seq_len(a)
  right <- (a+1L):n
  ip <- permutation_index(a)
  jp <- permutation_index(n-a)
  x <- x-mean(x)
  y <- y-mean(y)
  target <- abs(sum(x*y))
  tol <- 128*.Machine$double.eps*max(1,sqrt(sum(x*x)*sum(y*y)))
  total <- choose(n,a)*nrow(ip)*nrow(jp)
  stopifnot(abs(total-factorial(n))<.001)
  if(target<=tol) return(c(tail=total,total=total,P=1))
  partial <- function(values,order,weights)
    drop(matrix(values[order],nrow=nrow(order)) %*% weights)
  count <- 0
  partitions <- combn(n,a)
  for (k in seq_len(ncol(partitions))) {
    pick <- partitions[,k]
    one <- partial(y[pick],ip,x[left])
    two <- sort(partial(y[-pick],jp,x[right]),method="quick")
    low <- findInterval(-target+tol-one,two)
    high <- length(two)-findInterval(target-tol-one,two,left.open=TRUE)
    count <- count+sum(low+high)
  }
  c(tail=count,total=total,P=count/total)
}
evaluate <- function(d,selection) {
  x <- d$RT_qPCR_log2FC
  y <- d$RNA_log2FC
  pearson <- cor.test(x,y,method="pearson",alternative="two.sided")
  rho <- cor(x,y,method="spearman")
  ranks <- permutation_tail(rank(x),rank(y))
  # Lin's concordance correlation coefficient, with empirical moments (1/n).
  # Its permutation null is random pairing, not equality or practical equivalence.
  dx <- x-mean(x)
  dy <- y-mean(y)
  ccc <- 2*mean(dx*dy)/(mean(dx^2)+mean(dy^2)+(mean(x)-mean(y))^2)
  pairs <- permutation_tail(x,y)
  data.frame(selection=selection,n_genes=nrow(d),
     same_direction=sum(sign(x)==sign(y)),both_positive=sum(x>0 & y>0),
     Pearson_r=unname(pearson$estimate),Pearson_P_2s=pearson$p.value,
     Pearson_CI95_low=pearson$conf.int[1],Pearson_CI95_high=pearson$conf.int[2],
     Spearman_rho=rho,Spearman_P_exact_2s=unname(ranks["P"]),
     Lin_CCC=ccc,Lin_CCC_P_exact_2s=unname(pairs["P"]),
     Spearman_extreme=unname(ranks["tail"]),Lin_CCC_extreme=unname(pairs["tail"]),
     permutations=unname(pairs["total"]))
}
write_figure3e_correlations <- function(z,src) {
  result <- rbind(evaluate(z,"All 12 genes in Figure 3E"),
                  evaluate(z[z$gene!="AAEL007090",],"Sensitivity excluding AAEL007090"))
  write.csv(result,file.path(src,"Figure_3E_correlation.csv"),row.names=FALSE)
  print(result,digits=8,row.names=FALSE)
}

if (sys.nframe()==0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
  project <- dirname(normalizePath(script, mustWork = TRUE))
  supp <- file.path(project,"MainFigure3","Supplementary")
  src <- file.path(supp,"Figure_3_source_data")
  write_figure3e_correlations(read_figure3e(project,supp,src),src)
}
