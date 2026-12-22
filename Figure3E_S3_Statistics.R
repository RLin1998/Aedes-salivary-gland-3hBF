# RT-qPCR and fluorescence analyses, run by Build_Figure3.R.
read <- function(x) read.csv(file.path(src,x), check.names=FALSE, stringsAsFactors=FALSE)
write <- function(x,f) write.csv(x,file.path(src,f),row.names=FALSE,na="")
w <- read("qPCR_wells.csv")
om <- read("omics_selection.csv")
om$OXPHOS <- as.logical(om$OXPHOS)
stopifnot(!anyNA(om$OXPHOS))
stopifnot(nrow(w)==72,all(table(w$gene,w$group)==3),!anyDuplicated(w[c("gene","group","replicate")]))
# The workbook and qPCR_wells.csv remain unchanged. Only this sample's four
# target wells are assigned the run limit in the analysis, not its RPS17 wells.
at_limit <- w$gene=="AAEL007090" & w$group=="NBF" & w$replicate==3
y_raw <- as.matrix(w[paste0("target",1:4)])
stopifnot(nrow(om)==12, sum(at_limit)==1, w$target_row[at_limit]==68,
          all(abs(y_raw[at_limit,]-c(41.40,40.00,42.65,40.17))<1e-6),
          all(y_raw[!at_limit,]<=40))
y <- y_raw
y[at_limit,] <- 40
r <- as.matrix(w[paste0("ref",1:4)])
y[y==0] <- NA
stopifnot(all(rowSums(!is.na(y))>=3),all(r>0))
q <- w[1:5]
q$limit_assigned <- at_limit
q$n_wells_used <- rowSums(!is.na(y))
q$original_over_40 <- rowSums(y_raw>40)
q$original_at_40 <- rowSums(y_raw==40)
q$Ct_target <- rowMeans(y,na.rm=TRUE)
q$SD_target <- apply(y,1,sd,na.rm=TRUE)
q$SD_target[at_limit] <- NA_real_  # A fixed assignment estimates no technical SD.
q$Ct_ref <- rowMeans(r)
q$SD_ref <- apply(r,1,sd)
q$Ct_over_40 <- rowSums(y>40,na.rm=TRUE)
q$Ct_at_least_40 <- rowSums(y>=40,na.rm=TRUE)
q$dCt <- q$Ct_target-q$Ct_ref
q$ddCt <- q$dCt-ave(ifelse(q$group=="NBF",q$dCt,NA),q$gene,FUN=function(x) mean(x,na.rm=TRUE))
q$relative_expression <- 2^(-q$ddCt)
q$log2_relative_expression <- -q$ddCt
q$median_dCt <- apply(y,1,median,na.rm=TRUE)-apply(r,1,median)
write(q,"qPCR_samples.csv")
write(data.frame(gene=w$gene[at_limit],group=w$group[at_limit],replicate=w$replicate[at_limit],
                 row=w$target_row[at_limit],well=colnames(y_raw),original_Ct=as.numeric(y_raw[at_limit,]),
                 analysis_Ct=as.numeric(y[at_limit,]),reason="40-cycle limit assignment"),
      "Ct_limit_assignment.csv")
ref <- unique(q[c("RPS17_row","group","replicate","Ct_ref","SD_ref")])
write(ref,"RPS17.csv")
stats <- do.call(rbind,lapply(om$gene,function(id){
  a <- q[q$gene==id,]
  b <- a$group=="BF"
  est <- mean(a$dCt[!b])-mean(a$dCt[b])
  test <- t.test(a$dCt[!b],a$dCt[b],paired=FALSE,var.equal=TRUE)
  welch <- t.test(a$dCt[!b],a$dCt[b],paired=FALSE,var.equal=FALSE)
  data.frame(gene=id,log2FC=est,FC=2^est,lower95=test$conf.int[1],upper95=test$conf.int[2],
    p=test$p.value,Welch_p=welch$p.value,median_wells_log2FC=mean(a$median_dCt[!b])-mean(a$median_dCt[b]),
    max_technical_sd=max(a$SD_target,na.rm=TRUE),undetected_wells=sum(4-a$n_wells_used),
    above_40=sum(a$Ct_over_40),raw_above_40=sum(a$original_over_40),
    review_Ct_limit=any(a$limit_assigned))
}))
stats$BH <- p.adjust(stats$p,"BH")
stats$Welch_BH <- p.adjust(stats$Welch_p,"BH")
stopifnot(identical(stats$gene[stats$review_Ct_limit],"AAEL007090"),
          sum(stats$above_40)==0L,sum(stats$raw_above_40)==3L,nrow(stats)==12)
stats <- cbind(om,stats[-1])
stopifnot(all(stats$RNA_SE>0),all(abs(stats$RNA_log2FC/stats$RNA_SE-stats$RNA_Wald)<1e-7),
          max(abs(log(2*pnorm(-abs(stats$RNA_Wald)))-log(stats$RNA_raw_P)))<1e-6)
stats$RNA_lower95 <- stats$RNA_log2FC - qnorm(.975)*stats$RNA_SE
stats$RNA_upper95 <- stats$RNA_log2FC + qnorm(.975)*stats$RNA_SE
stats$panel <- "3E"
stats <- stats[order(match(stats$module,c("yellow","green")),-stats$RNA_log2FC),]
stopifnot(identical(stats$module,rep(c("yellow","green"),c(6,6))),all(is.finite(stats$p)))
write(stats,"qPCR_effects.csv")
# Each BF observation is referenced to the mean control delta Ct for its gene.
# Keep the full contrast (both arms) for inference. No samples are paired by number.
bf <- q[q$group=="BF",c("gene","replicate","dCt","log2_relative_expression")]
bf$NBF_mean_dCt <- unname(tapply(q$dCt[q$group=="NBF"],q$gene[q$group=="NBF"],mean)[bf$gene])
bf$panel <- stats$panel[match(bf$gene,stats$gene)]
bf <- bf[order(match(bf$gene,stats$gene),bf$replicate),]
stopifnot(nrow(bf)==36,all(table(bf$gene)==3),
          max(abs(bf$log2_relative_expression-(bf$NBF_mean_dCt-bf$dCt)))<1e-9)
write(bf,"qPCR_boxplot_samples.csv")
boxes <- do.call(rbind,lapply(stats$gene,function(id){
  obs <- bf$log2_relative_expression[bf$gene==id]
  qu <- quantile(obs,c(0,.25,.5,.75,1),names=FALSE,type=7)
  stopifnot(abs(mean(obs)-stats$log2FC[stats$gene==id])<1e-9)
  data.frame(gene=id,minimum=qu[1],q1=qu[2],median=qu[3],q3=qu[4],maximum=qu[5])
}))
write(boxes,"qPCR_boxplot_summary.csv")
# Supplementary File 11 is restricted to RT-qPCR. See Files 3 and 6 for RNA.
export <- with(stats,data.frame(gene,module,
    RT_qPCR_log2FC=log2FC,RT_qPCR_FC=FC,RT_qPCR_lower95=lower95,RT_qPCR_upper95=upper95,
    RT_qPCR_raw_P=p,RT_qPCR_BH_12=BH))
for (group in c("NBF","BF")) {
    g <- q[q$group==group,]
    export[[paste0("mean_dCt_",group)]] <- unname(tapply(g$dCt,g$gene,mean)[export$gene])
}
for (group in c("NBF","BF")) for (j in 1:3) {
    x <- q[q$group==group & q$replicate==j,]
    export[[paste("qPCR_neg_ddCt",group,j,sep="_")]] <-
        x$log2_relative_expression[match(export$gene,x$gene)]
}
export$max_technical_SD_Ct <- stats$max_technical_sd
export$undetected_wells <- stats$undetected_wells
export$RT_qPCR_Ct_note <- ifelse(stats$review_Ct_limit,
    "NBF 3 target wells assigned Ct 40 (run limit). Original Ct values were 41.40 / 40.00 / 42.65 / 40.17. Exploratory estimate.","")
stopifnot(nrow(export)==12L,!anyDuplicated(export$gene),
          max(abs(export$mean_dCt_NBF-export$mean_dCt_BF-export$RT_qPCR_log2FC))<1e-9,
          max(abs(rowMeans(export[paste0("qPCR_neg_ddCt_BF_",1:3)])-export$RT_qPCR_log2FC))<1e-9,
          !anyNA(export),!any(grepl("^RNA_",names(export))))
write.csv(export,file.path(supp,"Supplementary_File_11_RT_qPCR.csv"),row.names=FALSE)
print(stats[c("gene","module","log2FC","FC","p","BH","max_technical_sd","review_Ct_limit")],digits=4)
meas <- read("ImageJ_measurements.csv")
keys <- read("image_key.csv")
stopifnot(nrow(meas)==48, nrow(keys)==6,!anyDuplicated(meas[c("sample","roi")]))
jc <- do.call(rbind,lapply(seq_len(nrow(keys)),function(i) {
  z <- meas[meas$sample==keys$sample[i],]
  stopifnot(all(z$file==keys$file[i]))
  tissue <- z[z$roi %in% c("T1","T2"),]
  inner <- z[z$roi %in% c("T1_inner8","T2_inner8"),]
  bg <- z[z$roi %in% c("B1","B2","B3"),]
  field <- z[z$roi=="field",]
  stopifnot(nrow(tissue)==2,nrow(bg)==3,nrow(field)==1,nrow(inner)==2,all(bg$pixels==25600))
  rawmean <- function(x) weighted.mean(x$mean_raw,x$pixels)
  n <- sum(tissue$pixels)
  data.frame(sample=keys$sample[i],group=keys$group[i],file=keys$file[i],
             area_px=n,area_um2=n*keys$pixel_um[i]^2,field_percent=100*n/field$pixels,
             field_mean=field$mean_raw,background=rawmean(bg),roi_mean=rawmean(tissue),
             corrected_mean=rawmean(tissue)-rawmean(bg),inner8_corrected=rawmean(inner)-rawmean(bg),
             equal_roi_corrected=mean(tissue$mean_raw)-rawmean(bg),
             pct_65535=100*sum(tissue$at_65535)/n,pct_65000=100*sum(tissue$at_or_above_65000)/n)
}))
write(jc,"JC10_samples.csv")
# Use one measurement per animal and the two-sided independent Student test.
b <- jc$corrected_mean[jc$group=="BF"]
a <- jc$corrected_mean[jc$group=="NBF"]
stopifnot(length(b)==3,length(a)==3)
fit <- t.test(b,a,paired=FALSE,var.equal=TRUE,alternative="two.sided")
write(data.frame(test="Two-sided unpaired Student t",n_NBF=length(a),n_BF=length(b),
                 NBF=mean(a),BF=mean(b),SEM_NBF=sd(a)/sqrt(length(a)),SEM_BF=sd(b)/sqrt(length(b)),
                 BF_minus_NBF=mean(b)-mean(a),BF_over_NBF=mean(b)/mean(a),
                 t=unname(fit$statistic),df=unname(fit$parameter),P=fit$p.value,
                 lower95=fit$conf.int[1],upper95=fit$conf.int[2]),"JC10_t_test.csv")
