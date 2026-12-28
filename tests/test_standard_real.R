# Integration: real DESeq2 fits on synthetic data. Run from the skill root.
source("scripts/standard_checks.R",encoding="UTF-8")
source("scripts/standard.R",encoding="UTF-8")
source("tests/standard_fixture.R",encoding="UTF-8")
options(warn=1)
suppressPackageStartupMessages(library(DESeq2))
root <- tempfile("actual_")
f <- make_fixture(root)
cat("REAL R + DESeq2 | SYNTHETIC INPUT ONLY\n",R.version.string," | DESeq2 ",as.character(getNamespaceVersion("DESeq2")),"\n")
tab <- function(dir,n) read.delim(file.path(dir,paste0(n,".tsv")),check.names=FALSE)
eq <- function(a,b,tol=1e-8) {
  stopifnot(identical(dim(a),dim(b)),length(a)==length(b),identical(is.na(unname(a)),is.na(unname(b))))
  i <- !is.na(a)
  stopifnot(all(abs(a[i]-b[i])<=tol+1e-6*abs(b[i])))
}
fit <- function(key,meta=f$m,plan=f$p) {
  write.table(meta,file.path(root,"m.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
  jsonlite::write_json(plan,file.path(root,"p.json"),auto_unbox=TRUE)
  out <- file.path(root,key)
  run_standard(file.path(root,"counts.tsv"),file.path(root,"m.tsv"),file.path(root,"p.json"),
               out,file.path(root,"assignment.tsv"))
  z <- jsonlite::read_json(file.path(out,"analysis_parameters.json"))
  stopifnot(z$status=="completed",file.info(file.path(out,"sample_qc.pdf"))$size>1000,
            nrow(tab(out,"excluded_samples"))==0)
  cat("PASS real fit",key,z$formula,z$actual_fit_type,"\n")
  out
}
base <- fit("batch",f$m[12:1,])
m <- f$m
rownames(m) <- m$sample_id
m$batch <- factor(m$batch)
m$condition <- factor(m$condition,levels=c("control","treated"))
y <- as.matrix(f$d[,-1])
rownames(y) <- f$d$gene_id
keep <- apply(y,1,function(z) sum(z>=10)>=2)
stopifnot(sum(keep)==1198,keep[1198],!any(keep[1199:1200]))
# Independent reference call: coefficient instead of wrapper contrast.
dds <- DESeqDataSetFromMatrix(y[keep,],m,~batch+condition)
dds <- DESeq(dds,minReplicatesForReplace=Inf,quiet=TRUE)
ref <- results(dds,name="condition_treated_vs_control",alpha=0.05)
de <- tab(base,"differential_expression")
stopifnot(identical(de$gene_id,rownames(y)),all(de$status[!keep]=="low_count"),
  all(is.na(de$padj[!keep])),identical(tab(base,"validated_metadata")$sample_id,colnames(y)))
for (key in c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")) {
  a <- de[[key]][keep]
  b <- ref[[key]]
  eq(a,b)
  if (key %in% c("pvalue","padj")) {
    stopifnot(identical(a==0,b==0))
    ok <- which(b>0)
    stopifnot(max(abs(log10(a[ok])-log10(b[ok])))<1e-5)
  }
}
ok <- !is.na(ref$padj)
eq(de$padj[keep][ok],p.adjust(ref$pvalue[ok],"BH"))
selected <- rownames(ref)[which(ref$padj<0.05 & abs(ref$log2FoldChange)>=1)]
stopifnot(identical(tab(base,"significant_genes")$gene_id,selected),
          median(de$log2FoldChange[1:60])>2,median(de$log2FoldChange[61:120])< -2)
shr <- lfcShrink(dds,coef="condition_treated_vs_control",type="normal",quiet=TRUE)
eq(de$shrunken_log2FC[keep],shr$log2FoldChange)
eq(de$shrunken_SE[keep],shr$lfcSE)
cat("PASS native reference, BH, significant ids, filtering and optional shrinkage\n")
mat <- function(n) as.matrix(tab(base,n)[,-1])
eq(tab(base,"library_summary")$library_size,colSums(y))
eq(tab(base,"size_factors")$size_factor,sizeFactors(dds))
eq(mat("normalized_counts"),counts(dds,normalized=TRUE))
v <- assay(varianceStabilizingTransformation(dds,blind=FALSE))
eq(mat("vst"),v)
eq(mat("sample_correlation"),cor(v))
eq(tab(base,"clustering")$height,hclust(dist(t(v)))$height)
ix <- order(apply(v,1,var),decreasing=TRUE)[1:500]
eq(as.numeric(dist(mat("pca"))),as.numeric(dist(t(v[ix,]))))
eq(tab(base,"pca_variance")$percent,100*prcomp(t(v[ix,]))$sdev^2/sum(apply(v[ix,],1,var)))
eq(mat("design_matrix"),model.matrix(~batch+condition,m))
cat("PASS normalization, library sizes, VST, PCA distances and variance, correlation, clustering and batch matrix\n")
p <- f$p
p$shrink <- "none"
sorted <- fit("sorted_no_shrink",plan=p)
stopifnot(!"shrunken_log2FC" %in% names(tab(sorted,"differential_expression")))
for (k in c("log2FoldChange","padj")) eq(de[[k]],tab(sorted,"differential_expression")[[k]])
p$control <- "treated"
p$treatment <- "control"
revfit <- fit("reversed",plan=p)
revde <- tab(revfit,"differential_expression")
eq(de$log2FoldChange,-revde$log2FoldChange,tol=1e-5)
eq(de$padj,revde$padj,tol=1e-5)
stopifnot(setequal(de$gene_id[de$direction=="up"],revde$gene_id[revde$direction=="down"]),
          setequal(de$gene_id[de$direction=="down"],revde$gene_id[revde$direction=="up"]))
cat("PASS order invariance and reversal; max abs LFC sum",max(abs(de$log2FoldChange+revde$log2FoldChange),na.rm=TRUE),"\n")
p <- f$p
p$design <- "independent"
m <- f$m
m$batch <- NULL
ind <- fit("independent",m,p)
stopifnot(ncol(tab(ind,"design_matrix"))==3)
p$design <- "paired"
m$pair <- m$bio_unit <- rep(paste0("unit",1:6),2)
paired <- fit("paired",m,p)
eq(as.matrix(tab(paired,"design_matrix")[,-1]),model.matrix(~pair+condition,m))
cat("PASS real model checks; independent and paired. No real biological data used.\n")
multi <- f$m[,1:4]
multi$condition[c(5,6,11,12)] <- "other"
write.table(multi[,1:2],file.path(root,"assignment.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p <- f$p
p$design <- "independent"
p$extra_groups <- list("other")
third <- fit("multi_arm",multi,p)
stopifnot(jsonlite::read_json(file.path(third,"analysis_parameters.json"))$shrink_coefficient=="condition_treated_vs_control")
multi$condition <- factor(multi$condition,levels=c("control","treated","other"))
rownames(multi) <- multi$sample_id
ref3 <- DESeq(DESeqDataSetFromMatrix(y[keep,],multi,~condition),minReplicatesForReplace=Inf,quiet=TRUE)
expected <- lfcShrink(ref3,coef="condition_treated_vs_control",type="normal",quiet=TRUE)
eq(tab(third,"differential_expression")$shrunken_log2FC[keep],expected$log2FoldChange)
cat("PASS multi-arm shrinkage matches named DESeq2 coefficient\n")
