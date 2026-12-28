# Source this file from tests or run Rscript --vanilla scripts/standard.R ...
run_standard <- function(counts,metadata,plan,out,assignment=NULL,preflight_only=FALSE) {
  check(requireNamespace("jsonlite",quietly=TRUE),"请先安装 jsonlite")
  check(!file.exists(out) && dir.create(out,recursive=TRUE,showWarnings=FALSE),"输出目录已存在或无法创建，请另选新目录")
  path <- function(n) file.path(out,n)
  previous <- options(digits=16,contrasts=c("contr.treatment","contr.poly"),OutDec=".")
  on.exit(options(previous),add=TRUE)
  notes <- character()
  log <- list(mode="Standard",status="blocked",R=R.version.string,preflight_only=preflight_only)
  emit <- function(name,d) write.table(d,path(paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,
                                       na="NA",fileEncoding="UTF-8")
  dense <- function(name,x,key="gene_id") {
    d <- data.frame(id=rownames(x),x,check.names=FALSE)
    names(d)[1] <- key
    emit(name,d)
  }
  finish <- function() {
    log$warnings <- as.list(unique(notes))
    jsonlite::write_json(log,path("analysis_parameters.json"),pretty=TRUE,auto_unbox=TRUE,digits=NA,null="null")
    writeLines(enc2utf8(c("# 统计审查", "",paste("运行状态",log$status),
      if(isTRUE(log$plan$synthetic)) "仅为合成测试，不能作为生物学发现。",
      if(!is.null(log$error)) paste("停止原因",log$error),
      if(length(notes)) paste("-",unique(notes)) else "未记录额外警告。",
      "", "不自动移除离群样本。PCA 和相关性只用于探索，不证明处理因果关系。",
      "NA 表示未获得对应统计量。未通过低计数过滤的基因不参与模型拟合。")),path("statistical_warnings.md"),useBytes=TRUE)
    writeLines(capture.output(sessionInfo()),path("sessionInfo.txt"))
  }
  on.exit(finish(),add=TRUE,after=FALSE)
  withCallingHandlers(tryCatch({
    files <- c(counts=counts,metadata=metadata,plan=plan,assignment=assignment)
    check(all(file.exists(files)),"输入路径不存在")
    log$files <- as.list(files)
    log$created_utc <- format(Sys.time(),tz="UTC",usetz=TRUE)
    log$factor_contrasts <- getOption("contrasts")
    log$md5 <- as.list(setNames(unname(tools::md5sum(files)),names(files)))
    p <- jsonlite::read_json(plan,simplifyVector=FALSE)
    log$plan <- p
    op <- if(identical(p$p_op,"<=")) "<=" else "<"
    a <- preflight(counts,metadata,p,assignment)
    check(identical(unname(tools::md5sum(files)),unname(unlist(log$md5))),"读取期间输入发生变化")
    y <- a$y
    m <- a$m
    fit_counts <- y[a$keep,,drop=FALSE]
    log$formula <- paste(deparse(a$formula),collapse=" ")
    log$contrast <- c("condition",p$treatment,p$control)
    log$metadata_row_order <- a$index
    log$design_rank <- qr(a$X)$rank
    log$residual_df <- a$df
    log$design_columns <- colnames(a$X)
    log$assignment_checked <- !is.null(assignment)
    log$sample_exclusion <- "none; invalid designs blocked"
    log$independent_units_per_condition <- as.list(table(m$condition))
    log$filter <- list(rule=if(!is.null(p$min_total)) "rowSums(counts) >= min_total" else "count >= min_count in >= min_samples; applied before normalization",
          input=nrow(y),retained=sum(a$keep),excluded=sum(!a$keep))
    emit("validated_metadata",m)
    emit("excluded_samples",data.frame(sample_id=character(),reason=character()))
    dense("design_matrix",a$X,"sample_id")
    if (p$design!="independent") emit("balance",as.data.frame(table(
      stratum=if(p$design=="batch") m$batch else m$pair,condition=m$condition)))
    qc <- data.frame(sample_id=colnames(y),library_size=colSums(y),detected=colSums(y>0),
                     zero_fraction=colMeans(y==0),retained_size=colSums(fit_counts))
    emit("library_summary",qc)
    emit("filter",data.frame(gene_id=rownames(y),total_count=rowSums(y),n_passing=if(is.null(p$min_total)) rowSums(y>=p$min_count) else NA,keep=a$keep))
    if (preflight_only) {
      log$status <- "preflight_only"
      return(invisible(log))
    }
    log$status <- "failed"
    for (pkg in c("DESeq2","SummarizedExperiment","S4Vectors","jsonlite")) {
      check(requireNamespace(pkg,quietly=TRUE),paste("缺少依赖",pkg))
      log$versions[[pkg]] <- as.character(getNamespaceVersion(pkg))
      built <- strsplit(utils::packageDescription(pkg,fields="Built"),";",fixed=TRUE)[[1]][1]
      log$built_with[[pkg]] <- built
      if (grepl("^R [0-9]+\\.[0-9]+\\.[0-9]+$",built) && numeric_version(sub("^R ","",built))>getRversion())
        warning(paste(pkg,"构建时的 R 版本较新",built,"，请检查 sessionInfo。"))
    }
    if (requireNamespace("BiocVersion",quietly=TRUE)) log$versions$BiocVersion <- as.character(getNamespaceVersion("BiocVersion"))
    else warning("未安装 BiocVersion，请根据 sessionInfo 核对 Bioconductor 发行版。")
    log$settings <- list(test="Wald",betaPrior=FALSE,sfType="ratio",fitType=p$fit_type,
       minReplicatesForReplace="Inf",parallel=FALSE,useT=FALSE,minmu=0.5,
       cooksCutoff="DESeq2 default 0.99 F quantile",independentFiltering=TRUE,pAdjustMethod="BH",
       lfcThreshold=0,altHypothesis="greaterAbs",significance=paste("padj",op,"alpha AND abs(unshrunk log2FC)",if(identical(p$fc_op,">")) ">" else ">=","abs_log2fc AND log2FC != 0"),
       shrink="separate reporting column only",transform="varianceStabilizingTransformation(blind=FALSE)",
       correlation="Pearson on all retained VST genes",clustering="Euclidean VST; complete linkage",
       PCA="highest variance up to 500 VST genes, centered, unscaled",seed="no stochastic sampling")
    dds <- DESeq2::DESeqDataSetFromMatrix(fit_counts,m,design=a$formula)
    dds <- DESeq2::DESeq(dds,test="Wald",sfType="ratio",fitType=p$fit_type,betaPrior=FALSE,
                        minReplicatesForReplace=Inf,parallel=FALSE,useT=FALSE,minmu=0.5,quiet=TRUE)
    actual <- attr(dds,"modelMatrix")
    check(is.matrix(actual) && identical(dim(actual),dim(a$X)) &&
          isTRUE(all.equal(unname(actual),unname(a$X),check.attributes=FALSE)),"实际拟合矩阵与审查矩阵不一致")
    log$actual_model_columns <- colnames(actual)
    log$model_matrix_verified <- TRUE
    log$actual_fit_type <- attr(DESeq2::dispersionFunction(dds),"fitType")
    log$coefficients <- DESeq2::resultsNames(dds)
    log$batch_in_fit <- "batch" %in% attr(terms(DESeq2::design(dds)),"term.labels")
    check(log$batch_in_fit==(p$design=="batch"),"批次未正确进入统计模型")
    if (log$actual_fit_type!=p$fit_type) warning("DESeq2 更改了离散度趋势拟合方法，详见 actual_fit_type。")
    rr <- DESeq2::results(dds,contrast=log$contrast,alpha=if(is.null(p$results_alpha)) p$alpha else p$results_alpha,pAdjustMethod="BH",
          independentFiltering=TRUE,lfcThreshold=0,altHypothesis="greaterAbs",parallel=FALSE)
    log$independent_filter_cutoff <- as.numeric(S4Vectors::metadata(rr)$filterThreshold)
    res <- as.data.frame(rr)
    if (p$shrink=="normal") {
      # The treatment indicator need not be the last coefficient in a multi-arm fit.
      target <- which(vapply(seq_len(ncol(actual)),function(j)
        all(actual[,j]==as.numeric(m$condition==p$treatment)),logical(1)))
      check(length(target)==1L && length(log$coefficients)==ncol(actual),
            "无法唯一确定与指定对比一致的收缩系数")
      shr <- DESeq2::lfcShrink(dds,coef=target,res=rr,type="normal",quiet=TRUE)
      check(identical(rownames(rr),rownames(shr)),"收缩结果行顺序不一致")
      res$shrunken_log2FC <- shr$log2FoldChange
      res$shrunken_SE <- shr$lfcSE
      log$shrink_coefficient <- log$coefficients[target]
    }
    norm <- DESeq2::counts(dds,normalized=TRUE)
    check(all(is.finite(norm)),"归一化出现非有限值")
    dense("normalized_counts",norm)
    emit("size_factors",data.frame(sample_id=colnames(y),size_factor=DESeq2::sizeFactors(dds)))
    v <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds,blind=FALSE))
    check(all(is.finite(v)),"VST 转换非有限")
    dense("vst",v)
    vars <- apply(v,1,var)
    top <- head(order(vars,decreasing=TRUE),500)
    check(any(vars>0) && all(apply(v,2,sd)>0),"变换后方差不足，无法进行样本探索")
    pc <- prcomp(t(v[top,,drop=FALSE]),center=TRUE,scale.=FALSE)
    pct <- pc$sdev^2/sum(pc$sdev^2)*100
    dense("pca",pc$x,"sample_id")
    emit("pca_variance",data.frame(component=colnames(pc$x),percent=pct))
    emit("pca_features",data.frame(gene_id=rownames(v)[top],variance=vars[top]))
    rho <- cor(v,method="pearson")
    dense("sample_correlation",rho,"sample_id")
    hc <- hclust(dist(t(v)),method="complete")
    emit("clustering",data.frame(left=hc$merge[,1],right=hc$merge[,2],height=hc$height))
    emit("cluster_order",data.frame(sample_id=hc$labels[hc$order]))
    local({
      pdf(path("sample_qc.pdf"),width=9,height=7)
      on.exit(dev.off())
      pal <- if(nlevels(m$condition)>2) hcl.colors(nlevels(m$condition),"Dark 3") else c("#186897","#C74F24")
      par(mar=c(5,5,6,2))
      xy <- pc$x[,1:2]
      limits <- function(x) {
        span <- diff(range(x))
        if (span<1e-10) return(c(-1,1))
        range(x)+c(-.15,.15)*span
      }
      plot(xy,pch=19,col=pal[m$condition],
           xlim=limits(xy[,1]),ylim=limits(xy[,2]),
           xlab=sprintf("PC1 (%.1f%%)",pct[1]),ylab=sprintf("PC2 (%.1f%%)",pct[2]))
      # Place numbered labels away from neighbouring points, leaving coordinates unchanged.
      if (nrow(m)<=60) {
        dx <- diff(par("usr")[1:2])
        dy <- diff(par("usr")[3:4])
        offsets <- as.matrix(expand.grid(c(-1,1,0,-2,2),c(1,-1,0,2,-2)))
        obstacles <- xy
        for (i in seq_len(nrow(m))) {
          candidates <- sweep(sweep(offsets,2,c(dx*.035,dy*.045),"*"),2,xy[i,],"+")
          score <- apply(candidates,1,function(pt) min(rowSums(
            sweep(sweep(obstacles,2,pt),2,c(dx,dy),"/")^2)))
          pt <- candidates[which.max(pmin(score,.035^2)-rowSums(offsets^2)*.00005),]
          segments(xy[i,1],xy[i,2],pt[1],pt[2],col="#8A9BA5")
          text(pt[1],pt[2],i,cex=.8)
          obstacles <- rbind(obstacles,pt)
        }
        points(xy,pch=19,col=pal[m$condition])
      }
      title("VST sample PCA",line=3.5)
      legend("top",levels(m$condition),col=pal,pch=19,horiz=TRUE,bty="n",
             inset=c(0,-.12),xpd=NA,cex=.9)
      plot(hc,labels=seq_len(nrow(m)),main="Complete linkage / VST",xlab="Sample numbers in validated metadata",sub="")
      image(seq_len(nrow(m)),seq_len(nrow(m)),rho,col=hcl.colors(64,"Blues 3",rev=TRUE),
            xlab="Sample number",ylab="Sample number",main="Pearson correlation (VST)",axes=FALSE)
      axis(1,at=seq_len(nrow(m)))
      axis(2,at=seq_len(nrow(m)),las=1)
      mtext(sprintf("Light to dark: %.3f to %.3f",min(rho),max(rho)),side=3,line=.4)
      if(nrow(m)<=16) text(row(rho),col(rho),sprintf("%.2f",rho),cex=.7,
                          col=ifelse(rho>mean(range(rho)),"white","black"))
    })
    full <- res[match(rownames(y),rownames(res)),,drop=FALSE]
    full$gene_id <- rownames(y)
    full <- full[,c("gene_id",names(res))]
    full$status <- ifelse(!a$keep,"low_count",ifelse(is.na(full$pvalue),"pvalue_unavailable",
                      ifelse(is.na(full$padj),"independent_filter","tested")))
    sig <- with(full,!is.na(padj) & is.finite(log2FoldChange) & (if(op=="<=") padj<=p$alpha else padj<p$alpha) &
                       (if(identical(p$fc_op,">")) abs(log2FoldChange)>p$abs_log2fc else abs(log2FoldChange)>=p$abs_log2fc) & log2FoldChange!=0)
    full$direction <- ifelse(sig,ifelse(full$log2FoldChange>0,"up","down"),
                             ifelse(full$status=="tested","other","unclassified"))
    log$summary <- list(tested=sum(full$status=="tested"),unavailable=sum(full$status=="pvalue_unavailable"),
                        independent_filtered=sum(full$status=="independent_filter"),up=sum(full$direction=="up"),
                        down=sum(full$direction=="down"))
    if (log$summary$unavailable>0) warning("部分基因无 P 值，请检查离群诊断，未替换为 1。")
    if (!any(sig)) warning("固定筛选条件下无显著基因。未修改阈值。")
    writeLines(enc2utf8(c("# Standard · 结果解读","",
      if (p$synthetic) "**合成数据演示，不代表真实生物学发现。**",
      sprintf("比较方向为 %s 相对 %s。正 log2FC 表示前一组表达更高。",p$treatment,p$control),
      sprintf("按样本 ID 对齐 %d 个样本，模型为 %s，设计矩阵秩 %d，残差自由度 %d。",nrow(m),log$formula,log$design_rank,a$df),
      if(!is.null(p$min_total)) sprintf("总计数至少 %d，保留 %d 个基因。",p$min_total,sum(a$keep)) else sprintf("输入 %d 个基因。至少 %d 个样本计数达到 %d 的 %d 个基因进入模型。",nrow(y),p$min_samples,p$min_count,sum(a$keep)),
      sprintf("使用 DESeq2 %s，离散度拟合为 %s。Wald 双侧检验以效应为零为原假设，BH 校正。",log$versions$DESeq2,log$actual_fit_type),
      sprintf("按 padj %s %s 且未收缩 |log2FC| %s %s，排除零效应。上调 %d 个，下调 %d 个。",op,p$alpha,if(identical(p$fc_op,">")) ">" else ">=",p$abs_log2fc,log$summary$up,log$summary$down),
      "倍数阈值仅用于结果筛选。收缩列仅用于展示，不改变显著性。",
      "样本图编号对应 validated_metadata.tsv 数据行。请结合分组与批次查看离群点，程序不会自动删除样本。",
      "解读前请查看 statistical_warnings.md 和 analysis_parameters.json。")),path("report.md"),useBytes=TRUE)
    emit("differential_expression",full)
    emit("significant_genes",full[sig,,drop=FALSE])
    log$status <- "completed"
    invisible(log)
  },error=function(e) {
    log$error <<- conditionMessage(e)
    stop(e)
  }), warning=function(w) {
    notes <<- c(notes,conditionMessage(w))
    invokeRestart("muffleWarning")
  })
}

if (sys.nframe()==0) {
  script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  source(file.path(dirname(script),"standard_checks.R"),encoding="UTF-8")
  args <- commandArgs(TRUE)
  only <- "--check-only" %in% args
  args <- args[args!="--check-only"]
  check(length(args) %in% 4:5,"用法：standard.R counts.tsv metadata.tsv plan.json 新目录 [assignment.tsv] [--check-only]")
  run_standard(args[1],args[2],args[3],args[4],if(length(args)==5) args[5] else NULL,only)
}
