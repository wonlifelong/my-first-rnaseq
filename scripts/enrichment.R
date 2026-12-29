# Offline over-representation analysis for completed Standard runs.
ensure <- function(x,msg) if(!isTRUE(x)) stop(msg,call.=FALSE)
valid_text <- function(x) is.character(x) && length(x)==1 && !is.na(x) && nzchar(trimws(x)) &&
  !tolower(trimws(x)) %in% c("na","unknown","none","null","未知")
read_tsv <- function(file) read.delim(file,sep="\t",header=TRUE,stringsAsFactors=FALSE,colClasses="character",
    check.names=FALSE,quote="",na.strings=NULL,comment.char="",fill=FALSE,fileEncoding="UTF-8-BOM")
put <- function(d,file) write.table(d,file,sep="\t",row.names=FALSE,quote=FALSE,na="NA",fileEncoding="UTF-8")
sha <- function(f) digest::digest(readBin(f,"raw",n=file.size(f)),algo="sha256",serialize=FALSE)
valid_ids <- function(x) !anyNA(x) && all(nzchar(x) & x==trimws(x) & !x %in% c("NA","N/A","NULL") & !grepl("[/;\r\n\t]",x))
check_config <- function(p,species,ids) {
  for (k in c("species","id_type","annotation_release","version","term2gene","database","source_manifest","sha256"))
    ensure(valid_text(p[[k]]),paste("缺少注释或版本信息",k))
  ensure(identical(species,p$species) && identical(ids,p$id_type),"物种或 ID 类型不匹配")
  ensure(p$database %in% c("GO","KEGG"),"仅支持 GO 或 KEGG")
  if(p$database=="KEGG") ensure(valid_text(p$organism_code) && grepl("^[a-z]{3,5}$",p$organism_code),"请指定 KEGG 物种代码")
  ensure(identical(p$correction,"BH") && identical(p$background,"tested"),"需要 BH 及明确的 tested 背景")
  num <- function(x) is.numeric(x) && length(x)==1 && is.finite(x)
  if ("fdr_op" %in% names(p)) ensure(identical(p$fdr_op,"<") || identical(p$fdr_op,"<="),"无效的富集比较符")
  ensure(num(p$alpha) && p$alpha>0 && p$alpha<1,"校正阈值无效")
  ensure(all(vapply(list(p$min_size,p$max_size),function(x) num(x) && x>=1 && x==floor(x),logical(1))) &&
         p$min_size<=p$max_size,"集合大小范围无效")
}
check_de <- function(de,a,sig) {
  ensure(identical(a$mode,"Standard") && identical(a$status,"completed"),"Standard 未完整执行")
  ensure(nrow(de)>0 && all(c("gene_id","direction","status","log2FoldChange","padj") %in% names(de)) &&
         !anyDuplicated(names(de)) && valid_ids(de$gene_id) && !anyDuplicated(de$gene_id),"基因 ID 缺失、重复或列错误")
  ensure(all(de$status %in% c("tested","low_count","pvalue_unavailable","independent_filter")),"未知检验状态")
  use <- de$status=="tested"
  q <- as.numeric(de$padj[use])
  fc <- as.numeric(de$log2FoldChange[use])
  ensure(all(is.finite(q) & q>=0 & q<=1 & is.finite(fc)) && all(de$padj[!use]=="NA"),"检验状态或数值错误")
  ensure(sum(use)==a$summary$tested && nrow(de)==a$filter$input,"与原运行基因数不一致")
  ensure(is.null(a$plan$p_op) || a$plan$p_op %in% c("<","<="),"未知概率边界")
  call <- (if(identical(a$plan$p_op,"<=")) q<=a$plan$alpha else q<a$plan$alpha) & (if(identical(a$plan$fc_op,">")) abs(fc)>a$plan$abs_log2fc else abs(fc)>=a$plan$abs_log2fc) & fc!=0
  ensure(identical(de$direction[use],ifelse(call,ifelse(fc>0,"up","down"),"other")) &&
         all(de$direction[!use]=="unclassified"),"差异方向或原筛选条件不一致")
  picked <- de[de$direction %in% c("up","down"),]
  ensure(nrow(picked)==nrow(sig) && !anyDuplicated(sig$gene_id) &&
         identical(picked$direction,sig$direction[match(picked$gene_id,sig$gene_id)]) &&
         sum(picked$direction=="up")==a$summary$up && sum(picked$direction=="down")==a$summary$down,
         "显著名单与全量差异结果不符")
  use
}
check_ann <- function(t,p) {
  ensure(identical(names(t),c("term_id","gene_id","domain","term_name")) && nrow(t)>0 &&
         valid_ids(t$term_id) && valid_ids(t$gene_id) && all(nzchar(t$term_name)),"注释列或 ID 缺失")
  if(p$database=="GO") ensure(all(grepl("^GO:[0-9]{7}$",t$term_id) & t$domain %in% c("BP","CC","MF")),"GO 编号或分支错误")
  else ensure(all(grepl("^[a-z]{3,5}[0-9]{5}$",t$term_id) & t$domain=="PATHWAY") &&
              all(sub("[0-9]+$","",t$term_id)==p$organism_code),"KEGG 物种编号或 PATHWAY 类型错误")
  first <- match(t$term_id,t$term_id)
  ensure(all(t$term_name==t$term_name[first] & t$domain==t$domain[first]),"同一条目出现不同名称或分支")
  t[!duplicated(paste(t$term_id,t$gene_id,sep="\t")),,drop=FALSE]
}
ora <- function(ann,universe,query,p) {
  ensure(all(query %in% universe) && !anyDuplicated(query) && !anyDuplicated(universe),"前景不是背景子集或 ID 重复")
  pairs <- ann[ann$gene_id %in% universe,c("term_id","gene_id")]
  U <- intersect(universe,pairs$gene_id)
  Q <- intersect(query,U)
  N <- length(U); n <- length(Q)
  sets <- split(pairs$gene_id,pairs$term_id)
  M <- lengths(sets)
  hits <- split(pairs$gene_id[pairs$gene_id %in% Q],pairs$term_id[pairs$gene_id %in% Q])
  eligible <- names(M)[M>=p$min_size & M<=p$max_size]
  tests <- intersect(eligible,names(hits))
  state <- if(!N) "no_background" else if(!n) "no_foreground" else if(!length(tests)) "no_tests" else "completed"
  meta <- list(status=state,universe_input=length(universe),effective_background=N,foreground_input=length(query),
               effective_foreground=n,eligible_sets=length(eligible),tested=length(tests),significant=0L)
  empty <- data.frame(term_id=character(),domain=character(),term_name=character(),k=integer(),n=integer(),
                      M=integer(),N=integer(),fold=numeric(),pvalue=numeric(),padj=numeric(),significant=logical(),genes=character())
  sizes <- data.frame(term_id=as.character(names(sets)),M=as.integer(M),eligible=names(M) %in% eligible,tested=names(M) %in% tests)
  if(state!="completed")return(list(stats=meta,table=empty,sizes=sizes))
  z <- clusterProfiler::enricher(gene=Q,universe=U,TERM2GENE=pairs,minGSSize=p$min_size,maxGSSize=p$max_size,
                      pAdjustMethod="BH",pvalueCutoff=1,qvalueCutoff=1)
  ensure(!is.null(z),"clusterProfiler 未返回结果")
  res <- z@result
  ensure(setequal(res$ID,tests) && nrow(res)==length(tests),"后端检验族与指定规则不一致")
  id <- as.character(res$ID)
  k <- unname(lengths(hits[id]))
  m <- unname(M[id])
  ensure(all(res$Count==k & res$GeneRatio==paste0(k,"/",n) & res$BgRatio==paste0(m,"/",N)),"后端分母或计数不一致")
  backend <- strsplit(as.character(res$geneID),"/",fixed=TRUE)
  ensure(all(mapply(setequal,backend,hits[id])),"后端命中基因不一致")
  raw <- stats::phyper(k-1,m,N-m,n,lower.tail=FALSE)
  adj <- stats::p.adjust(raw,"BH")
  close <- function(a,b) all(is.finite(a) & is.finite(b) & (a==b | abs(a-b)<=abs(b)*1e-7))
  ensure(close(res$pvalue,raw) && close(res$p.adjust,adj),"独立超几何或 BH 复核失败")
  i <- match(id,ann$term_id)
  tab <- data.frame(term_id=id,domain=ann$domain[i],term_name=ann$term_name[i],k=k,n=n,M=m,N=N,fold=k*N/(m*n),
                    pvalue=res$pvalue,padj=res$p.adjust,significant=if(identical(p$fdr_op,"<=")) res$p.adjust<=p$alpha else res$p.adjust<p$alpha,genes=res$geneID)
  meta$significant <- sum(tab$significant)
  meta$verified <- TRUE
  list(stats=meta,table=tab[order(tab$padj,tab$pvalue,id),],sizes=sizes)
}
enrich <- function(standard,config,species,id_type,out) {
  ensure(!file.exists(out) && dir.create(out,recursive=TRUE,showWarnings=FALSE),"请使用新的输出目录")
  dest <- function(n) file.path(out,n)
  audit <- list(status="blocked",method="clusterProfiler::enricher",family="per comparison, database and direction; GO pooled; size eligible and >=1 hit",
                independent_check="stats::phyper upper tail, stats::p.adjust BH")
  notes <- character()
  lines <- c("# 功能富集审查","","仅使用 Standard 中通过检验且有有效 padj 的基因作为候选背景，再与当前注释取交集。")
  on.exit({
    audit$warnings <- as.list(unique(notes))
    jsonlite::write_json(audit,dest("audit.json"),auto_unbox=TRUE,pretty=TRUE,digits=NA)
    writeLines(enc2utf8(c(lines,"",paste("状态",audit$status),audit$error,unique(notes))),dest("report.md"),useBytes=TRUE)
    writeLines(capture.output(sessionInfo()),dest("sessionInfo.txt"))
  })
  withCallingHandlers(tryCatch({
    p <- jsonlite::read_json(config)
    check_config(p,species,id_type)
    audit$parameters <- p
    f <- file.path(dirname(config),p$term2gene)
    source <- file.path(dirname(config),p$source_manifest)
    ensure(file.exists(source) && length(jsonlite::read_json(source))>0 && sha(f)==p$sha256,"注释来源缺失或摘要不符")
    manifest <- jsonlite::read_json(source)
    ensure(all(vapply(manifest,function(rec) is.list(rec) && valid_text(rec$url) && valid_text(rec$sha256) &&
      grepl("^[0-9a-f]{64}$",rec$sha256),logical(1))),"缺少逐来源的 URL 或 SHA-256")
    paths <- file.path(standard,c("differential_expression.tsv","significant_genes.tsv","analysis_parameters.json"))
    audit$input_sha256 <- as.list(setNames(vapply(c(paths,source,config),sha,character(1)),basename(c(paths,source,config))))
    a <- jsonlite::read_json(paths[3])
    audit$contrast <- a$contrast
    audit$synthetic <- a$plan$synthetic
    audit$de_rule <- list(alpha=a$plan$alpha,p_op=if(identical(a$plan$p_op,"<=")) "<=" else "<",fc_op=if(identical(a$plan$fc_op,">")) ">" else ">=",abs_log2fc=a$plan$abs_log2fc)
    de <- read_tsv(paths[1])
    use <- check_de(de,a,read_tsv(paths[2]))
    ann <- read_tsv(f)
    original <- nrow(ann)
    ann <- check_ann(ann,p)
    audit$duplicate_pairs_removed <- original-nrow(ann)
    covered <- de$gene_id %in% ann$gene_id
    audit$mapped_input <- sum(covered)
    audit$total_input <- nrow(de)
    if (any(use & !covered)) warning(sprintf("候选背景中 %d 个基因无有效映射，见 mapping.tsv。",sum(use & !covered)))
    put(data.frame(gene_id=de$gene_id,status=de$status,direction=de$direction,annotated=covered,background=use & covered),dest("mapping.tsv"))
    U <- de$gene_id[use]
    lines <- c(lines,"",paste(species,p$database,p$version),paste("校正后 P",if(identical(p$fdr_op,"<=")) "<=" else "<",p$alpha,"，上下调分别进行 BH 校正。"),
      "每个集合大小按映射后背景计算，只有范围内且命中至少一个前景基因的条目进入检验族。GO 三分支合并校正。")
    for (direction in c("up","down")) {
      ans <- ora(ann,U,de$gene_id[de$direction==direction],p)
      d <- ans$stats
      audit[[direction]] <- d
      put(ans$table,dest(paste0(direction,".tsv")))
      put(ans$sizes,dest(paste0(direction,"_sets.tsv")))
      lines <- c(lines,"",if(direction=="up") "## 上调" else "## 下调",
        sprintf("背景 %d / %d，前景 %d / %d。检验 %d 项，显著 %d 项。状态 %s。",
                d$effective_background,d$universe_input,d$effective_foreground,d$foreground_input,d$tested,d$significant,d$status))
      if(d$status!="completed") lines <- c(lines,"没有可用背景、前景或检验集合，本方向未执行，不可解释为无显著富集。")
    }
    if("clusterProfiler" %in% loadedNamespaces()) audit$backend_version <- as.character(getNamespaceVersion("clusterProfiler"))
    audit$status <- if(audit$up$status=="completed" && audit$down$status=="completed") "completed" else "partial_or_skipped"
    invisible(audit)
  },error=function(e){audit$error <<- conditionMessage(e);stop(e)}),warning=function(w){
    notes <<- c(notes,conditionMessage(w));invokeRestart("muffleWarning")
  })
}
if(sys.nframe()==0) {
  a <- commandArgs(TRUE)
  ensure(length(a)==5,"用法：enrichment.R Standard目录 配置.json 物种 ID类型 新目录")
  enrich(a[1],a[2],a[3],a[4],a[5])
}
