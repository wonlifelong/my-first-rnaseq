# Pure preflight regression with synthetic fixtures. No DESeq2 calls.
source("scripts/standard_checks.R",encoding="UTF-8")
source("scripts/standard.R",encoding="UTF-8")
source("tests/standard_fixture.R",encoding="UTF-8")
root <- tempfile("checks")
f <- make_fixture(root)
d <- f$d[1:20,]
m <- f$m
p <- f$p
ref <- file.path(root,"assignment.tsv")
write <- function(x,n) write.table(x,file.path(root,n),quote=FALSE,sep="\t",row.names=FALSE)
run <- function(x=d,z=m,q=p,key=ref) {
  write(x,"x.tsv")
  write(z,"z.tsv")
  preflight(file.path(root,"x.tsv"),file.path(root,"z.tsv"),q,key)
}
n <- 0L
reject <- function(case,pattern,expr) {
  msg <- tryCatch({force(expr);""},error=conditionMessage)
  if (!grepl(pattern,msg,fixed=TRUE)) stop(paste("unexpected",case,msg))
  cat("PASS stop:",case,"\n")
  n <<- n+1L
}
cat("SYNTHETIC CHECKS ONLY | no DESeq2 fits\n")
a <- run(z=m[12:1,])
stopifnot(identical(rownames(a$m),names(d)[-1]),a$df==9,qr(a$X)$rank==3,
          all(a$X[,2]==as.numeric(m$batch=="B")),all(a$X[,3]==as.numeric(m$condition=="treated")))
cat("PASS correct assignment, shuffled order, treatment coding, batch column and residual df\n")
z <- m
z$condition[c(1,7)] <- z$condition[c(7,1)]
reject("swapped labels","分组参照冲突",run(z=z))
reject("wrong group","分组与目标",run(z=transform(m,condition="other")))
reject("same contrast","不同的对照",run(q=modifyList(p,list(control="treated"))))
reject("unconfirmed source","原始基因",run(q=modifyList(p,list(source=""))))
for (type in c("TPM","FPKM","CPM","normalized","log2","unknown","estimated"))
  reject(type,"原始基因",run(q=modifyList(p,list(data_type=type))))
reject("TPM falsely declared","来源说明",run(q=modifyList(p,list(source="TPM values"))))
for (bad in c("NA","NaN","Inf","-1","0.7","","4.0000000000000001","1e3")) {
  x <- d
  x[1,2] <- bad
  reject(paste("count",bad),"非整数字面量",run(x))
}
x <- d
x[1,2] <- "2147483648"
reject("integer overflow","整数范围",run(x))
x <- d
x[,2] <- 0
reject("empty library","零文库",run(x))
x <- d
x$gene_id[2] <- x$gene_id[1]
reject("duplicate gene","基因ID 重复",run(x))
x <- d
names(x)[3] <- names(x)[2]
reject("duplicate count column","样本ID 重复",run(x))
z <- m
z$sample_id[1] <- z$sample_id[2]
reject("duplicate metadata","样本ID 重复",run(z=z))
reject("missing sample","样本ID不匹配",run(z=m[-1,]))
reject("extra sample","样本ID不匹配",run(z=rbind(m,transform(m[1,],sample_id="extra"))))
reject("technical","技术重复",run(z=transform(m,replicate_type="technical")))
reject("duplicate unit","生物学单位 重复",run(z=transform(m,bio_unit="same")))
reject("library duplicate","文库ID 重复",run(z=transform(m,library_id="same")))
reject("batch missing","方案与配对",run(z=m[,-5]))
reject("batch omitted","方案与配对",run(q=modifyList(p,list(design="independent"))))
reject("batch confounded","完全混杂",run(z=transform(m,batch=condition)))
reject("constant batch","批次只有",run(z=transform(m,batch="A")))
reject("no residual df","残差自由度",run(z=transform(m,batch=c(1:6,1,7:11))))
reject("rank deficient matrix","不满秩",check_matrix(cbind(a$X,copy=a$X[,2])))
reject("missing metadata value","metadata 缺失",run(z=transform(m,batch=c("",batch[-1]))))
reject("missing assignment","未提供文件",run(key=NULL))
reject("wrong declared raw file","原始基因",run(q=modifyList(p,list(data_type="log_transformed"))))
reject("extra factor","额外因素",run(z=transform(m,genotype="WT")))
reject("pair and batch","同时建模",run(z=transform(m,pair=rep(1:6,2))))
reject("unsupported model","复杂设计",run(q=modifyList(p,list(design="interaction"))))
reject("alpha","alpha",run(q=modifyList(p,list(alpha=1))))
reject("filter removes all","过滤后",run(q=modifyList(p,list(min_count=1e6))))
x <- d
x[cbind(1:20,rep(2:3,10))] <- 0
reject("ratio unavailable","ratio",run(x))
q <- p
q$assignment_source <- NULL
ix <- c(1,7)
reject("no replication","缺乏独立",run(d[,c(1,ix+1)],m[ix,],q,NULL))
q$design <- "paired"
z <- m[,-5]
z$pair <- z$bio_unit <- rep(paste0("pair",1:6),2)
stopifnot(run(z=z,q=modifyList(p,list(design="paired")))$df==5)
z$pair[1] <- "extra"
reject("incomplete pair","每对",suppressWarnings(run(z=z,q=q,key=NULL)))
# Check stopped run leaves only diagnostics, never DE.
write(transform(m,batch=condition),"bad.tsv")
out <- file.path(root,"blocked")
call <- function() run_standard(file.path(root,"counts.tsv"),file.path(root,"bad.tsv"),
                                file.path(root,"plan.json"),out,ref)
reject("blocked run","完全混杂",call())
log <- jsonlite::read_json(file.path(out,"analysis_parameters.json"))
stopifnot(log$status=="blocked",grepl("完全混杂",log$error),!file.exists(file.path(out,"differential_expression.tsv")))
reject("no overwrite","输出目录已存在",call())
cat("PASS",n,"negative tests plus valid batch and paired cases\n")
multi <- f$m[,1:4]
multi$condition <- rep(c("control","treated","other"),each=4)
q3 <- f$p
q3$assignment_source <- q3$min_count <- q3$min_samples <- NULL
q3$design <- "independent"
q3$extra_groups <- list("other")
q3$min_total <- 10
q3$results_alpha <- .1
q3$p_op <- "<="
model <- suppressWarnings(run(f$d,multi,q3,NULL))
stopifnot(model$df==9,all(model$keep==(rowSums(f$d[,-1])>=10)))
reject("invalid operator","非法概率",run(f$d,multi,modifyList(q3,list(p_op=">")),NULL))
reject("invalid filter","独立过滤",run(f$d,multi,modifyList(q3,list(results_alpha=1)),NULL))
q3$extra_groups <- list("control")
reject("duplicate group","额外组",run(f$d,multi,q3,NULL))
nofilter <- f$p
nofilter$min_count <- nofilter$min_samples <- NULL
nofilter$min_total <- 0
stopifnot(all(run(f$d[1:20,],f$m,nofilter)$keep))
nofilter$min_total <- -1
reject("negative total","总计数过滤",run(f$d[1:20,],f$m,nofilter))
