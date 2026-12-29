# Standard preflight. No DESeq2 dependency, no fitting.
check <- function(test, msg) if (!isTRUE(test)) stop(msg, call.=FALSE)
scalar <- function(x) is.character(x) && length(x)==1 && !is.na(x) && nzchar(trimws(x))
number <- function(x) is.numeric(x) && length(x)==1 && is.finite(x)
whole <- function(x) number(x) && x>=1 && x==floor(x)
valid_id <- function(x, what) {
  check(length(x)>0 && !anyNA(x) && all(nzchar(x)) && !any(toupper(x) %in% c("NA","NAN","NULL","N/A")) &&
          all(trimws(x)==x) && !any(grepl('[[:cntrl:]"]',x)), paste(what,"缺失或含首尾空白、非法字符"))
  check(!anyDuplicated(x),paste(what,"重复",paste(head(unique(x[duplicated(x)])),collapse=", ")))
}
read_tab <- function(file) {
  first <- readLines(file,n=1L,warn=FALSE,encoding="UTF-8")
  check(length(first)==1 && !grepl("\t$",first),"空表或最后一个表头缺失")
  width <- length(strsplit(first,"\t",fixed=TRUE)[[1]])
  d <- read.delim(file, sep="\t", header=TRUE, row.names=NULL, check.names=FALSE,
                  quote="", comment.char="", colClasses="character", na.strings=NULL,
                  fileEncoding="UTF-8-BOM", fill=FALSE, blank.lines.skip=FALSE)
  check(nrow(d)>0 && ncol(d)>1 && ncol(d)==width,"空表、列数不一致或不是制表符分隔的文件")
  valid_id(names(d),"表头或样本ID")
  d
}
align <- function(ids,other) {
  check(setequal(ids,other),paste("样本ID不匹配。仅计数表",paste(setdiff(ids,other),collapse=","),
                                "仅样本表",paste(setdiff(other,ids),collapse=",")))
  match(ids,other)
}
validate_plan <- function(p) {
  check(is.null(p$fc_op) || identical(p$fc_op,">") || identical(p$fc_op,">="),"fc_op 必须为 > 或 >=")
  check(is.null(p$p_op) || identical(p$p_op,"<") || identical(p$p_op,"<="),"非法概率比较符")
  if(!is.null(p$results_alpha)) check(number(p$results_alpha) && p$results_alpha>0 && p$results_alpha<1,"独立过滤 alpha 无效")
  if(!is.null(p$min_total)) check((whole(p$min_total) || (number(p$min_total) && p$min_total==0)) && is.null(p$min_count) && is.null(p$min_samples),"总计数过滤不能混用")
  allowed <- c("min_total","results_alpha","extra_groups","p_op","fc_op","data_type","source","design","control","treatment","replicate_source",
               "min_count","min_samples","alpha","abs_log2fc","shrink","fit_type",
               "threshold_source","assignment_source","synthetic")
  check(is.list(p) && !anyDuplicated(names(p)) && all(names(p) %in% allowed),"未知或重复的方案字段")
  check(identical(p$data_type,"raw_counts") && scalar(p$source),
        "请确认原始基因整数计数及出处。拒绝未知、TPM、FPKM、CPM、标准化和对数矩阵")
  check(!grepl("(^|[^a-z])(tpm|fpkm|rpkm|cpm|normalized|normalised|log2|log10|log1p|vst|rlog)([^a-z]|$)|标准化|对数转换",p$source,ignore.case=TRUE),
        "来源说明与原始计数可能矛盾，请确认数据类型")
  check(scalar(p$replicate_source),"需确认独立生物学重复的来源")
  check(scalar(p$control) && scalar(p$treatment) && p$control!=p$treatment,"需指定不同的对照组与实验组")
  check(scalar(p$design) && p$design %in% c("independent","batch","paired"),"不支持复杂设计或未确认设计")
  if(is.null(p$min_total)) check(whole(p$min_count) && whole(p$min_samples),"低计数过滤须给定正整数阈值")
  check(number(p$alpha) && p$alpha>0 && p$alpha<1 && number(p$abs_log2fc) && p$abs_log2fc>=0 &&
        scalar(p$threshold_source),"请预先明确 alpha、绝对 log2FC 筛选阈值和出处")
  check(scalar(p$shrink) && p$shrink %in% c("none","normal"),"仅支持 none 或 normal 收缩")
  check(scalar(p$fit_type) && p$fit_type %in% c("parametric","local","mean"),"不支持的离散度拟合类型")
  check(is.logical(p$synthetic) && length(p$synthetic)==1 && !is.na(p$synthetic),"请声明 synthetic 为 true 或 false")
}
check_matrix <- function(X) {
  check(all(is.finite(X)) && qr(X)$rank==ncol(X),"设计矩阵不满秩，禁止推断")
  df <- nrow(X)-ncol(X)
  check(df>0,"残差自由度不足")
  df
}
preflight <- function(counts,meta,p,assignment=NULL) {
  validate_plan(p)
  check(!grepl("(^|[^a-z])(tpm|fpkm|rpkm|cpm|normalized|normalised|log2|log10|log1p|rlog|vst)([^a-z]|$)",basename(counts),ignore.case=TRUE),
        "文件名提示非原始计数，请核实来源")
  d <- read_tab(counts)
  check(names(d)[1]=="gene_id","首列必须是 gene_id")
  genes <- d[[1]]
  valid_id(genes,"基因ID")
  ids <- names(d)[-1]
  valid_id(ids,"样本ID")
  m <- read_tab(meta)
  required <- c("sample_id","condition","bio_unit","replicate_type")
  check(all(required %in% names(m)),"metadata 缺少 sample_id、condition、bio_unit 或 replicate_type")
  others <- setdiff(names(m),c(required,"batch","pair","library_id","tech_rep"))
  check(!length(others),paste("未支持的额外因素，请核实设计",paste(others,collapse=",")))
  valid_id(m$sample_id,"metadata 样本ID")
  index <- align(ids,m$sample_id)
  m <- m[index,,drop=FALSE]
  rownames(m) <- m$sample_id
  check(all(vapply(m,function(v) all(!is.na(v) & nzchar(trimws(v)) & v==trimws(v) &
        !toupper(v) %in% c("NA","N/A","NULL","NAN")),logical(1))),"metadata 缺失或首尾空格")
  check(all(m$replicate_type=="biological") && !"tech_rep" %in% names(m),
        "存在技术重复或重复身份不明。请按文库核实，不能作为独立重复")
  if ("library_id" %in% names(m)) valid_id(m$library_id,"文库ID")
  if(length(p$extra_groups)) check(p$design=="independent" && all(vapply(p$extra_groups,scalar,logical(1))),"多组只支持独立单因素")
  groups <- c(p$control,p$treatment,unlist(p$extra_groups))
  check(!anyDuplicated(groups),"额外组与比较重复")
  check(setequal(unique(m$condition),groups),"分组与目标比较不一致，必须逐组确认")
  m$condition <- factor(m$condition,levels=groups)
  check(all(table(m$condition)>=2),"缺乏独立生物学重复，每组至少两个")
  if (!is.null(assignment)) {
    check(scalar(p$assignment_source),"请注明独立分组依据")
    ref <- read_tab(assignment)
    check(all(c("sample_id","condition") %in% names(ref)) && all(names(ref) %in% names(m)),"独立分组表字段不完整或无法对应")
    valid_id(ref$sample_id,"分组参照样本ID")
    ref <- ref[align(ids,ref$sample_id),,drop=FALSE]
    for (k in names(ref)) {
      mismatch <- which(ref[[k]]!=as.character(m[[k]]))
      check(!length(mismatch),paste("分组参照冲突",k,paste(ids[mismatch],collapse=",")))
    }
  } else {
    check(is.null(p$assignment_source),"已声明分组参照但未提供文件")
    warning("没有独立分组表，无法验证标签互换或真实样本身份。")
  }
  paired <- "pair" %in% names(m)
  batch <- "batch" %in% names(m)
  check(!(paired && batch),"不支持配对与批次同时建模")
  design_type <- if (paired) "paired" else if (batch) "batch" else "independent"
  check(p$design==design_type,"方案与配对或批次列不符，禁止遗漏协变量")
  if (paired) {
    m$pair <- factor(m$pair)
    check(all(table(m$pair,m$condition)==1),"每对必须恰有一个对照和一个处理")
    check(all(vapply(split(as.character(m$pair),m$bio_unit),function(x) length(unique(x))==1,logical(1))),
          "生物学单位跨越多个配对")
    check(!anyDuplicated(m[c("condition","bio_unit")]),"组内生物学单位重复")
  } else valid_id(m$bio_unit,"独立生物学单位")
  if (batch) {
    m$batch <- factor(m$batch)
    check(nlevels(m$batch)>1,"批次只有一个水平，不能估计")
    tab <- table(m$batch,m$condition)
    check(any(rowSums(tab>0)==2),"批次与分组完全混杂，处理效应不可估")
    if (any(tab==0)) warning("存在部分批次与处理不平衡，谨慎解释。")
  }
  if (min(table(m$condition))<3) warning("至少一组仅两个独立重复，估计不确定性较高。")
  f <- switch(design_type,independent=~condition,batch=~batch+condition,paired=~pair+condition)
  X <- model.matrix(f,m)
  df <- check_matrix(X)
  check(!batch || "batch" %in% attr(terms(f),"term.labels"),"模型遗漏批次")
  raw <- as.matrix(d[-1])
  ok <- grepl("^[0-9]+$",raw)
  if (!all(ok)) {
    ix <- arrayInd(which(!ok)[1],dim(raw))
    stop(paste("计数缺失、负数、小数、非有限或非整数字面量，禁止取整",genes[ix[1]],ids[ix[2]]),call.=FALSE)
  }
  y <- matrix(as.numeric(raw),length(genes),dimnames=list(genes,ids))
  check(all(is.finite(y) & y<=.Machine$integer.max),"计数超出整数范围")
  storage.mode(y) <- "integer"
  check(all(colSums(y)>0),"存在零文库")
  if(is.null(p$min_total)) check(p$min_samples<=ncol(y),"过滤所需样本数超过总数")
  keep <- if(!is.null(p$min_total)) rowSums(y)>=p$min_total else rowSums(y>=p$min_count)>=p$min_samples
  check(sum(keep)>=2 && all(colSums(y[keep,,drop=FALSE])>0),"过滤后基因过少或出现空文库")
  check(any(rowSums(y[keep,,drop=FALSE]>0)==ncol(y)),"没有所有样本均为正的保留基因，ratio 归一化不适用")
  list(y=y,m=m,X=X,df=df,formula=f,keep=keep,index=index)
}
