source("scripts/enrichment.R",encoding="UTF-8")
# All identifiers and values below are synthetic test inputs.
p <- list(database="GO",species="synthetic",id_type="mock",version="test",annotation_release="test",
  source_manifest="source.json",term2gene="t.tsv",sha256="test",background="tested",correction="BH",alpha=.05,min_size=2,max_size=4)
reject <- function(label,x){
  msg <- tryCatch({force(x);NULL},error=conditionMessage)
  if (is.null(msg)) stop(label)
  cat("PASS blocked",label,msg,"\n")
}
check_config(p,"synthetic","mock")
reject("species",check_config(p,"wrong","mock"))
reject("namespace",check_config(p,"synthetic","bad"))
reject("version",check_config(modifyList(p,list(version="unknown")),"synthetic","mock"))
reject("background",check_config(modifyList(p,list(background="all")),"synthetic","mock"))
reject("method",check_config(modifyList(p,list(correction="none")),"synthetic","mock"))
g <- paste0("mock",1:20)
t <- data.frame(term_id=rep(sprintf("GO:%07d",1:6),c(3,4,3,4,5,1)),gene_id=g,domain="BP",term_name="synthetic")
t <- rbind(t,t[1,],transform(t[1,],gene_id="outside"))
a <- check_ann(t,p)
stopifnot(nrow(a)==21)
reject("conflicting label",check_ann(rbind(t,transform(t[1,],term_name="other")),p))
reject("wrong organism code",check_ann(transform(t,term_id="ath00010",domain="PATHWAY"),modifyList(p,list(database="KEGG",organism_code="gmx"))))
reject("query outside",ora(a,g,"outside",p))
d <- data.frame(gene_id=g,log2FoldChange=c(2,-2,rep(0,18)),padj=c(.01,.01,rep(.9,17),NA_character_),
  status=c(rep("tested",19),"independent_filter"),direction=c("up","down",rep("other",17),"unclassified"))
d$padj[20] <- "NA"
audit <- list(mode="Standard",status="completed",plan=list(alpha=.05,abs_log2fc=1),summary=list(tested=19,up=1,down=1),filter=list(input=20))
stopifnot(sum(check_de(d,audit,d[1:2,]))==19)
boundary <- d
boundary$padj[1] <- "0.05"
boundary$log2FoldChange[1] <- 1
incl <- audit
incl$plan$p_op <- "<="
incl$plan$fc_op <- ">="
stopifnot(sum(check_de(boundary,incl,boundary[1:2,]))==19)
reject("exclusive probability",check_de(boundary,audit,boundary[1:2,]))
incl$plan$fc_op <- ">"
reject("exclusive fold",check_de(boundary,incl,boundary[1:2,]))
reject("wrong sign",check_de(transform(d,direction="up"),audit,d[1:2,]))
reject("missing gene",check_de(d,audit,d[1,]))
reject("duplicate",check_de(rbind(d,d[1,]),audit,d[1:2,]))
stopifnot(ora(a,g,character(),p)$stats$status=="no_foreground",
          ora(a,"unmapped","unmapped",p)$stats$status=="no_background",
          ora(a,g,g[20],p)$stats$status=="no_tests")
z <- ora(a,c(g,"mock1.1"),c(g[1:4],"mock1.1"),p)
stopifnot(z$stats$effective_background==20,z$stats$effective_foreground==4,
          z$stats$tested==2,z$stats$eligible_sets==4,z$stats$verified)
expected <- c(choose(17,1)/choose(20,4),1-choose(16,4)/choose(20,4))
stopifnot(isTRUE(all.equal(z$table$pvalue,expected)),isTRUE(all.equal(z$table$padj,c(2*expected[1],expected[2]))))
stopifnot(ora(a,g,g[c(1,4)],p)$stats$significant==0)
cat("PASS synthetic checks plus real clusterProfiler/choose verification, separate zero and missing outcomes\n")
edge <- p
edge$alpha <- min(z$table$padj)
stopifnot(ora(a,g,g[1:4],edge)$stats$significant==0)
edge$fdr_op <- "<="
stopifnot(ora(a,g,g[1:4],edge)$stats$significant==1)
