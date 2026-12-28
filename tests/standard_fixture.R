# Synthetic fixture only. No public accession or biological finding.
make_fixture <- function(folder) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  set.seed(2381)
  id <- sprintf("S%02d",1:12)
  m <- data.frame(sample_id=id,condition=rep(c("control","treated"),each=6),
    bio_unit=paste0("plant",1:12),replicate_type="biological",batch=rep(c("A","B"),6))
  base <- exp(runif(1200,log(10),log(600)))
  effect <- rep(c(3,-3,0),c(60,60,1080))
  mu <- outer(base,rep(1,12))*2^(outer(effect,as.numeric(m$condition=="treated"))+
    outer(rep(c(1,0),c(340,860)),as.numeric(m$batch=="B")))
  y <- matrix(rnbinom(length(mu),mu=mu,size=8),nrow(mu),dimnames=list(sprintf("sim%04d",1:1200),id))
  y[1199:1200,] <- 0
  y[1199,1] <- 9
  y[1198,] <- c(10,10,rep(0,10))
  d <- data.frame(gene_id=rownames(y),y)
  p <- list(data_type="raw_counts",source="Synthetic integer reads, seed 2381",design="batch",
    control="control",treatment="treated",replicate_source="Synthetic independent units",
    min_count=10,min_samples=2,alpha=0.05,abs_log2fc=1,threshold_source="Synthetic test preset",
    shrink="normal",fit_type="parametric",assignment_source="Synthetic design key",synthetic=TRUE)
  save_table <- function(x,n) write.table(x,file.path(folder,n),sep="\t",row.names=FALSE,quote=FALSE)
  save_table(d,"counts.tsv")
  save_table(m[12:1,],"metadata.tsv")
  save_table(m[,1:2],"assignment.tsv")
  jsonlite::write_json(p,file.path(folder,"plan.json"),pretty=TRUE,auto_unbox=TRUE)
  list(d=d,m=m,p=p)
}
