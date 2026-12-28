# Render only from validated numerical outputs. No fitting, imputation or label inference.
suppressPackageStartupMessages({library(ggplot2);library(ggrepel);library(patchwork)})
args <- commandArgs(TRUE)
stopifnot(length(args)==3)
plan <- jsonlite::read_json(args[1])
base <- dirname(args[1])
cfg <- jsonlite::read_json(args[2],simplifyVector=TRUE)
out <- args[3]
stopifnot(dir.create(out,recursive=TRUE,showWarnings=FALSE))
stopifnot(cfg$dpi>=300,cfg$base_pt>=7,cfg$heatmap_genes>=2,cfg$terms_per_direction>=1)
font <- cfg$font
if(!font %in% c("sans","serif","mono") && !any(tolower(systemfonts::system_fonts()$family)==tolower(font)))
  stop("Configured font unavailable. Select an installed family.")
C <- cfg$colors
direction <- unlist(C[c("down","other","unclassified","up")])
group <- setNames(c(C$treatment,C$control),unlist(plan$contrast))
readtab <- function(f) read.delim(f,quote="",check.names=FALSE,comment.char="",colClasses="character",fileEncoding="UTF-8-BOM")
number <- function(x) as.numeric(x)
tsv <- function(d,file) write.table(d,file,sep="\t",row.names=FALSE,quote=FALSE,fileEncoding="UTF-8")
theme_set(theme_minimal(base_family=font,base_size=cfg$base_pt)+theme(
  text=element_text(colour=C$ink),axis.text=element_text(colour=C$ink),
  panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#E6EBEE",linewidth=.28),
  plot.title.position="plot",plot.caption.position="plot",
  plot.title=element_text(face="bold",size=rel(1.42),margin=margin(b=4)),
  plot.subtitle=element_text(colour="#465F70",margin=margin(b=10)),
  plot.caption=element_text(colour="#465F70",hjust=0,margin=margin(t=9)),
  legend.position="bottom",legend.title=element_text(face="bold"),
  plot.margin=margin(13,17,12,14),strip.text=element_text(face="bold",hjust=0)))
index <- list()
savefig <- function(plot,k,type,n,src) {
  id <- paste0(k,"_",type)
  dim <- cfg$sizes[[type]]
  if(is.null(dim)) dim <- c(cfg$width_mm,cfg$height_mm)
  w <- dim[1]/25.4; h <- dim[2]/25.4
  for (ext in c("pdf","svg","png")) {
    path <- file.path(out,paste0(id,".",ext))
    if(ext=="pdf") cairo_pdf(path,width=w,height=h,family=font,bg="white",fallback_resolution=cfg$dpi)
    if(ext=="svg") svglite::svglite(path,width=w,height=h,bg="white")
    if(ext=="png") png(path,width=w,height=h,units="in",res=cfg$dpi,type="cairo",bg="white")
    tryCatch(print(plot),finally=dev.off())
  }
  index[[id]] <<- data.frame(id=id,comparison=k,type=type,items=n,source=src,width_mm=dim[1],height_mm=dim[2],dpi=cfg$dpi)
  message(id,"  ",n)
}
getmatrix <- function(d,ids) {
  stopifnot(setequal(names(d)[-1],ids),!anyDuplicated(d[[1]]))
  a <- as.matrix(d[,ids,drop=FALSE]);storage.mode(a) <- "double";rownames(a) <- d[[1]]
  stopifnot(all(is.finite(a)));a
}
hm <- theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1))
sets <- list()
for (s in plan$sets) {
  key <- s$key
  folder <- file.path(base,s$standard)
  getfile <- function(name) readtab(file.path(folder,paste0(name,".tsv")))
  log <- jsonlite::read_json(file.path(folder,"analysis_parameters.json"))
  stopifnot(log$status=="completed",identical(unlist(log$contrast)[2:3],unlist(plan$contrast)))
  met <- getfile("validated_metadata")
  ids <- met$sample_id
  extra <- setdiff(unique(met$condition),names(group))
  if(length(extra)) group <- c(group,setNames(hcl.colors(length(extra),"Dark 3"),extra))
  stopifnot(!anyDuplicated(ids),setequal(met$condition,names(group)))
  cap <- paste(key,"   /   ",paste(unlist(plan$contrast),collapse=" vs "))
  pc <- getfile("pca");pv <- number(getfile("pca_variance")$percent)
  stopifnot(setequal(pc$sample_id,ids),nrow(pc)==length(ids))
  pc$condition <- met$condition[match(pc$sample_id,ids)]
  g <- ggplot(pc,aes(number(PC1),number(PC2),colour=condition))+
    geom_point(aes(shape=condition),size=3.2)+
    geom_text_repel(aes(label=sample_id),seed=11,max.overlaps=Inf,colour=C$ink,
      family=font,size=cfg$base_pt*.31,box.padding=.55,point.padding=.35,min.segment.length=0)+
    scale_colour_manual(values=group,name=NULL)+scale_shape_manual(values=setNames(rep(c(17,16,15,18,3,4),length.out=length(group)),names(group)),name=NULL)+
    scale_x_continuous(expand=expansion(mult=.17))+scale_y_continuous(expand=expansion(mult=.14))+
    labs(title="Principal component analysis",subtitle=cap,x=sprintf("PC1 (%.1f%%)",pv[1]),y=sprintf("PC2 (%.1f%%)",pv[2]),
         caption=paste("Variance-stabilized counts   /  ",length(ids),"samples   /  ",nrow(getfile("pca_features")),"variable genes"))
  savefig(g,key,"PCA",nrow(pc),"pca.tsv + pca_variance.tsv + validated_metadata.tsv")
  v <- getmatrix(getfile("vst"),ids)
  corrs <- getmatrix(getfile("sample_correlation"),ids)
  stopifnot(setequal(rownames(corrs),ids),max(abs(corrs[ids,ids]-cor(v)))<1e-8)
  mat <- corrs[ids,ids]
  long <- function(x) {
    a <- expand.grid(y=rownames(x),x=colnames(x),stringsAsFactors=FALSE)
    a$y <- factor(a$y,levels=rev(rownames(x)));a$x <- factor(a$x,levels=colnames(x));a$value <- as.numeric(x);a
  }
  d <- long(mat)
  g <- ggplot(d,aes(x,y,fill=value))+geom_tile(colour="white",linewidth=.35)+
    scale_fill_gradient(low="#F2F7F7",high="#125571",name="Pearson r",limits=range(mat))+
    coord_fixed()+hm+labs(title="Sample correlation",subtitle=cap,x=NULL,y=NULL,
      caption="Pearson correlation across retained genes   /   VST   /   Local colour range")
  if(length(ids)<=14) g <- g+geom_text(aes(label=sprintf("%.2f",value),colour=value>mean(range(mat))),
    size=cfg$base_pt*.24,family=font)+scale_colour_manual(values=c("FALSE"=C$ink,"TRUE"="white"),guide="none")
  savefig(g,key,"correlation",nrow(d),"sample_correlation.tsv + vst.tsv")
  y <- getmatrix(getfile("normalized_counts"),ids)
  stopifnot(identical(rownames(y),rownames(v)),all(y>=0))
  den <- do.call(rbind,lapply(seq_along(ids),function(i){
    a <- log2(1+y[,i])
    de <- density(a,from=0,to=max(log2(1+max(y))),n=512)
    data.frame(sample=ids[i],condition=met$condition[i],x=de$x,density=de$y,bandwidth=de$bw)
  }))
  tsv(den,file.path(out,paste0(key,"_density.tsv")))
  g <- ggplot(den,aes(x,density,group=sample,colour=condition))+geom_line(linewidth=.55,alpha=.85)+
    scale_colour_manual(values=group,name=NULL)+labs(title="Expression distributions",subtitle=cap,
    x="log2 (normalized count + 1)",y="Density",caption=sprintf("One density curve per sample   /   %s retained genes   /   Gaussian kernel",nrow(y)))
  savefig(g,key,"distribution",length(ids),"normalized_counts.tsv")
  de <- getfile("differential_expression")
  de$x <- number(de$log2FoldChange); de$q <- number(de$padj); de$mu <- number(de$baseMean)
  stopifnot(!anyDuplicated(de$gene_id),setequal(de$gene_id[de$status!="low_count"],rownames(v)))
  de <- de[order(de$direction %in% c("up","down")),]
  sets[[key]] <- de$gene_id[de$direction %in% c("up","down")]
  if(length(plan$sets)==1 && isTRUE(s$complete_significant_list) && !is.null(s$author)) {
    a <- readtab(file.path(base,s$author))
    if(!anyDuplicated(a$gene_id) && all(a$gene_id %in% de$gene_id) &&
       length(s$paper_up)==1 && length(s$paper_down)==1 &&
       sum(number(a$log2fc)>0)==s$paper_up && sum(number(a$log2fc)<0)==s$paper_down) {
      sets <- list(Paper=a$gene_id,Reanalysis=sets[[key]])
    }
  }
  alpha <- log$plan$alpha;lfc <- log$plan$abs_log2fc
  threshold <- sprintf("Adjusted P %s %s   /   |log2 FC| %s %s",if(identical(log$plan$p_op,"<=")) "<=" else "<",alpha,if(identical(log$plan$fc_op,">")) ">" else ">=",lfc)
  points <- function() list(geom_point(size=cfg$point_mm,alpha=.63,shape=16),
     scale_colour_manual(name=NULL,values=direction,labels=c(down="Down",up="Up",other="Other",unclassified="No adjusted P")),
     guides(colour=guide_legend(override.aes=list(alpha=1,size=2.3))))
  w <- de[is.finite(de$x)&is.finite(de$q),]
  if(nrow(w)) {
    stopifnot(all(w$q>=0 & w$q<=1))
    floor <- min(c(1,w$q[w$q>0]))/10
    w$score <- -log10(pmax(w$q,floor))
    if(floor==0) w$score[w$q==0] <- max(c(0,w$score[w$q>0]))+1
    g <- ggplot(w,aes(x,score,colour=direction))+points()+
       geom_vline(xintercept=c(-lfc,lfc),linetype=2,linewidth=.3,colour=C$ink)+
       geom_hline(yintercept=-log10(alpha),linetype=2,linewidth=.3,colour=C$ink)+
       labs(title="Volcano plot",subtitle=cap,x="log2 fold change",y="-log10 (adjusted P)",
        caption=sprintf("%s   /   %d plotted   /   %d unavailable",threshold,nrow(w),nrow(de)-nrow(w)))
    if(any(w$q==0))g <- g+geom_point(data=w[w$q==0,],shape=17,size=1.6)
    savefig(g,key,"volcano",nrow(w),"differential_expression.tsv: finite log2FC and padj")
  }
  m <- de[is.finite(de$x)&is.finite(de$mu)&de$mu>0,]
  g <- ggplot(m,aes(mu,x,colour=direction))+points()+scale_x_log10(labels=scales::label_number(big.mark=","))+
    geom_hline(yintercept=0,linewidth=.3)+geom_hline(yintercept=c(-lfc,lfc),linetype=2,linewidth=.3)+
    labs(title="MA plot",subtitle=cap,x="Mean normalized count (log scale)",y="log2 fold change",
         caption=sprintf("Unshrunk effects   /   %d plotted   /   %d unavailable",nrow(m),nrow(de)-nrow(m)))
  savefig(g,key,"MA",nrow(m),"differential_expression.tsv: positive baseMean and finite log2FC")
  h <- de[de$direction %in% c("down","up"),]
  select <- head(h$gene_id[order(h$q,-abs(h$x),h$gene_id)],cfg$heatmap_genes)
  if(length(select)>=2) {
    z <- t(scale(t(v[select,,drop=FALSE])))
    stopifnot(all(is.finite(z)))
    z <- z[hclust(dist(z),method="complete")$order,,drop=FALSE]
    tsv(data.frame(gene_id=rownames(z),z,check.names=FALSE),file.path(out,paste0(key,"_heatmap.tsv")))
    g <- ggplot(long(z),aes(x,y,fill=value))+geom_tile(colour="white",linewidth=.2)+
      scale_fill_gradient2(name="Row z",low=C$lo,mid=C$mid,high=C$hi,midpoint=0,limits=c(-1,1)*max(abs(z)))+
      hm+labs(title="Differentially expressed genes",subtitle=cap,x=NULL,y=NULL,
       caption=sprintf("Top %d by adjusted P   /   Row-standardized VST   /   Complete-linkage clustering",length(select)))
    savefig(g,key,"heatmap",length(select),"vst.tsv + differential_expression.tsv")
  }

  if (!is.null(plan$enrichment)) for(db in c("GO","KEGG")) {
    path <- file.path(base,plan$enrichment,key,db)
    if(!file.exists(file.path(path,"audit.json")))next
    audit <- jsonlite::read_json(file.path(path,"audit.json"))
    if(audit$status!="completed")next
    stopifnot(audit$input_sha256[["differential_expression.tsv"]]==digest::digest(
      readBin(file.path(folder,"differential_expression.tsv"),"raw",n=file.size(file.path(folder,"differential_expression.tsv"))),algo="sha256",serialize=FALSE))
    d <- do.call(rbind,lapply(c("up","down"),function(dr){
      dd <- readtab(file.path(path,paste0(dr,".tsv")))
      dd <- dd[dd$significant=="TRUE",]
      dd <- head(dd[order(number(dd$padj),dd$term_id),],cfg$terms_per_direction)
      if(!nrow(dd))return(NULL)
      dd$direction <- dr
      dd
    }))
    if(!nrow(as.data.frame(d)))next
    d$category <- factor(d$direction,levels=c("up","down"),labels=c("Up","Down"))
    d$ratio <- number(d$k)/number(d$n)
    d$y <- factor(seq_len(nrow(d)),levels=rev(seq_len(nrow(d))))
    desc <- d$term_name
    short <- ifelse(nchar(desc)>48,paste0(substr(desc,1,45),"..."),desc)
    txt <- setNames(paste0(short,"  [",d$term_id,"]"),seq_len(nrow(d)))
    tsv(d,file.path(out,paste0(key,"_",db,"_points.tsv")))
    g <- ggplot(d,aes(ratio,y,size=number(k),colour=-log10(number(padj))))+
      geom_point(alpha=.94)+facet_grid(category~.,scales="free_y",space="free_y")+
      scale_y_discrete(labels=txt)+scale_x_continuous(labels=scales::label_percent(accuracy=.1),expand=expansion(mult=.13))+
      scale_size_continuous(name="Hits",range=c(2,6),breaks=scales::breaks_pretty(3))+
      scale_colour_gradient(name="-log10 (BH P)",low="#266A94",high="#B72F14")+
      theme(axis.text.y=element_text(size=cfg$base_pt*.81),panel.spacing.y=grid::unit(4,"mm"),
            strip.text.y=element_text(angle=270,hjust=.5),strip.background=element_rect(fill="#F0F4F6",colour=NA))+
      labs(title=paste(db,"enrichment"),subtitle=cap,x="Gene ratio (hits / annotated foreground)",y=NULL,
           caption=sprintf("Up to %d terms per direction   /   BH-adjusted P < %s   /   Background: %d annotated genes",
           cfg$terms_per_direction,audit$parameters$alpha,audit$up$effective_background))
    savefig(g,key,db,nrow(d),paste(db,"up.tsv + down.tsv"))
  }
}
if(length(sets)>=2 && length(unique(unlist(sets)))) {
  ids <- sort(unique(unlist(sets)))
  mat <- do.call(cbind,lapply(sets,function(a) as.integer(ids %in% a)))
  patterns <- apply(mat,1,paste0,collapse="")
  tt <- sort(table(patterns),decreasing=TRUE)
  tsv(data.frame(gene_id=ids,mat,pattern=patterns,check.names=FALSE),file.path(out,"sets.tsv"))
  h <- data.frame(id=seq_along(tt),n=as.numeric(tt))
  dots <- do.call(rbind,lapply(h$id,function(j) data.frame(id=j,row=rev(seq_along(sets)),on=as.integer(strsplit(names(tt)[j],"")[[1]]))))
  bars <- ggplot(h,aes(id,n))+geom_col(width=.54,fill="#24687A")+
    geom_text(aes(label=format(n,big.mark=",",trim=TRUE)),vjust=-.45,fontface="bold",family=font,size=3.5)+
    scale_y_continuous(expand=expansion(mult=c(0,.17)))+
    scale_x_continuous(limits=c(.5,nrow(h)+.5),expand=c(0,0))+
    labs(x=NULL,y="Genes",title="Exclusive intersections",subtitle="Significant genes   /   Both directions combined")+
    theme(axis.text.x=element_blank(),panel.grid.major.x=element_blank(),plot.margin=margin(12,16,1,14))
  bottom <- ggplot(dots,aes(id,row))+geom_point(colour="#DCE3E7",size=4)+
    geom_line(data=subset(dots,on==1),aes(group=id),colour=C$ink,linewidth=.7)+
    geom_point(data=subset(dots,on==1),colour=C$ink,size=4)+
    scale_x_continuous(limits=c(.5,nrow(h)+.5),expand=c(0,0))+
    scale_y_continuous(breaks=seq_along(sets),labels=rev(paste0(names(sets),"   ",format(lengths(sets),big.mark=",",trim=TRUE))),
       expand=expansion(add=.5))+labs(x=NULL,y=NULL,caption="Filled dots mark membership. Left labels show total set sizes.")+
    theme(axis.text.x=element_blank(),panel.grid.major.x=element_blank(),plot.margin=margin(0,16,12,14))
  savefig((bars/bottom)+plot_layout(heights=c(3,1.1)),"all","upset",length(ids),if(length(plan$sets)==1) "author and Standard significant genes" else "significant genes from each comparison")
}
tsv(do.call(rbind,index),file.path(out,"index.tsv"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
