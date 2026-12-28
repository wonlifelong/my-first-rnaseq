suppressPackageStartupMessages(library(ggplot2))
p <- jsonlite::read_json("plan.json")
z <- jsonlite::read_json("plot.json")
writeLines(capture.output(sessionInfo()), "session.txt")
subtitle <- if (is.null(p$contrast)) "Direction unresolved" else
  paste(p$contrast$numerator, "vs", p$contrast$denominator)
pal <- c(up="#C74F24",down="#186897",other="#A7B5BC",unclassified="#879EA9")
style <- theme_minimal(base_size=13) + theme(
  panel.grid.minor=element_blank(), plot.title=element_text(face="bold",size=20),
  plot.subtitle=element_text(color="#425866",margin=margin(b=15)),
  plot.caption=element_text(color="#425866",hjust=0,margin=margin(t=12)),
  plot.margin=margin(20,28,20,22), legend.position="bottom",
  axis.title=element_text(color="#243C49"), text=element_text(color="#19374A"))
bars <- data.frame()
for (k in c("authors","rules")) {
  a <- z$counts[[k]]
  if (a$unclassified==z$n) next
  bars <- rbind(bars,data.frame(basis=if(k=="authors") "Author labels" else "Fixed criteria",
     state=c("down","up"),n=c(a$down,a$up)))
}
if (nrow(bars)>0) {
  bars$state <- factor(bars$state,levels=c("down","up"))
  g <- ggplot(bars,aes(state,n,fill=state)) +
    geom_col(width=.55) + geom_text(aes(label=n),vjust=-.5,size=5,fontface="bold") +
    facet_wrap(~basis) + scale_fill_manual(values=pal,guide="none") +
    scale_y_continuous(limits=c(0,max(1,bars$n)*1.18),expand=c(0,0)) +
    labs(title="Differential expression",subtitle=subtitle,
      caption=paste("Table scope:",p$scope,"  /  Unique genes:",z$n),x=NULL,y="Genes") + style +
    theme(panel.grid.major.x=element_blank(),strip.text=element_text(face="bold"))
  ggsave("counts.png",g,width=8,height=4.9,dpi=160,bg="white")
}
if (z$plot$volcano) {
  d <- read.delim("genes.tsv",fileEncoding="UTF-8-BOM",quote="",colClasses="character",
                  check.names=FALSE,comment.char="")
  d <- subset(d,!is.na(y) & y!="")
  d$x <- as.numeric(d$log2fc)
  d$y <- as.numeric(d$y)
  d$state <- if (is.null(p$rule)) d$authors else d$rules
  d$state[d$state=="missing"] <- "unclassified"
  d <- d[order(d$state %in% c("down","up")),]
  g <- ggplot(d,aes(x,y)) + style +
    scale_y_sqrt(breaks=sort(unique(c(0,1,5,10,25,pretty(c(0,max(d$y)),6))))) +
    scale_colour_manual(values=pal,name=NULL) +
    scale_shape_manual(values=c("0"=16,"1"=17),labels=c("reported","zero (display floor)"),name=NULL) +
    labs(title="Volcano plot",subtitle=subtitle,x=paste("log2 fold change  / ",subtitle),
     y=paste0("-log10(",z$plot$probability,")"),
     caption=paste("Full table   /   Plotted:",nrow(d),"of",z$n,"  /   Square-root spacing on y-axis"))
  if (!is.null(p$rule) && !is.null(p$contrast)) {
    g <- g + geom_vline(xintercept=c(-1,1)*as.numeric(p$rule$abs_log2fc),linetype=2,colour="#59747D")
    if(as.numeric(p$rule$p)>0) g <- g + geom_hline(yintercept=-log10(as.numeric(p$rule$p)),linetype=2,colour="#59747D")
  }
  g <- g + geom_point(aes(colour=state,shape=zero),size=1.2,alpha=.68)
  ggsave("volcano.png",g,width=8.4,height=6.2,dpi=160,bg="white")
}
if (z$plot$ranked) {
  d <- read.delim("genes.tsv",fileEncoding="UTF-8-BOM",quote="",colClasses="character",
                  check.names=FALSE,comment.char="")
  d <- subset(d,!is.na(log2fc) & log2fc!="")
  d$x <- as.numeric(d$log2fc)
  d <- d[order(d$x),]
  d$id <- seq_len(nrow(d))
  d$state <- if (all(d$authors=="unclassified")) d$rules else d$authors
  d$state[d$state=="missing"] <- "unclassified"
  g <- ggplot(d,aes(id,x,colour=state)) + style +
    geom_hline(yintercept=0,colour="#81999D",linetype=2) + geom_point(size=1.6) +
    scale_colour_manual(values=pal,name=NULL) +
    labs(title="Ranked effects", subtitle=subtitle,x="Rank within supplied rows",y="log2 fold change",
      caption=paste("Scope:",p$scope," / Plotted:",nrow(d),"of",z$n," / Colour:",
      if (all(d$authors=="unclassified")) "fixed criteria or unclassified" else "author labels"))
  ggsave("ranked.png",g,width=8,height=5,dpi=160,bg="white")
}
