cat("version\t",R.version.string,"\n",sep="")
for(k in c("DESeq2","SummarizedExperiment","S4Vectors","clusterProfiler","ggplot2","ggrepel","patchwork","svglite","jsonlite","digest","systemfonts","scales"))
  cat(k,"\t",tryCatch(as.character(getNamespaceVersion(loadNamespace(k))),error=function(e)"missing"),"\n",sep="")
cat("cairo\t",if(capabilities("cairo")) "ok" else "missing","\n",sep="")
