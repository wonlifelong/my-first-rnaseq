# Run explicitly with Rscript --vanilla scripts/install.R [--standard].
args <- commandArgs(trailingOnly=TRUE)
if(length(args) && !identical(args,"--standard")) stop("Use --standard or omit the flag for all analysis dependencies.")
options(repos=c(CRAN="https://cloud.r-project.org"))
packages <- c("DESeq2","SummarizedExperiment","S4Vectors","jsonlite")
if(!length(args)) packages <- c(packages,"clusterProfiler","ggplot2","ggrepel","patchwork","svglite","digest","systemfonts","scales")
missing_packages <- function() packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
need <- missing_packages()
if(length(need)) {
  if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager")
  if(!requireNamespace("BiocManager",quietly=TRUE)) stop("Cannot install BiocManager. Check the CRAN connection and writable library.")
  BiocManager::install(need,ask=FALSE,update=FALSE)
}
missing <- missing_packages()
if(length(missing)) stop("Missing R packages: ",paste(missing,collapse=", "))
print(vapply(packages,function(p) as.character(packageVersion(p)),character(1)))
