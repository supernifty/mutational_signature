# Exercise the upstream preparation function's coordinate arithmetic on a
# small public hg38 reference block. Only the twobit sequence provider is
# replaced; GRanges construction and preparation arithmetic run unchanged.
# Usage: Rscript verify_indel89_prepare.R auxiliary_functions.R reference.txt input.tsv output.tsv
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4)
source(args[1])
rewrite <- function(expr) {
  if (!is.call(expr)) return(expr)
  if (identical(expr[[1]], quote(BSgenome::getSeq))) {
    return(substitute(fixture_getSeq(genomeSeq, RANGES),list(RANGES=expr[[3]])))
  }
  as.call(lapply(as.list(expr),rewrite))
}
body(prepare.indel.df_tabversion) <- rewrite(body(prepare.indel.df_tabversion))
fixture_getSeq <- function(sequence,ranges) substring(sequence,IRanges::start(ranges),IRanges::end(ranges))
sequence <- paste(readLines(args[2]),collapse="")
input <- read.delim(args[3],stringsAsFactors=FALSE)
output <- prepare.indel.df_tabversion(input,sequence,"hg38")
output$id <- input$id
write.table(output,args[4],sep="\t",quote=FALSE,row.names=FALSE)
