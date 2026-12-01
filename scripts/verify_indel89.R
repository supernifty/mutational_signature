# Development oracle for the Python implementation; R is not a runtime dependency.
# Usage: TMPDIR=<workspace temporary directory> Rscript scripts/verify_indel89.R \
#          <extracted pinned indelsig.tools.lib source> input.tsv output.tsv
# Source release: 4e665b0d356c1b886c38392edd9a6a426f5f6f18 / Zenodo 14906117.
# Requires Rcpp, Biostrings and stringr, but no downloaded BSgenome.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
source_dir <- args[1]
source_file <- function(name,subdir) {
  flat <- file.path(source_dir,name)
  if (file.exists(flat)) flat else file.path(source_dir,subdir,name)
}
cpp_file <- source_file("code.cpp","src")
cpp <- readChar(cpp_file,file.info(cpp_file)$size)
# Upstream reads past the end on a terminal partial unit. Guard that access;
# retain comparator/coverage/assignment logic unchanged. This is a documented
# safety patch, not a Python-derived reimplementation of the oracle.
cpp <- sub("equal_unit = equal_unit & (*i == *j);",
           "if (i == str2_end) { equal_unit = false; break; } equal_unit = equal_unit & (*i == *j);",
           cpp, fixed=TRUE)
Rcpp::sourceCpp(code=cpp, cacheDir=tempdir())
source(source_file("single_file_scott.R","R"))
source(source_file("indel_classification.R","R"))
source(source_file("indel_highspecific.R","R"))
x <- read.delim(args[2], stringsAsFactors=FALSE, check.names=FALSE)
df <- data.frame(id=x$id, REF=x$ref, ALT=x$alt, indel.type=x$kind,
                 indel.length=nchar(x$change), change=x$change,
                 slice5=x$slice5, slice3=x$slice3, stringsAsFactors=FALSE)
df$change_pyr <- df$change
df$slice5_pyr <- df$slice5
df$slice3_pyr <- df$slice3
for (base in c("A","G")) {
  index <- df$change == base
  df$change_pyr[index] <- ifelse(base=="A","T","C")
  df$slice5_pyr[index] <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(df$slice3[index])))
  df$slice3_pyr[index] <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(df$slice5[index])))
}
df <- segment_indels(df)
df$mh_length <- pmin(df$indel.length-df$spacer_length,nchar(df$prime3_rep))
classified <- assign_channels_m5(df)
filtered <- indel_highspecific(classified)
df$channel <- filtered$type_4[match(df$id,filtered$id)]
cols <- c("id","unit","unit_length","internal_reps","spacer_length",
          "prime3_reps","original_reps","mh_length","channel")
write.table(df[,cols], args[3], sep="\t", quote=FALSE, row.names=FALSE, na="")
