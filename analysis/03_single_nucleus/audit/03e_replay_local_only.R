args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
original_script <- args[1]; input_h5 <- args[2]; output <- args[3]
stopifnot(dir.exists(input_h5), file.exists(file.path(input_h5,'GSE113165_series_matrix.txt.gz')))
stopifnot(all(vapply(c('Matrix','data.table','dplyr','hdf5r'), requireNamespace, logical(1), quietly=TRUE)))
exprs <- parse(original_script, encoding='UTF-8')
env <- new.env(parent=globalenv())
for (ex in exprs) {
  lhs <- if (is.call(ex) && identical(ex[[1]], as.name('<-')) && is.symbol(ex[[2]])) as.character(ex[[2]]) else ''
  if (lhs=='H5_DIR') {env$H5_DIR <- input_h5; next}
  if (lhs=='OUT_DIR') {env$OUT_DIR <- output; next}
  if (lhs=='download_if_missing') {
    env$download_if_missing <- function(gsm,donor,dest_dir) {
      f <- file.path(dest_dir,sprintf('%s_%s_filtered_feature_bc_matrix.h5',gsm,donor)); stopifnot(file.exists(f),file.info(f)$size>100000); f
    }; next
  }
  eval(ex, env)
}
