# Explicit opt-in; installs CRAN packages needed only for the offline plot workflow.
pkgs <- c("data.table","ggplot2","ggrepel","patchwork","pROC","scales","igraph")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing,repos="https://cloud.r-project.org")
print(sapply(pkgs,function(p)as.character(packageVersion(p))))
