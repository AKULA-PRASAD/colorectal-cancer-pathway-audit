suppressMessages({library(sigQC); library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE); ds <- args[1]
HH <- "/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"
X <- as.matrix(read.csv(sprintf("%s/gene_matrix_%s.csv",HH,ds), row.names=1, check.names=FALSE))
hall <- fromJSON(file.path(HH,"hallmark50.json"))
gene_sigs_list <- lapply(hall, function(g){ g<-g[g %in% rownames(X)]; matrix(g, ncol=1) })
names(gene_sigs_list) <- gsub("HALLMARK_","",names(hall))
mRNA <- setNames(list(X), ds)
out_dir <- file.path(HH, paste0("sigqc_sweep_",ds)); dir.create(out_dir, showWarnings=FALSE)
cat("sigQC sweep", ds, ":", nrow(X),"x",ncol(X), "n_sigs", length(gene_sigs_list), "\n")
res <- try(make_all_plots(gene_sigs_list=gene_sigs_list, mRNA_expr_matrix=mRNA,
                          names_sigs=names(gene_sigs_list), names_datasets=ds,
                          out_dir=out_dir, showResults=FALSE, doNegativeControl=FALSE), silent=TRUE)
cat("=== SIGQC SWEEP DONE", ds, "ok:", !inherits(res,"try-error"), "===\n")
