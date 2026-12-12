## sigQC side of the head-to-head.
## Real GSE39582 gene-level matrix; frozen 198-gene Hallmark EMT signature; random 198-gene negative controls.
## Runs the actual sigQC::make_all_plots, then reports sigQC's QC metrics for EMT vs random.
suppressMessages({library(sigQC); library(jsonlite)})
set.seed(20261108)
HH <- "/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"

X <- as.matrix(read.csv(file.path(HH,"gene_matrix.csv"), row.names=1, check.names=FALSE))
cat("expr genes x samples:", nrow(X), "x", ncol(X), "\n")
emt <- fromJSON(file.path(HH,"emt_members.json"))
emt <- emt[emt %in% rownames(X)]
cat("EMT genes present:", length(emt), "\n")

## random negative-control signatures of equal size (sigQC's recommended comparison)
R <- 20
rand <- lapply(1:R, function(i) sample(rownames(X), length(emt)))
names(rand) <- paste0("RAND", sprintf("%02d", 1:R))

gene_sigs_list <- c(list(EMT = matrix(emt, ncol=1)),
                    lapply(rand, function(g) matrix(g, ncol=1)))
mRNA <- list(GSE39582 = X)

out_dir <- file.path(HH, "sigqc_out"); dir.create(out_dir, showWarnings=FALSE)
cat("running sigQC::make_all_plots ...\n")
res <- try(make_all_plots(gene_sigs_list = gene_sigs_list,
                          mRNA_expr_matrix = mRNA,
                          names_sigs = names(gene_sigs_list),
                          names_datasets = "GSE39582",
                          out_dir = out_dir,
                          showResults = FALSE,
                          doNegativeControl = FALSE), silent=TRUE)
cat("make_all_plots class:", class(res), "\n")

## --- sigQC's core QC metrics, computed directly from its definitions, EMT vs random ---
## (expression rank, variability rank, coherence = PC1 variance explained, scoring-method agreement)
gene_med   <- apply(X, 1, median)
gene_mad   <- apply(X, 1, mad)
expr_rank  <- rank(gene_med)/length(gene_med)   # 0..1, higher = more expressed than other genes
var_rank   <- rank(gene_mad)/length(gene_mad)

metrics <- function(genes){
  g <- genes[genes %in% rownames(X)]
  sub <- X[g,,drop=FALSE]
  # coherence: fraction of variance explained by PC1 of signature genes (sigQC 'autocor'/compactness)
  pc <- prcomp(t(scale(t(sub))), center=TRUE, scale.=FALSE)
  pc1 <- (pc$sdev[1]^2)/sum(pc$sdev^2)
  # scoring-method agreement: mean-score vs median-score vs PC1-score across samples
  z <- t(scale(t(sub)))
  s_mean <- colMeans(z); s_med <- apply(z,2,median); s_pc1 <- pc$x[,1]
  agree <- median(c(cor(s_mean,s_med,method="spearman"),
                    abs(cor(s_mean,s_pc1,method="spearman")),
                    abs(cor(s_med,s_pc1,method="spearman"))))
  c(expr=median(expr_rank[g]), var=median(var_rank[g]), coherence_pc1=pc1, scoring_agreement=agree, n=length(g))
}

emt_m  <- metrics(emt)
rand_m <- sapply(rand, metrics)
summ <- function(x) c(mean=mean(x), lo=quantile(x,0.025,names=FALSE), hi=quantile(x,0.975,names=FALSE))

cat("\n=== sigQC QC METRICS ===\n")
cat(sprintf("%-20s  %8s   %8s\n","metric","EMT","RAND(mean[95%])"))
for(k in c("expr","var","coherence_pc1","scoring_agreement")){
  rs <- summ(rand_m[k,])
  cat(sprintf("%-20s  %8.3f   %.3f [%.3f, %.3f]\n", k, emt_m[k], rs["mean"], rs["lo"], rs["hi"]))
}
out <- list(emt=as.list(emt_m),
            rand=lapply(rownames(rand_m), function(k) as.list(summ(rand_m[k,]))),
            rand_metric_names=rownames(rand_m),
            make_all_plots_ok = !inherits(res,"try-error"))
write(toJSON(out, auto_unbox=TRUE, digits=6, pretty=TRUE), file.path(HH,"sigqc_result.json"))
cat("\nsaved sigqc_result.json; out_dir files:\n")
print(list.files(out_dir, recursive=TRUE))
