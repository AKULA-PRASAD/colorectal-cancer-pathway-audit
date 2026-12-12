suppressMessages({library(hgu133plus2.db); library(AnnotationDbi)})
HH <- "_work"
m <- AnnotationDbi::select(hgu133plus2.db, keys=keys(hgu133plus2.db), columns=c("SYMBOL"), keytype="PROBEID")
m <- m[!is.na(m$SYMBOL), c("PROBEID","SYMBOL")]
colnames(m) <- c("probe","symbol")
write.csv(m, file.path(HH,"probe2symbol.csv"), row.names=FALSE)
cat("probe2symbol rows:", nrow(m), " unique probes:", length(unique(m$probe)), " unique symbols:", length(unique(m$symbol)), "\n")
