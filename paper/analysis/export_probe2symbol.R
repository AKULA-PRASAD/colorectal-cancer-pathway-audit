suppressMessages({library(hgu133plus2.db); library(AnnotationDbi)})
HH <- "/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"
m <- AnnotationDbi::select(hgu133plus2.db, keys=keys(hgu133plus2.db), columns=c("SYMBOL"), keytype="PROBEID")
m <- m[!is.na(m$SYMBOL), c("PROBEID","SYMBOL")]
colnames(m) <- c("probe","symbol")
write.csv(m, file.path(HH,"probe2symbol.csv"), row.names=FALSE)
cat("probe2symbol rows:", nrow(m), " unique probes:", length(unique(m$probe)), " unique symbols:", length(unique(m$symbol)), "\n")
