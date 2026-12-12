"""Collapse GPL570 probes -> gene symbols by median (matches the repo's 'expression_median').
Writes gene_matrix.pkl (for Python/pathway-audit) and gene_matrix.csv (for R/sigQC)."""
import pandas as pd

HH = "/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"

probe = pd.read_pickle(f"{HH}/probe_matrix.pkl")                 # probes x 452
p2s = pd.read_csv(f"{HH}/probe2symbol.csv")                      # probe, symbol
p2s = p2s.dropna().drop_duplicates("probe").set_index("probe")["symbol"]

df = probe.join(p2s.rename("symbol"), how="inner")
print("probes with a symbol:", df.shape[0], "of", probe.shape[0])
gene = df.groupby("symbol").median(numeric_only=True)           # median across probes per gene, per sample
gene.index.name = "gene"
print("genes x samples after median collapse:", gene.shape)

gene.to_pickle(f"{HH}/gene_matrix.pkl")
gene.to_csv(f"{HH}/gene_matrix.csv")
print("saved gene_matrix.pkl and gene_matrix.csv")
