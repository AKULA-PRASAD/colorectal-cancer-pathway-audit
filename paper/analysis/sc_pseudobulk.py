#!/usr/bin/env python3
"""Build per-sample pseudobulk + GROUND-TRUTH cell-type fractions from GSE132465 single cells.
Pseudobulk = sum raw UMI across a sample's cells (chunked genes x cells @ one-hot sample membership),
then CPM + log2(x+1). True fractions = per-sample cell-type proportions from the annotation labels."""
import gzip, numpy as np, pandas as pd
HH="/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"
SC=f"{HH}/raw_SC"

ann=pd.read_csv(f"{SC}/cell_annotation.txt.gz", sep="\t")
ann=ann.set_index("Index")
print("cells:", len(ann), "samples:", ann["Sample"].nunique())

# header order of UMI matrix = cell order
with gzip.open(f"{SC}/raw_UMI.txt.gz","rt") as f:
    header=f.readline().rstrip("\n").split("\t")
cells=header[1:]                       # 63689 barcodes, matrix column order
ann=ann.reindex(cells)                 # align to matrix order
assert ann["Sample"].notna().all(), "all matrix cells must be annotated"

samples=sorted(ann["Sample"].unique())
s_idx={s:i for i,s in enumerate(samples)}
col_sample=ann["Sample"].map(s_idx).to_numpy()            # length 63689
onehot=np.zeros((len(cells), len(samples)), dtype=np.float32)
onehot[np.arange(len(cells)), col_sample]=1.0

# true cell-type fractions per sample
ct=pd.crosstab(ann["Sample"], ann["Cell_type"]).reindex(samples)
frac=ct.div(ct.sum(1), axis=0)
frac.columns=[f"frac_{c.replace(' ','_')}" for c in frac.columns]
frac["frac_Immune"]=frac.filter(regex="T_cells|B_cells|Myeloids|Mast").sum(1)
frac.index.name="sample"
frac.to_csv(f"{HH}/sc_true_fractions.csv")
print("true-fraction columns:", list(frac.columns))
print(frac.round(2).to_string())

# chunked pseudobulk: genes x samples = (genes x cells) @ (cells x samples)
genes=[]; blocks=[]
reader=pd.read_csv(f"{SC}/raw_UMI.txt.gz", sep="\t", index_col=0, chunksize=2000)
n=0
for chunk in reader:
    genes.extend(chunk.index.tolist())
    blocks.append(chunk.to_numpy(np.float32) @ onehot)    # (chunk_genes x samples)
    n+=len(chunk); print("  rows", n, end="\r", flush=True)
print()
pb=pd.DataFrame(np.vstack(blocks), index=genes, columns=samples)
pb=pb[~pb.index.duplicated()]
pb.index.name="gene"
print("pseudobulk raw:", pb.shape)

# CPM + log2
cpm=pb.div(pb.sum(0), axis=1)*1e6
logpb=np.log2(cpm+1)
logpb.to_pickle(f"{HH}/gene_matrix_SC132465pb.pkl")
logpb.to_csv(f"{HH}/gene_matrix_SC132465pb.csv")
print("saved pseudobulk genes x samples:", logpb.shape,
      "| log2 range %.1f-%.1f"%(logpb.values.min(), logpb.values.max()))
print("DONE pseudobulk")
