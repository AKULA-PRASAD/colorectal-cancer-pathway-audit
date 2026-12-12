#!/usr/bin/env python3
"""Per-cell signature attribution (ground truth, no inference).
Score each Hallmark signature in every single cell, then show which CELL TYPE each
signature's score concentrates in. If 'composition-dominated' signatures are really tissue
composition, they must light up in stromal/immune cells, not in epithelial (tumor) cells.
One streaming pass over the raw UMI: accumulate per-cell total counts + keep signature-gene rows."""
import gzip, json, numpy as np, pandas as pd
HH="/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"; SC=f"{HH}/raw_SC"
hall=json.load(open(f"{HH}/hallmark50.json"))
hall={k.replace("HALLMARK_",""):v for k,v in hall.items()}
want=set().union(*[set(v) for v in hall.values()])     # union of all Hallmark genes
print("signature genes wanted:", len(want))

ann=pd.read_csv(f"{SC}/cell_annotation.txt.gz", sep="\t").set_index("Index")
with gzip.open(f"{SC}/raw_UMI.txt.gz","rt") as f:
    header=f.readline().rstrip("\n").split("\t"); cells=header[1:]
ann=ann.reindex(cells); ctype=ann["Cell_type"].to_numpy()
ncell=len(cells)
total=np.zeros(ncell, dtype=np.float64)                # per-cell total UMI (all genes)
kept={};
with gzip.open(f"{SC}/raw_UMI.txt.gz","rt") as f:
    f.readline()
    for i,line in enumerate(f):
        tab=line.find("\t"); g=line[:tab]
        arr=np.fromstring(line[tab+1:], sep="\t", dtype=np.float32)
        total+=arr
        if g in want and g not in kept: kept[g]=arr
        if i%4000==0: print("  rows",i,end="\r",flush=True)
print("\nkept genes:", len(kept))

sub=pd.DataFrame(kept, index=cells).T                  # genes x cells (signature genes only)
cpm=sub.div(total, axis=1)*1e6
X=np.log2(cpm+1)                                       # genes x cells, log2 CPM
# z-score each gene across cells
Z=X.sub(X.mean(1),axis=0).div(X.std(1).replace(0,np.nan),axis=0)

# per-cell signature score = mean z over signature genes present
rows=[]
cell_scores={}
for sig,genes in hall.items():
    gg=[g for g in genes if g in Z.index]
    sc=Z.loc[gg].mean(0)                               # per cell
    cell_scores[sig]=sc
    m=pd.Series(sc.to_numpy(), index=ctype).groupby(level=0).mean()
    rows.append({"signature":sig,"n_genes":len(gg),
                 **{f"mean_{c}":round(m.get(c,np.nan),3) for c in
                    ["Stromal cells","T cells","B cells","Myeloids","Mast cells","Epithelial cells"]}})
res=pd.DataFrame(rows)
res["stromal_minus_epith"]=res["mean_Stromal cells"]-res["mean_Epithelial cells"]
res["immune_cells_mean"]=res[["mean_T cells","mean_B cells","mean_Myeloids","mean_Mast cells"]].mean(1)
res["nonepith_minus_epith"]=res[["mean_Stromal cells","immune_cells_mean"]].max(1)-res["mean_Epithelial cells"]
res.to_csv(f"{HH}/sc_percell_celltype_means.csv", index=False)
pd.DataFrame(cell_scores).assign(cell_type=ctype).to_pickle(f"{HH}/sc_percell_scores.pkl")
print("\n=== signatures most ENRICHED in non-epithelial vs epithelial cells (top 12) ===")
print(res.sort_values("nonepith_minus_epith",ascending=False)
      [["signature","mean_Stromal cells","immune_cells_mean","mean_Epithelial cells","nonepith_minus_epith"]]
      .head(12).to_string(index=False))
print("\n=== signatures HIGHEST in epithelial (tumor) cells (top 6) ===")
print(res.sort_values("mean_Epithelial cells",ascending=False)
      [["signature","mean_Epithelial cells","mean_Stromal cells","immune_cells_mean"]].head(6).to_string(index=False))
print("\nDONE per-cell")
