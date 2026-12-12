#!/usr/bin/env python3
"""Download a GEO series matrix (GPL570), probe->gene median collapse, ensure log2,
compute ESTIMATE+MCP composition. Faithful to the repo pipeline (collapse.py + composition.py).
Usage: build_tissue.py GSE20685 breast
"""
import sys, gzip, os, urllib.request, io
import numpy as np, pandas as pd
sys.path.insert(0,"/home/user/colorectal-cancer-pathway-audit/tools/pathway-audit/src")
from pathway_audit import composition as C

HH="/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"
CACHE=f"{HH}/estcache"
gse, tissue = sys.argv[1], sys.argv[2]

stub = gse[:-3]+"nnn"
url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/matrix/{gse}_series_matrix.txt.gz"
raw=f"{HH}/raw_{gse}"; os.makedirs(raw, exist_ok=True)
gzp=f"{raw}/{gse}_series_matrix.txt.gz"
if not os.path.exists(gzp):
    print("downloading", url, flush=True)
    urllib.request.urlretrieve(url, gzp)
print("size MB:", round(os.path.getsize(gzp)/1e6,1), flush=True)

# parse series matrix table
rows=[]; in_tab=False; plat=None
with gzip.open(gzp,"rt",errors="replace") as f:
    for line in f:
        if line.startswith("!Series_platform_id"): plat=line.split('"')[1] if '"' in line else line.strip()
        if line.startswith("!series_matrix_table_begin"): in_tab=True; continue
        if line.startswith("!series_matrix_table_end"): break
        if in_tab: rows.append(line.rstrip("\n"))
print("platform:", plat, flush=True)
tab=pd.read_csv(io.StringIO("\n".join(rows)), sep="\t", index_col=0)
tab.index=tab.index.astype(str).str.strip('"')
tab.columns=[c.strip('"') for c in tab.columns]
tab=tab.apply(pd.to_numeric, errors="coerce").dropna(how="all")
print("probe matrix:", tab.shape, flush=True)

# ensure log2 (series matrices for GPL570 are usually RMA/log2 already; some MAS5 are linear)
mx=np.nanmax(tab.values)
if mx>100:
    print(f"max {mx:.0f} > 100 -> applying log2(x+1)", flush=True)
    tab=np.log2(tab.clip(lower=0)+1)
else:
    print(f"max {mx:.1f} -> already log scale", flush=True)

# probe -> gene median collapse (GPL570 map)
p2s=pd.read_csv(f"{HH}/probe2symbol.csv").dropna().drop_duplicates("probe").set_index("probe")["symbol"]
df=tab.join(p2s.rename("symbol"), how="inner")
print("probes with symbol:", df.shape[0], flush=True)
gene=df.groupby("symbol").median(numeric_only=True); gene.index.name="gene"
print("genes x samples:", gene.shape, flush=True)
gene.to_pickle(f"{HH}/gene_matrix_{gse}.pkl"); gene.to_csv(f"{HH}/gene_matrix_{gse}.csv")

# composition
est=C.estimate_scores(gene, CACHE); mcp=C.mcp_scores(gene, CACHE)
comp=est.join(mcp); comp.index.name="sample"
comp.to_csv(f"{HH}/composition_{gse}.csv")
print("composition saved; fibroblast range %.2f-%.2f std %.3f" % (
    comp["MCP_Fibroblasts"].min(), comp["MCP_Fibroblasts"].max(), comp["MCP_Fibroblasts"].std()), flush=True)
# free disk
os.remove(gzp)
print(f"DONE {gse} ({tissue})", flush=True)
