import json, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HH="/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"
REPO="/home/user/colorectal-cancer-pathway-audit"
sys.path.insert(0, REPO+"/tools/pathway-audit/src")
from pathway_audit import audit

DATASETS=["GSE39582","GSE143985","GSE41258","GSE103479"]
hallmark=json.load(open(f"{HH}/hallmark50.json"))
import urllib.request
mcp=pd.read_csv(f"{HH}/MCPcounter_genes.txt", sep="\t")
fib=mcp.loc[mcp["Cell population"]=="Fibroblasts","HUGO symbols"].tolist()

rows=[]
for ds in DATASETS:
    expr=pd.read_pickle(f"{HH}/gene_matrix_{ds}.pkl")
    comp=pd.read_csv(f"{REPO}/reports/pathway_audit_case_study/{ds}/composition_estimates.csv").set_index("sample")
    comp=comp.reindex(expr.columns).astype(float)
    print(f"[{ds}] {expr.shape[0]} genes x {expr.shape[1]} samples", flush=True)
    for name, genes in hallmark.items():
        res=audit(expr=expr, gene_sets={name:genes}, composition=comp,
                  fibroblast_markers=fib, n_boot=1000, n_null=100, module_boot=0, seed=20261108)
        o=res["gene_sets"][name]
        r={"dataset":ds,"signature":name.replace("HALLMARK_",""),
           "n_samples":expr.shape[1],"coverage":round(o["coverage"]["coverage"],3),
           "scored": "verdict" in o and not o["verdict"][0].startswith("not scored")}
        if r["scored"]:
            cr=o.get("composition_rho",{})
            if cr:
                top=max(cr, key=lambda k: abs(cr[k])); r["max_abs_comp_rho"]=round(abs(cr[top]),3); r["top_composition"]=top
                r["stromal_rho"]=round(cr.get("StromalScore",float("nan")),3)
                r["fib_rho"]=round(cr.get("MCP_Fibroblasts",float("nan")),3)
            r["coherence_r"]=round(o.get("mean_inter_gene_r",float("nan")),3)
            dj=o.get("gene_disjoint_fibroblast_test")
            r["gene_disjoint_rho"]=round(dj["rho"][0],3) if dj else None
            # verdict tier
            v=[x for x in o["verdict"] if x.startswith(("composition","largely"))]
            r["pa_verdict"]=v[0] if v else o["verdict"][-1]
        rows.append(r)
    print(f"[{ds}] done", flush=True)

df=pd.DataFrame(rows)
df.to_csv(f"{HH}/sweep_pathway_audit.csv", index=False)
print("\nsaved sweep_pathway_audit.csv", df.shape)
# quick tally
sc=df[df.scored]
def tier(x):
    return ("dominated" if x>=0.7 else "associated" if x>=0.4 else "independent")
sc=sc.assign(tier=sc.max_abs_comp_rho.map(tier))
print(sc.groupby(["dataset","tier"]).size().unstack(fill_value=0))
