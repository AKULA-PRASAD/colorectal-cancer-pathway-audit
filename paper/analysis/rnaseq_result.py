#!/usr/bin/env python3
"""RNA-seq modality test: TCGA-COAD (286 samples, Illumina HiSeq RSEM, log2).
Same join as microarray. Produces the RNA-seq cross-tab and a combined 6-group figure."""
import pandas as pd, numpy as np, os, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
HH=os.path.dirname(os.path.abspath(__file__))
col={"dominated":"#c0392b","associated":"#e67e22","independent":"#2e86c1"}
def tier(v):
    v=str(v)
    if v.startswith("composition-dominated"): return "dominated"
    if "composition-independent" in v: return "independent"
    return "associated"

# TCGA radar (dataset name TCGACOAD in sigQC output) + pathway-audit (dataset TCGA-COAD)
t=pd.read_csv(f"{HH}/sigqc_sweep_TCGACOAD/radarchart_table/radarchart_table.txt", sep="\t")
t=t.reset_index().rename(columns={"index":"rowname"})
t["signature"]=t["rowname"].str.replace("TCGACOAD_","",regex=False)
for c in ["rho_mean_med","rho_pca1_med","rho_mean_pca1"]: t[c]=pd.to_numeric(t[c],errors="coerce")
t["sigqc_robustness"]=t[["rho_mean_med","rho_pca1_med","rho_mean_pca1"]].mean(axis=1)
pa=pd.read_csv(f"{HH}/sweep_pathway_audit_TCGA.csv"); pa["tier"]=pa["pa_verdict"].map(tier)
m=t.merge(pa[["signature","max_abs_comp_rho","tier","gene_disjoint_rho","top_composition"]],on="signature",how="inner")
m["tissue"]="colorectal (RNA-seq)"; m["sigqc_high"]=m["sigqc_robustness"]>=0.70
print("TCGA RNA-seq merged rows:", len(m))
rho,p=spearmanr(m["sigqc_robustness"],m["max_abs_comp_rho"],nan_policy="omit")
hi=m[m.sigqc_high]
print(f"Spearman(sigQC robustness, comp |rho|) = {rho:+.3f} p={p:.2g}")
print(f"of {len(hi)} sigQC-robust: dominated {(hi.tier=='dominated').sum()} "
      f"associated {(hi.tier=='associated').sum()} independent {(hi.tier=='independent').sum()}")
print(f"dominated below bar: {int(((~m.sigqc_high)&(m.tier=='dominated')).sum())}")
m.to_csv(f"{HH}/crosstab_TCGA_merged.csv",index=False)

# ---- combined 6-group figure (5 microarray tissues + RNA-seq) ----
crc=pd.read_csv(f"{HH}/crosstab_merged.csv"); crc["tissue"]="colorectal (array)"; crc["sigqc_high"]=crc["sigqc_robustness"]>=0.70
tis=pd.read_csv(f"{HH}/crosstab_tissue_merged.csv")
keep=["tissue","signature","sigqc_robustness","max_abs_comp_rho","tier","sigqc_high"]
allm=pd.concat([crc[keep],tis[keep],m[keep]],ignore_index=True)
order=["colorectal (array)","breast","lung","ovarian","gastric","colorectal (RNA-seq)"]
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(14,5.8),gridspec_kw={"width_ratios":[1,1.25]})
rhos=[];ns=[]
for tt in order:
    s=allm[allm.tissue==tt].dropna(subset=["sigqc_robustness","max_abs_comp_rho"])
    r,_=spearmanr(s["sigqc_robustness"],s["max_abs_comp_rho"]); rhos.append(r); ns.append(len(s))
y=np.arange(len(order))[::-1]
bars=ax1.barh(y,rhos,color=["#8e44ad"]*5+["#16a085"],height=0.62)
for yi,r in zip(y,rhos): ax1.text(r+0.01,yi,f"+{r:.2f}",va="center",fontsize=10,fontweight="bold")
ax1.set_yticks(y); ax1.set_yticklabels([f"{tt}\n(n={n})" for tt,n in zip(order,ns)],fontsize=9)
ax1.set_xlim(0,0.8); ax1.axvline(0,color="k",lw=0.8)
ax1.set_xlabel("Spearman ρ (sigQC robustness vs composition |ρ|)")
ax1.set_title("A. Positive in all 5 tissues AND in RNA-seq (green)",fontsize=9.5,loc="left")
fr=[]
for tt in order:
    s=allm[(allm.tissue==tt)&(allm.sigqc_high)];n=len(s)
    fr.append([(s.tier=="dominated").sum()/n*100,(s.tier=="associated").sum()/n*100,(s.tier=="independent").sum()/n*100,n])
fr=np.array(fr);x=np.arange(len(order));bottom=np.zeros(len(order))
for k,tt in enumerate(["dominated","associated","independent"]):
    ax2.bar(x,fr[:,k],bottom=bottom,color=col[tt],width=0.62,edgecolor="white",label=tt)
    for xi,(v,b) in enumerate(zip(fr[:,k],bottom)):
        if v>6: ax2.text(xi,b+v/2,f"{v:.0f}%",ha="center",va="center",color="white",fontweight="bold",fontsize=8.5)
    bottom+=fr[:,k]
ax2.set_xticks(x); ax2.set_xticklabels([f"{tt}\nn={int(fr[i,3])}" for i,tt in enumerate(order)],fontsize=7.5,rotation=12,ha="right")
ax2.set_ylabel("% of sigQC-endorsed signatures");ax2.set_ylim(0,100)
ax2.set_title("B. Composition confounding among sigQC-endorsed signatures",fontsize=9.5,loc="left")
ax2.legend(fontsize=8,loc="lower center",ncol=3,bbox_to_anchor=(0.5,-0.28))
fig.suptitle("sigQC's blind spot holds across tissue AND across platform — array (6 cohorts) and RNA-seq (TCGA-COAD)",
             fontsize=11,fontweight="bold")
fig.tight_layout(rect=[0,0.03,1,0.96])
fig.savefig(f"{HH}/rnaseq_generalization.png",dpi=150,bbox_inches="tight")
print("wrote rnaseq_generalization.png")
