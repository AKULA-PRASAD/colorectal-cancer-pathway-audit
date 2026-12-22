#!/usr/bin/env python3
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import os
HH=os.path.dirname(os.path.abspath(__file__))
col={"dominated":"#c0392b","associated":"#e67e22","independent":"#2e86c1"}

# CRC (3 cohorts pooled, label colorectal) + 4 new tissues
crc=pd.read_csv(f"{HH}/crosstab_merged.csv"); crc["tissue"]="colorectal"
tis=pd.read_csv(f"{HH}/crosstab_tissue_merged.csv")
keep=["tissue","signature","sigqc_robustness","max_abs_comp_rho","tier","sigqc_high"]
crc["sigqc_high"]=crc["sigqc_robustness"]>=0.70
m=pd.concat([crc[keep],tis[keep]], ignore_index=True)
order=["colorectal","breast","lung","ovarian","gastric"]

fig,(ax1,ax2)=plt.subplots(1,2,figsize=(13.5,5.6),gridspec_kw={"width_ratios":[1,1.25]})

# Panel A: Spearman per tissue
rhos=[]; ns=[]
for t in order:
    s=m[m.tissue==t].dropna(subset=["sigqc_robustness","max_abs_comp_rho"])
    r,_=spearmanr(s["sigqc_robustness"],s["max_abs_comp_rho"]); rhos.append(r); ns.append(len(s))
y=np.arange(len(order))[::-1]
ax1.barh(y, rhos, color="#8e44ad", height=0.6)
for yi,r,t,n in zip(y,rhos,order,ns):
    ax1.text(r+0.01, yi, f"+{r:.2f}", va="center", fontsize=10, fontweight="bold")
ax1.set_yticks(y); ax1.set_yticklabels([f"{t}\n(n={n})" for t,n in zip(order,ns)], fontsize=9)
ax1.set_xlim(0,0.8); ax1.axvline(0,color="k",lw=0.8)
ax1.set_xlabel("Spearman ρ (sigQC robustness  vs  pathway-audit composition |ρ|)")
ax1.set_title("A. 'More robust ⇒ more confounded' — positive in every tissue", fontsize=9.5, loc="left")

# Panel B: within sigQC-robust, composition-tier breakdown (% of robust signatures)
fr=[]
for t in order:
    s=m[(m.tissue==t)&(m.sigqc_high)]; n=len(s)
    fr.append([ (s.tier=="dominated").sum()/n*100, (s.tier=="associated").sum()/n*100, (s.tier=="independent").sum()/n*100, n])
fr=np.array(fr); x=np.arange(len(order)); bottom=np.zeros(len(order))
for k,t in enumerate(["dominated","associated","independent"]):
    ax2.bar(x, fr[:,k], bottom=bottom, color=col[t], width=0.62, edgecolor="white", label=t)
    for xi,(v,b) in enumerate(zip(fr[:,k],bottom)):
        if v>6: ax2.text(xi,b+v/2,f"{v:.0f}%",ha="center",va="center",color="white",fontweight="bold",fontsize=9)
    bottom+=fr[:,k]
ax2.set_xticks(x); ax2.set_xticklabels([f"{t}\nrobust n={int(fr[i,3])}" for i,t in enumerate(order)], fontsize=8.5)
ax2.set_ylabel("% of sigQC-endorsed signatures"); ax2.set_ylim(0,100)
ax2.set_title("B. Composition confounding among the signatures sigQC endorses (robust ≥0.70)", fontsize=9.5, loc="left")
ax2.legend(fontsize=8, loc="lower center", ncol=3, bbox_to_anchor=(0.5,-0.22))

fig.suptitle("sigQC's blind spot generalizes beyond colorectal — 50 Hallmark signatures × 5 tumor tissues (8 cohorts)",
             fontsize=11, fontweight="bold")
fig.tight_layout(rect=[0,0.02,1,0.96])
fig.savefig(f"{HH}/tissue_generalization.png", dpi=150, bbox_inches="tight")
print("wrote tissue_generalization.png")
# summary line
hi=m[m.sigqc_high]
print(f"pooled 5-tissue: of {len(hi)} sigQC-robust cases, dominated {(hi.tier=='dominated').sum()} "
      f"associated {(hi.tier=='associated').sum()} independent {(hi.tier=='independent').sum()}")
