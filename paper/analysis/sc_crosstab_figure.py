#!/usr/bin/env python3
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

# --- pseudobulk cross-tab: sigQC vs pathway-audit(TRUE fractions), tumor-only n=23 ---
rad=pd.read_csv(f"{HH}/sigqc_sweep_SC132465T/radarchart_table/radarchart_table.txt", sep="\t")
rad=rad.reset_index().rename(columns={"index":"rowname"})
rad["signature"]=rad["rowname"].str.replace("SC132465T_","",regex=False)
for c in ["rho_mean_med","rho_pca1_med","rho_mean_pca1"]: rad[c]=pd.to_numeric(rad[c],errors="coerce")
rad["sigqc_robustness"]=rad[["rho_mean_med","rho_pca1_med","rho_mean_pca1"]].mean(axis=1)
pa=pd.read_csv(f"{HH}/sweep_pathway_audit_SC_T.csv"); pa["tier"]=pa["pa_verdict"].map(tier)
m=rad.merge(pa[["signature","max_abs_comp_rho","tier","top_composition"]],on="signature",how="inner")
m["sigqc_high"]=m["sigqc_robustness"]>=0.70
rho,p=spearmanr(m["sigqc_robustness"],m["max_abs_comp_rho"],nan_policy="omit")
hi=m[m.sigqc_high]
print(f"[pseudobulk n=23, TRUE fractions] merged {len(m)}; Spearman={rho:+.3f} p={p:.2g}")
print(f"  of {len(hi)} sigQC-robust: dominated {(hi.tier=='dominated').sum()} assoc {(hi.tier=='associated').sum()} indep {(hi.tier=='independent').sum()}")
m.to_csv(f"{HH}/crosstab_SC_merged.csv",index=False)

# --- per-cell means ---
pc=pd.read_csv(f"{HH}/sc_percell_celltype_means.csv")

fig,(ax1,ax2)=plt.subplots(1,2,figsize=(14,6),gridspec_kw={"width_ratios":[1.15,1]})

# Panel A: per-cell attribution — top signatures enriched in non-tumor cells
top=pc.sort_values("nonepith_minus_epith",ascending=False).head(12).iloc[::-1]
y=np.arange(len(top))
ax1.barh(y-0.2, top["mean_Stromal cells"], height=0.2, color="#c0392b", label="stromal cells")
ax1.barh(y, top["immune_cells_mean"], height=0.2, color="#e67e22", label="immune cells")
ax1.barh(y+0.2, top["mean_Epithelial cells"], height=0.2, color="#2e86c1", label="epithelial (tumor) cells")
ax1.set_yticks(y); ax1.set_yticklabels([s.replace("_"," ").title()[:30] for s in top["signature"]], fontsize=7.5)
ax1.axvline(0,color="k",lw=0.8); ax1.set_xlabel("mean per-cell signature score (z)")
ax1.legend(fontsize=8, loc="lower right")
ax1.set_title("A. Where each signature actually lives (per single cell, n=63,689)\n"
              "'Composition-dominated' signatures score high in stromal/immune, ~0 in tumor cells",
              fontsize=9, loc="left")

# Panel B: pseudobulk sigQC vs pathway-audit(true fractions) scatter
for t in ["independent","associated","dominated"]:
    s=m[m.tier==t]
    ax2.scatter(s["sigqc_robustness"], s["max_abs_comp_rho"], c=col[t], s=55, alpha=0.82,
                edgecolor="white", linewidth=0.6, label=t)
ax2.axvline(0.70,ls="--",c="#555",lw=1); ax2.axhline(0.70,ls="--",c="#555",lw=1)
ax2.set_xlim(0,1); ax2.set_ylim(0,1)
ax2.set_xlabel("sigQC scoring-robustness")
ax2.set_ylabel("pathway-audit |ρ| vs GROUND-TRUTH cell-type fraction")
ax2.text(0.03,0.95,f"Spearman = {rho:+.2f}\n(composition = counted,\nnot estimated)",fontsize=9,va="top",
         bbox=dict(fc="#fff6e6",ec="#e67e22",alpha=0.9))
ax2.legend(title="pathway-audit verdict",loc="lower right",fontsize=8)
ax2.set_title("B. Pseudobulk (23 tumors): sigQC endorsement vs\ntrue-composition confounding — circularity removed",
              fontsize=9, loc="left")
fig.suptitle("Single-cell ground truth confirms the mechanism — GSE132465 colorectal, 63,689 cells",
             fontsize=11.5, fontweight="bold")
fig.tight_layout(rect=[0,0.01,1,0.95])
fig.savefig(f"{HH}/singlecell_result.png",dpi=150,bbox_inches="tight")
print("wrote singlecell_result.png")

# EMT headline numbers
emt=pc[pc.signature=="EPITHELIAL_MESENCHYMAL_TRANSITION"].iloc[0]
print(f"EMT per-cell: stromal {emt['mean_Stromal cells']:.2f} vs epithelial {emt['mean_Epithelial cells']:.2f}")
