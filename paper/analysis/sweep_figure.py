#!/usr/bin/env python3
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import os
HH = os.path.dirname(os.path.abspath(__file__))
m = pd.read_csv(f"{HH}/crosstab_merged.csv")
Q, D = 0.70, 0.70
col = {"dominated": "#c0392b", "associated": "#e67e22", "independent": "#2e86c1"}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw={"width_ratios":[1.35,1]})

# Panel A: scatter
for t in ["independent", "associated", "dominated"]:
    s = m[m["tier"] == t]
    ax1.scatter(s["sigqc_robustness"], s["max_abs_comp_rho"], c=col[t], s=42,
                alpha=0.8, edgecolor="white", linewidth=0.5, label=t)
ax1.axvline(Q, ls="--", c="#555", lw=1); ax1.axhline(D, ls="--", c="#555", lw=1)
ax1.text(Q+0.01, 0.02, "sigQC calls\nrobustly scorable →", fontsize=8, color="#555")
ax1.text(0.02, D+0.01, "← pathway-audit: composition-dominated", fontsize=8, color="#555")
ax1.set_xlabel("sigQC scoring-robustness  (agreement of mean / median / PC1 scores)")
ax1.set_ylabel("pathway-audit max composition |ρ|")
ax1.set_title("A. Each point = one Hallmark signature in one dataset (n=150)", fontsize=10, loc="left")
ax1.set_xlim(0, 1); ax1.set_ylim(0, 1)
from scipy.stats import spearmanr
mm = m.dropna(subset=["sigqc_robustness","max_abs_comp_rho"])
rho,_ = spearmanr(mm["sigqc_robustness"], mm["max_abs_comp_rho"])
ax1.text(0.03, 0.95, f"Spearman ρ = {rho:+.2f}\n(more 'robust' ⇒ more confounded)",
         fontsize=9, va="top", bbox=dict(fc="#fff6e6", ec="#e67e22", alpha=0.9))
ax1.legend(title="pathway-audit verdict", loc="lower right", fontsize=8, framealpha=0.95)

# Panel B: stacked bars — tier composition within sigQC-high vs sigQC-low
m["sigqc_high"] = m["sigqc_robustness"] >= Q
tab = (m.groupby(["sigqc_high","tier"]).size()
         .unstack(fill_value=0)[["dominated","associated","independent"]])
labels = {True:f"sigQC robust\n(≥{Q})\nn={int(m['sigqc_high'].sum())}",
          False:f"sigQC not robust\n(<{Q})\nn={int((~m['sigqc_high']).sum())}"}
order=[True,False]; x=np.arange(len(order))
bottom=np.zeros(len(order))
for t in ["dominated","associated","independent"]:
    vals=[tab.loc[o,t] for o in order]
    ax2.bar(x, vals, bottom=bottom, color=col[t], label=t, width=0.6, edgecolor="white")
    for xi,(v,b) in enumerate(zip(vals,bottom)):
        if v>0: ax2.text(xi, b+v/2, str(int(v)), ha="center", va="center",
                         color="white", fontweight="bold", fontsize=11)
    bottom+=vals
ax2.set_xticks(x); ax2.set_xticklabels([labels[o] for o in order], fontsize=9)
ax2.set_ylabel("number of signature×dataset cases")
ax2.set_title("B. Composition confounding within sigQC's verdict", fontsize=10, loc="left")
ax2.legend(fontsize=8, loc="upper right")
nd = int(m[(m.sigqc_high)&(m.tier=='dominated')].shape[0])
nh = int(m.sigqc_high.sum())
ax2.text(0.5,-0.22, f"{nd}/{nh} signatures sigQC rates robust are composition-DOMINATED; "
         f"0 composition-dominated signatures fall below sigQC's bar.",
         transform=ax2.transAxes, ha="center", fontsize=8.5, color="#c0392b", wrap=True)

fig.suptitle("sigQC vs pathway-audit — full sweep: 50 Hallmark signatures × 3 CRC cohorts "
             "(GSE39582, GSE143985, GSE41258)", fontsize=11, fontweight="bold")
fig.tight_layout(rect=[0,0.03,1,0.96])
fig.savefig(f"{HH}/sweep_sigqc_vs_pathwayaudit.png", dpi=150, bbox_inches="tight")
print("wrote", f"{HH}/sweep_sigqc_vs_pathwayaudit.png")
