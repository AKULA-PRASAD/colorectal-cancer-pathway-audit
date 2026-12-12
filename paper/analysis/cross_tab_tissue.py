#!/usr/bin/env python3
"""Join real sigQC radar tables with real pathway-audit sweep for 4 non-CRC tumor tissues.
Same definitions as the CRC cross_tab.py."""
import pandas as pd, numpy as np, os
from scipy.stats import spearmanr
HH = os.path.dirname(os.path.abspath(__file__))
TISSUES = {"GSE20685":"breast","GSE31210":"lung","GSE9891":"ovarian","GSE62254":"gastric"}

def tier(v):
    v=str(v)
    if v.startswith("composition-dominated"): return "dominated"
    if "composition-independent" in v: return "independent"
    return "associated"

rad=[]
for ds in TISSUES:
    t=pd.read_csv(f"{HH}/sigqc_sweep_{ds}/radarchart_table/radarchart_table.txt", sep="\t")
    t=t.reset_index().rename(columns={"index":"rowname"})
    t["dataset"]=ds; t["signature"]=t["rowname"].str.replace(f"{ds}_","",regex=False)
    rad.append(t)
rad=pd.concat(rad, ignore_index=True)
for c in ["rho_mean_med","rho_pca1_med","rho_mean_pca1"]:
    rad[c]=pd.to_numeric(rad[c], errors="coerce")
rad["sigqc_robustness"]=rad[["rho_mean_med","rho_pca1_med","rho_mean_pca1"]].mean(axis=1)

pa=pd.read_csv(f"{HH}/sweep_pathway_audit_tissue.csv")
pa["tier"]=pa["pa_verdict"].map(tier)
m=rad.merge(pa[["dataset","tissue","signature","max_abs_comp_rho","tier","gene_disjoint_rho","top_composition"]],
            on=["dataset","signature"], how="inner")
print("merged rows:", len(m), "(expect 200)")

Q=0.70; D=0.70
m["sigqc_high"]=m["sigqc_robustness"]>=Q
m["comp_confounded"]=m["tier"]=="dominated"

print("\n=== per-tissue: of sigQC-robust signatures, how many composition-dominated / associated ===")
for tis in ["breast","lung","ovarian","gastric"]:
    s=m[m.tissue==tis]; hi=s[s.sigqc_high]
    nd=int((hi.tier=="dominated").sum()); na=int((hi.tier=="associated").sum()); ni=int((hi.tier=="independent").sum())
    rho,_=spearmanr(s["sigqc_robustness"], s["max_abs_comp_rho"], nan_policy="omit")
    belowbar_dom=int(((~s.sigqc_high)&(s.tier=="dominated")).sum())
    print(f"  {tis:8s} n_robust={len(hi):2d}  dominated={nd:2d} associated={na:2d} independent={ni:2d}  "
          f"Spearman={rho:+.2f}  dominated-below-bar={belowbar_dom}")

print("\n=== POOLED (4 tissues) quadrants ===")
print(pd.crosstab(m["sigqc_high"], m["comp_confounded"]))
hi=m[m.sigqc_high]
print(f"\nPooled: of {len(hi)} sigQC-robust cases: dominated={int((hi.tier=='dominated').sum())} "
      f"associated={int((hi.tier=='associated').sum())} independent={int((hi.tier=='independent').sum())}")
rho,p=spearmanr(m["sigqc_robustness"], m["max_abs_comp_rho"], nan_policy="omit")
print(f"Pooled Spearman(sigQC robustness, comp |rho|) = {rho:+.3f} p={p:.2g} n={m.dropna(subset=['sigqc_robustness','max_abs_comp_rho']).shape[0]}")

# cross-tissue reproducibility
conf=m[m.comp_confounded & m.sigqc_high]
by=conf.groupby("signature")["tissue"].apply(lambda s: ",".join(sorted(s))).sort_values()
cnt=conf.groupby("signature").size().sort_values(ascending=False)
print("\n=== sigQC-robust AND composition-dominated in >=3 of 4 tissues ===")
for sig,n in cnt[cnt>=3].items(): print(f"  {sig:36s} {n}/4  ({by[sig]})")

m.to_csv(f"{HH}/crosstab_tissue_merged.csv", index=False)
print("\nwrote crosstab_tissue_merged.csv")
