#!/usr/bin/env python3
"""Join real sigQC radar tables with real pathway-audit sweep → the breadth result.
sigQC "quality" = its own scoring-robustness axes (agreement among mean/median/PC1
scoring methods + fraction of variance on PC1). That is sigQC's headline green light:
"this signature is internally coherent and robustly scorable." It says nothing about
whether that coherence is driven by tissue composition. pathway-audit answers that.
"""
import pandas as pd, numpy as np, json, os
HH = os.path.dirname(os.path.abspath(__file__))
DATASETS = ["GSE39582", "GSE143985", "GSE41258"]  # GSE103479 excluded: degenerate composition

def tier(v):
    v = str(v)
    if v.startswith("composition-dominated"): return "dominated"
    if "composition-independent" in v: return "independent"
    return "associated"

# --- sigQC radar tables ---
rad = []
for ds in DATASETS:
    p = f"{HH}/sigqc_sweep_{ds}/radarchart_table/radarchart_table.txt"
    t = pd.read_csv(p, sep="\t")
    t = t.reset_index().rename(columns={"index": "rowname"})
    t["dataset"] = ds
    t["signature"] = t["rowname"].str.replace(f"{ds}_", "", regex=False)
    rad.append(t)
rad = pd.concat(rad, ignore_index=True)
# sigQC composite scoring-robustness: mean agreement among the 3 scoring methods
for c in ["rho_mean_med", "rho_pca1_med", "rho_mean_pca1", "prop_pca1_var"]:
    rad[c] = pd.to_numeric(rad[c], errors="coerce")
rad["sigqc_robustness"] = rad[["rho_mean_med", "rho_pca1_med", "rho_mean_pca1"]].mean(axis=1)

# --- pathway-audit sweep ---
pa = pd.read_csv(f"{HH}/sweep_pathway_audit.csv")
pa = pa[pa["dataset"].isin(DATASETS)].copy()
pa["tier"] = pa["pa_verdict"].map(tier)

m = rad.merge(pa[["dataset", "signature", "max_abs_comp_rho", "tier", "coherence_r",
                  "gene_disjoint_rho", "top_composition"]],
              on=["dataset", "signature"], how="inner")
print("merged rows:", len(m), "(expect 150)")

# thresholds
Q = 0.70   # sigQC calls a signature robustly scorable
D = 0.70   # pathway-audit "composition-dominated" boundary
m["sigqc_high"] = m["sigqc_robustness"] >= Q
m["comp_confounded"] = m["tier"].isin(["dominated"])

# quadrant counts (threshold summary)
quad = pd.crosstab(m["sigqc_high"], m["comp_confounded"])
print("\n=== quadrants (rows: sigQC robust>=0.70, cols: composition-dominated) ===")
print(quad)

hi = m[m["sigqc_high"]]
n_hi = len(hi)
n_hi_conf = int(hi["comp_confounded"].sum())
n_hi_assoc = int((hi["tier"] == "associated").sum())
print(f"\nOf {n_hi} (signature,dataset) cases sigQC rates robustly scorable (>= {Q}):")
print(f"  composition-DOMINATED by pathway-audit: {n_hi_conf} ({100*n_hi_conf/max(n_hi,1):.0f}%)")
print(f"  composition-ASSOCIATED:                 {n_hi_assoc} ({100*n_hi_assoc/max(n_hi,1):.0f}%)")
print(f"  composition-INDEPENDENT:                {n_hi-n_hi_conf-n_hi_assoc}")

# correlation: does sigQC quality predict composition-independence? (want ~0)
from scipy.stats import spearmanr
mm = m.dropna(subset=["sigqc_robustness", "max_abs_comp_rho"])
rho, p = spearmanr(mm["sigqc_robustness"], mm["max_abs_comp_rho"])
print(f"\nSpearman(sigQC robustness, pathway-audit max comp |rho|) = {rho:.3f}  p={p:.3g}  n={len(mm)}")
print("(near 0 => sigQC quality carries no information about composition confounding)")

# signatures sigQC rates robust that are composition-dominated in >=2 datasets
conf = m[m["comp_confounded"] & m["sigqc_high"]]
by_sig = conf.groupby("signature").size().sort_values(ascending=False)
print("\n=== sigQC-robust AND composition-dominated, by signature (count of datasets) ===")
print(by_sig.to_string())

m.to_csv(f"{HH}/crosstab_merged.csv", index=False)
print(f"\nwrote {HH}/crosstab_merged.csv")
