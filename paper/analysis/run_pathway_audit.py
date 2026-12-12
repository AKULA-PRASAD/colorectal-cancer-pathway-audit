"""pathway-audit side of the sigQC head-to-head.
Real GSE39582 data, frozen 198-gene Hallmark EMT set, real cached composition estimates.
Runs the actual pathway_audit.audit() composition check — no reimplementation.
"""
import json
import sys

import numpy as np
import pandas as pd

HH = "/tmp/claude-0/-home-user/d1b12744-ef19-5c9a-a04f-73735b310d27/scratchpad/hh"
REPO = "/home/user/colorectal-cancer-pathway-audit"
sys.path.insert(0, REPO + "/tools/pathway-audit/src")

from pathway_audit import audit  # noqa: E402

# gene x sample matrix (collapsed, log2), restricted to the 452 cohort samples
expr = pd.read_pickle(f"{HH}/gene_matrix.pkl")
emt = json.load(open(f"{HH}/emt_members.json"))

# real composition estimates used by the finding (ESTIMATE + MCP-counter)
comp = pd.read_csv(f"{REPO}/reports/pathway_audit_case_study/GSE39582/composition_estimates.csv").set_index("sample")
comp = comp.reindex(expr.columns).astype(float)

# MCP-counter fibroblast marker genes, for the gene-disjoint test (official source, github raw = allowed)
import urllib.request  # noqa: E402
mcp_path = f"{HH}/MCPcounter_genes.txt"
try:
    open(mcp_path).read()
except FileNotFoundError:
    urllib.request.urlretrieve("https://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt", mcp_path)
mcp = pd.read_csv(mcp_path, sep="\t")
fib = mcp.loc[mcp["Cell population"] == "Fibroblasts", "HUGO symbols"].tolist()

print("expr genes x samples:", expr.shape)
print("EMT members:", len(emt), " present in matrix:", sum(g in expr.index for g in emt))
print("composition estimators:", list(comp.columns))
print("fibroblast markers:", len(fib), " present:", sum(g in expr.index for g in fib))

res = audit(
    expr=expr,
    gene_sets={"HALLMARK_EMT": emt},
    composition=comp,
    fibroblast_markers=fib,
    n_boot=2000,
    seed=20261108,
)

emt_res = res["gene_sets"]["HALLMARK_EMT"]
print("\n=== pathway-audit VERDICT on HALLMARK_EMT ===")
for v in emt_res["verdict"]:
    print("  -", v)
print("mean_inter_gene_r (coherence):", round(emt_res.get("mean_inter_gene_r", float("nan")), 4))
print("composition_rho:", {k: round(v, 4) for k, v in emt_res.get("composition_rho", {}).items()})
dj = emt_res.get("gene_disjoint_fibroblast_test")
if dj:
    print("gene-disjoint fibroblast test rho [est,lo,hi]:", [round(x, 4) for x in dj["rho"]],
          " set_genes_used:", dj.get("n_set_genes_used"), " markers:", dj.get("n_markers"),
          " shared_removed:", dj.get("n_shared_removed"))

# strip DataFrames before JSON
res.pop("scores", None)
res.pop("composition", None)


def _ser(o):
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, pd.DataFrame):
        return o.to_dict()
    raise TypeError(type(o))


json.dump(res, open(f"{HH}/pathway_audit_result.json", "w"), indent=2, default=_ser)
print("\nsaved pathway_audit_result.json")
