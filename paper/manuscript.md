# A composition-attribution quality check for gene signatures: widely used signature QC does not flag tissue-composition confounding

**Author:** Prasad Akula¹
*¹Northeastern University, Boston, MA*

*Draft — 2026-12-12. This is a working manuscript draft generated from the project's own
analyses; all numbers are reproducible from the accompanying code and the public datasets
named in Methods. Author list and one flagged reference are placeholders for the
authors to complete.*

---

## Abstract

**Motivation.** Gene-expression signatures are routinely screened for quality before use.
The established, widely cited quality-control (QC) framework for this purpose, *sigQC*,
evaluates whether a signature's genes are expressed, variable, mutually coherent and
robustly scorable. It is known from a decade of prior work (Venet *et al.* 2011; Yoshihara
*et al.* 2013) that many signatures in solid tumours are confounded by bulk tissue
composition — they measure the proportion of stromal or immune cells, not the biology they
are named for. These two facts have not been connected: it is not established how often a
signature that *passes* standard QC is in fact composition-confounded, nor whether standard
QC detects this at all.

**Results.** We present *pathway-audit*, a signature QC step that attributes a signature's
variation to tissue composition (correlation against ESTIMATE immune/stromal scores and
MCP-counter cell-population estimates, with a gene-disjoint control), and returns a
composition verdict (dominated / associated / independent). Running both tools, unmodified,
on all 50 MSigDB Hallmark signatures across nine bulk tumour cohorts (five tissues, two
platforms) and one single-cell cohort, we find that (i) a signature's *sigQC* quality is
**positively** correlated with composition confounding in every cohort (Spearman ρ = +0.48
to +0.84); (ii) across the nine bulk cohorts, **82% of the 226 signatures that *sigQC* rates
as robustly scorable are composition-confounded, 44% composition-dominated**, and *sigQC* has
no axis that flags this; (iii) the result survives on RNA-seq (TCGA-COAD, ρ = +0.72) and,
decisively, at single-cell ground truth (GSE132465, 63,689 cells): the signatures
pathway-audit calls composition-dominated are expressed in stromal/immune cells and not in
tumour cells (epithelial-mesenchymal transition: +0.92 vs +0.06 mean per-cell z-score), while
the signatures it calls composition-independent (oxidative phosphorylation, MYC targets, E2F,
mTORC1) are the tumour-intrinsic programmes. Using **counted** (not estimated) cell-type
fractions as composition removes any circularity and preserves the effect (ρ = +0.57).

**Conclusion.** Passing standard signature QC does not imply a signature is free of tissue-
composition confounding; across tumour expression data the two are, if anything, positively
associated. pathway-audit adds the attribution step that is missing, and is a drop-in
complement to existing QC. The underlying confounding is a long-known phenomenon; the
contribution here is the automated attribution check and the systematic demonstration that
current QC does not capture it.

**Availability.** Code and reproducible analyses: `[repository URL]`.

---

## 1. Introduction

Transcriptomic signatures — fixed gene sets scored in each sample — are used to stratify
tumours, nominate pathways and build prognostic models. Because an arbitrary gene set can
look biologically meaningful, signatures are increasingly screened with quality-control
procedures before they are trusted. The most widely adopted such procedure is **sigQC**
(Dhawan *et al.*, *Nature Protocols* 2019), which standardises a battery of checks:
expression level, variability, inter-gene correlation ("coherence"), the fraction of variance
on the first principal component, agreement between alternative scoring methods ("scoring
robustness"), autocorrelation, and comparison against random gene sets of matched size. A
signature that scores well on these axes is reported as internally coherent and robustly
scorable.

Separately, it has been understood since Venet, Dumont and Detours (2011) that **most random
signatures are "significantly associated" with breast-cancer outcome**, and that a large
fraction of published prognostic signatures track generic processes — proliferation, and in
solid tumours the **non-tumour cell content of the biopsy**. Bulk tumour expression is a
mixture: epithelial tumour cells, fibroblasts and other stroma, and infiltrating immune
cells. Tools such as ESTIMATE (Yoshihara *et al.* 2013) and MCP-counter (Becht *et al.* 2016)
quantify this admixture directly from expression. A signature whose score is really the
stromal or immune fraction of the sample is confounded: it will "validate" across cohorts for
reasons that have nothing to do with its nominal biology.

These two literatures have not been joined. Signature QC asks *is this signature coherent and
reproducible?*; it does not ask *is that coherence driven by tissue composition?* A perfectly
composition-driven signature — every gene co-varying because they all rise with stromal
content — is maximally coherent and will pass QC with high marks. The open, answerable
questions are therefore: **how often does a signature that passes standard QC turn out to be
composition-confounded, and does standard QC give any signal of it?**

We address this with a QC step, *pathway-audit*, that performs the attribution explicitly, and
with a head-to-head evaluation of both tools, run unmodified on the same data, spanning
signatures (all 50 Hallmark gene sets), tissues (colorectal, breast, lung, ovarian, gastric),
platforms (Affymetrix and Illumina microarray; Illumina RNA-seq) and resolution (bulk and
single-cell).

We are explicit about novelty. Composition confounding of signatures is not a new
phenomenon; neither are ESTIMATE or MCP-counter. The contribution is (1) packaging the
attribution as a reproducible QC step with a calibrated verdict, and (2) the systematic,
cross-platform, cross-tissue and single-cell-validated demonstration that the field's standard
QC does not flag this confounding — so the two tools answer complementary questions and
should be run together.

## 2. The pathway-audit QC step

Given an expression matrix (genes × samples) and a signature gene set, pathway-audit:

1. **Scores** the signature as the mean of per-gene *z*-scores (standardised), matching common
   practice and *sigQC*'s mean-score method.
2. **Estimates composition** from the same matrix: ESTIMATE stromal and immune scores
   (re-implemented from the v1.0.13 source; our implementation reproduces the package's bundled
   example to a maximum relative error of 1.4×10⁻¹⁴) and MCP-counter population scores
   (fibroblasts, endothelial, cytotoxic lymphocytes, T cells, monocytic lineage).
3. **Attributes** by computing Spearman ρ of the signature score against each composition axis,
   with bootstrap confidence intervals, and reporting the maximum |ρ|.
4. **Controls for shared genes** with a gene-disjoint test: genes common to the signature and
   the fibroblast marker panel are removed and the correlation recomputed, so a high ρ cannot
   be dismissed as mere gene overlap.
5. **Returns a verdict** on calibrated tiers of max |ρ|: **composition-dominated** (≥0.70),
   **composition-associated** (0.40–0.70), **composition-independent** (<0.40).

The step is deterministic given a seed, requires only the expression matrix (references are
fetched from their official sources with checksums), and adds one table row per signature. It
is intended to run alongside, not instead of, existing QC.

## 3. Methods

**Signatures.** All 50 MSigDB Hallmark gene sets (Liberzon *et al.* 2015), via `msigdbr`
7.5.1 (bundled data; EMT set validated against the project's frozen 198-gene version, 195/200
overlap).

**Bulk cohorts (nine).** Colorectal: GSE39582 (n=452), GSE143985 (n=91), GSE41258 (n=183),
TCGA-COAD (n=286, Illumina HiSeq RSEM, log2). Breast: GSE20685 (n=327). Lung adenocarcinoma:
GSE31210 (n=246). Ovarian: GSE9891 (n=285). Gastric: GSE62254 / ACRG (n=300). All microarray
cohorts processed identically: probe→gene median collapse, log2. A tenth cohort (GSE103479,
Almac Xcel FFPE) was **excluded with cause**: its composition estimates are near-degenerate
(MCP fibroblast range 5.32–6.16, SD 0.15), so composition confounding is not assessable there;
it is not reported as a cohort of "clean" signatures.

**Composition validation.** For CRC cohorts, pathway-audit's computed composition was checked
against the project's independently precomputed values: Pearson r ≥ 0.997 (microarray
GSE39582) and r = 1.0000 (TCGA-COAD, all seven axes).

**Single-cell cohort.** GSE132465 (Lee *et al.* 2020), colorectal, 63,689 cells with
author cell-type annotations (T, B, Myeloid, Mast, Stromal, Epithelial/tumour). Per-cell:
signatures scored on log2-CPM per cell, then averaged within cell type. Pseudobulk: raw UMI
summed per patient → CPM/log2; **cell-type fractions counted from the labels** used as the
composition matrix (no estimation). Primary analysis is tumour-only (23 patients); including
the 10 normal samples strengthens the effect.

**Tools.** *sigQC* 0.1.24 (`make_all_plots`), the archived CRAN release, run unmodified; its
own `radarchart_table.txt` is the authoritative output. The headline *sigQC* axis used here is
**scoring robustness**, the mean agreement of its mean/median/PC1 scoring methods — *sigQC*'s
endorsement that a signature is robustly scorable (threshold ≥0.70 for "endorsed"). *pathway-
audit* run with n_boot=1000, n_null=100, fixed seed.

**Statistics.** Per cohort, Spearman ρ between *sigQC* scoring robustness and pathway-audit
max composition |ρ| across the 50 signatures; quadrant counts at the 0.70 thresholds.

## 4. Results

### 4.1 A single-signature head-to-head makes the gap concrete (Fig. 1)

On GSE39582, the 198-gene Hallmark EMT signature is rated by *sigQC* at the **100th percentile
against 20 random size-matched gene sets on all nine of its QC axes** — by its own metrics an
exemplary signature. On the identical matrix, pathway-audit returns **composition-dominated**:
ρ = 0.95 with the MCP fibroblast estimate, and ρ = 0.944 in the gene-disjoint test (shared
genes removed), i.e. the association is not an artefact of overlapping genes. The original
project finding (EMT–stroma ρ) reproduced to three decimals (0.909 vs 0.9097).

### 4.2 Across all Hallmark signatures and CRC cohorts, sigQC quality tracks confounding (Fig. 2)

Sweeping all 50 signatures across the three CRC microarray cohorts (150 signature×cohort
cases): of the 85 cases *sigQC* rates robustly scorable, **45% are composition-dominated and
78% carry some composition confounding**; **no composition-dominated case falls below *sigQC*'s
bar**. The two tools do not merely disagree — *sigQC* robustness and composition |ρ| are
**positively** correlated (pooled Spearman +0.61, p=9×10⁻¹⁷): the more robustly scorable
*sigQC* judges a signature, the more likely it is composition-driven, because the co-expression
that reads as coherence is the shared composition signal.

### 4.3 The effect generalises across tissue and platform (Fig. 3)

Repeating the sweep on four further tumour tissues (breast, lung, ovarian, gastric; all
GPL570, so tissue rather than platform is the variable) and on RNA-seq (TCGA-COAD) gives a
**positive Spearman in every one of the nine bulk cohorts** (Table 1; ρ = +0.48 to +0.84).
Pooled over the nine bulk cohorts (400 signature×cohort cases), **of 226 signatures *sigQC*
endorses, 82% are composition-confounded and 44% composition-dominated**. On RNA-seq the
relationship is the strongest of all (ρ = +0.72; 69% of endorsed signatures composition-
dominated), consistent with RNA-seq's wider dynamic range giving composition more room to
express. Eleven Hallmark signatures — all immune/stromal programmes, including EMT, allograft
rejection, inflammatory response, IL6/JAK/STAT3 and IFN-γ — are *sigQC*-endorsed and
composition-dominated in CRC and in all four additional tissues.

*Honest refinement:* in CRC exactly zero composition-dominated signatures fell below *sigQC*'s
bar; across the additional tissues 5 of 45 do. The clean "every dominated signature passes
*sigQC*" is therefore a CRC extreme — the general statement is 89%, not 100%.

### 4.4 Single-cell ground truth confirms the mechanism and removes circularity (Fig. 4)

In bulk, composition is estimated from expression, raising a circularity concern. Single-cell
data resolves it. Scoring each signature in every one of 63,689 annotated cells
(GSE132465): the signatures pathway-audit calls composition-dominated concentrate in
stromal/immune cells and are near-zero in tumour cells — **EMT mean per-cell z = +0.92 in
stromal cells vs +0.06 in epithelial (tumour) cells**, a 15-fold gap; angiogenesis,
coagulation, IFN-γ, inflammatory response and others follow the same pattern. The control is
exact: the signatures scoring highest in tumour cells — oxidative phosphorylation, MYC targets,
E2F targets, mTORC1 — are precisely those pathway-audit calls composition-**independent** in
bulk. Building pseudobulk profiles with **counted** cell-type fractions as composition (no
estimation) reproduces the bulk pattern: 30/50 signatures composition-dominated (led by true
stromal fraction), Spearman(*sigQC* robustness, |ρ| vs counted fraction) = +0.57 (p=2×10⁻⁵),
and of 29 *sigQC*-endorsed signatures 23 are composition-dominated and none independent.

### Table 1. Per-cohort summary (50 Hallmark signatures each)

| Cohort | n | Platform | Modality | Composition-dominated | ρ(sigQC, comp) | sigQC-endorsed | …of which dominated / independent |
|---|---|---|---|---|---|---|---|
| GSE39582 (CRC) | 452 | Affymetrix | microarray | 11 | +0.48 | 32 | 11 / 13 |
| GSE143985 (CRC) | 91 | Affymetrix | microarray | 16 | +0.84 | 24 | 16 / 1 |
| GSE41258 (CRC) | 183 | Affymetrix | microarray | 11 | +0.58 | 29 | 11 / 5 |
| GSE20685 (breast) | 327 | GPL570 | microarray | 12 | +0.60 | 25 | 10 / 2 |
| GSE31210 (lung) | 246 | GPL570 | microarray | 11 | +0.49 | 19 | 8 / 0 |
| GSE9891 (ovarian) | 285 | GPL570 | microarray | 13 | +0.52 | 34 | 13 / 11 |
| GSE62254 (gastric) | 300 | GPL570 | microarray | 9 | +0.71 | 31 | 9 / 5 |
| TCGA-COAD (CRC) | 286 | Illumina HiSeq | RNA-seq | 23 | +0.72 | 32 | 22 / 3 |
| GSE132465 (CRC) | 23 | 10x (pseudobulk) | scRNA-seq | 30 | +0.57 | 29 | 23 / 0 |

## 5. Discussion

Across five tumour tissues, two bulk platforms and single-cell ground truth, a signature's
standard-QC quality does not indicate freedom from tissue-composition confounding — the two are
positively associated. The mechanism is not mysterious: *sigQC*'s coherence and
scoring-robustness axes reward tight co-expression, and for immune/stromal gene sets that
co-expression *is* the shared composition signal. A composition-driven signature is therefore
an exemplary signature by existing QC, which is exactly why an explicit attribution step is
needed.

pathway-audit is that step, and it is complementary, not competitive: *sigQC* answers "is this
signature coherent and reproducible?"; pathway-audit answers "is that coherence tissue
composition?". The single-cell result shows the verdicts are mechanistically correct — a
"dominated" call corresponds to the signature being physically expressed by non-tumour cells,
and an "independent" call to a tumour-intrinsic programme.

**Relation to prior work.** None of the individual pieces is novel: composition confounding of
signatures (Venet *et al.* 2011), ESTIMATE, MCP-counter and *sigQC* all predate this
work. The contribution is the integration — an automated, calibrated attribution QC step — and
the evidence that the field's standard QC leaves this blind spot open, demonstrated at a
breadth and resolution not previously reported.

## 6. Limitations

- *sigQC*-endorsed is defined at a chosen robustness threshold (0.70); the central result (the
  positive ρ) is threshold-free, but the quadrant counts depend on the cut.
- pathway-audit's composition estimators are themselves expression signatures in bulk; the
  gene-disjoint test and, decisively, the single-cell counted-fraction analysis address the
  resulting circularity, but on bulk alone the concern cannot be fully excluded.
- All data are tumour tissue; the single-cell analysis is one cohort and one tissue
  (colorectal, n=23 pseudobulk patients — the per-cell analysis, n=63,689, is the
  statistically strong one). Non-tumour tissue and single-cell breadth across tissues are not
  tested.
- GSE103479 is excluded because composition is not assessable on that platform; this is a
  scope limit, not evidence that its signatures are clean.
- This is a QC/tooling contribution. It does not report a new biological discovery, and the
  confounding it surfaces is a known phenomenon.

## 7. Data and code availability

Public datasets: GEO GSE39582, GSE143985, GSE41258, GSE20685, GSE31210, GSE9891, GSE62254,
GSE132465; TCGA-COAD via UCSC Xena. References: MSigDB Hallmark (`msigdbr`), ESTIMATE
(R-Forge v1.0.13), MCP-counter marker panel. Code, the pathway-audit implementation and all
analysis scripts: https://github.com/AKULA-PRASAD/colorectal-cancer-pathway-audit (the paper's
own scripts are in `paper/analysis/`, with a README giving run order and the data sources). Figures
and per-signature tables for every cohort are provided (`crosstab_*.csv`, `paper_table1.csv`).

## Figure legends

**Fig. 1.** Single-signature head-to-head on GSE39582. Left: *sigQC* rates EMT at the 100th
percentile vs 20 random gene sets on all nine axes. Right: pathway-audit composition
correlation (ρ = 0.95, fibroblasts). (`figures/fig1_headtohead.png`)

**Fig. 2.** All 50 Hallmark signatures × 3 CRC cohorts (150 cases). (A) *sigQC* robustness vs
pathway-audit composition |ρ|, coloured by verdict; Spearman +0.61. (B) Composition tiers
within *sigQC*-endorsed vs not. (`figures/fig2_crc_sweep.png`)

**Fig. 3.** Generalisation across five tissues and onto RNA-seq. (A) Per-cohort Spearman, all
positive. (B) Composition tiers among *sigQC*-endorsed signatures per cohort.
(`figures/fig3_tissue_rnaseq.png`)

**Fig. 4.** Single-cell ground truth (GSE132465, 63,689 cells). (A) Mean per-cell signature
score by cell type — composition-dominated signatures peak in stromal/immune, ~0 in tumour.
(B) Pseudobulk *sigQC* robustness vs pathway-audit |ρ| against counted cell-type fractions.
(`figures/fig4_singlecell.png`)

## References (to be completed/formatted to journal style)

1. Dhawan A, Barberis A, Cheng W-C, *et al.* sigQC: a procedural approach for standardising the
   evaluation of gene signatures. *Nat Protoc.* 2019;14:1377–1400.
2. Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly
   associated with breast cancer outcome. *PLoS Comput Biol.* 2011;7(10):e1002240.
3. Yoshihara K, Shahmoradgoli M, Martínez E, *et al.* Inferring tumour purity and stromal and
   immune cell admixture from expression data. *Nat Commun.* 2013;4:2612. (ESTIMATE)
4. Becht E, Giraldo NA, Lacroix L, *et al.* Estimating the population abundance of
   tissue-infiltrating immune and stromal cell populations using gene expression. *Genome Biol.*
   2016;17:218. (MCP-counter)
5. Liberzon A, Birger C, Thorvaldsdóttir H, *et al.* The Molecular Signatures Database Hallmark
   gene set collection. *Cell Syst.* 2015;1(6):417–425.
6. Lee H-O, Hong Y, Etlioglu HE, *et al.* Lineage-dependent gene expression programs influence
   the immune landscape of colorectal cancer. *Nat Genet.* 2020;52(6):594–603. (GSE132465)
7. Marisa L, de Reyniès A, Duval A, *et al.* Gene expression classification of colon cancer into
   molecular subtypes. *PLoS Med.* 2013;10(5):e1001453. (GSE39582)
8. Cancer Genome Atlas Network. Comprehensive molecular characterization of human colon and
   rectal cancer. *Nature.* 2012;487:330–337. (TCGA-COAD)
9. Okayama H, Kohno T, Ishii Y, *et al.* Identification of genes upregulated in ALK-positive and
   EGFR/KRAS/ALK-negative lung adenocarcinomas. *Cancer Res.* 2012;72:100–111. (GSE31210)
10. Tothill RW, Tinker AV, George J, *et al.* Novel molecular subtypes of serous and
    endometrioid ovarian cancer. *Clin Cancer Res.* 2008;14:5198–5208. (GSE9891)
11. Cristescu R, Lee J, Nebozhyn M, *et al.* Molecular analysis of gastric cancer identifies
    subtypes associated with distinct clinical outcomes. *Nat Med.* 2015;21:449–456. (GSE62254)
