# ANTXR2 in public bulk interferon data (CytoSig compendium; A14)

For the reviewer question "is ANTXR2 an interferon-stimulated gene in bulk
data, outside your own datasets?" Not for the figures (user, 2026-12-03).

Script: `scripts/cytosig_ifn.py` (run with `python -I`); tables in
`/data/antxr2/cytosig/out/`. Source: Jiang et al. 2021 Nat Methods (CytoSig);
Mendeley Data 10.17632/4fyw6y3mg4 v3, `diff.merge.gz` (log2 fold change,
treatment vs control, 19,918 genes × 2,056 profiles; sha256 checked) and
`meta_info.gz`. CytoSig's released model (`signature.centroid`, 4,881 genes)
does not include ANTXR2, so only the per-profile matrix answers this.

## Method

- **Unit.** A profile is one treatment × condition × time × dose in one GEO /
  ArrayExpress series. The profiles of one series are not independent, so the
  unit is study × cell condition × interferon class (type I = IFN-α or -β;
  II = IFN-γ; III = IFN-λ), the median over its profiles.
- **Active units.** For types I and III, the ISGF3 score (mean of MX1, IFIT1
  and ISG15) is ≥ 1 log2; for IFN-γ, the GAF score (mean of IRF1 and GBP1) is
  ≥ 1. 235 of 261 units pass.
- **Percentile.** ANTXR2's percentile among all genes in each profile. This
  makes arrays and RNA-seq comparable.
- **Up / down.** "Up" means log2FC > 0; "≥ 1.2×" means log2FC > 0.26.
- **Excluded or flagged.**
  - ANTXR2 is absent from U133A-family arrays (188 profiles across all
    cytokines; 48 of the interferon profiles).
  - One re-deposit was dropped: GSE76340 fibroblasts + IFN-γ is identical to
    GSE38798 (r = 1.000).
  - Two units are already in our figures: E-MTAB-5919 (Hagai, 3d / 3f) and
    GSE36287 (Swindell, 3d). They are flagged and left out of the
    "independent" counts below.
- **Cell groups** come from CytoSig's condition labels by explicit rules (in
  the script). "Cell line" includes the cancer lines, Huh7 and THP-1.

## Results

**Type I interferon: weak and cell-type-dependent, as in our data.**

| Cell group (active units) | Units (studies) | Up | ≥ 1.2× up / down | Median log2FC | Median percentile |
|---|---|---|---|---|---|
| All | 125 (99) | 75 | 24 / 13 | +0.04 | 63rd |
| Fibroblasts | 13 (12) | 12 | 5 / 0 | +0.20 | 86th |
| Monocytes / macrophages | 13 (12) | 9 | 6 / 3 | +0.23 | 88th |
| Dendritic cells | 5 (5) | 3 | 1 / 0 | +0.09 | 66th |
| T / B lymphocytes | 12 (9) | 5 | 1 / 3 | −0.05 | 39th |
| Cell lines | 37 (28) | 17 | 4 / 2 | −0.02 | 45th |
| Keratinocytes | 3 (2) | 2 | 0 / 0 | +0.00 | 53rd |
| Hepatocytes | 4 (4) | 2 | 1 / 1 | −0.02 | 47th |

- **Fibroblasts.** 11 of 12 independent units are up (Hagai's is also up,
  +0.38; ours, +0.53). The one exception is BJ foreskin fibroblasts (−0.15).
  Wilcoxon p = 0.002 over the 13 units. Across fibroblast studies, ANTXR2's
  rise tracks the strength of the ISGF3 response (Spearman 0.55, n 13).
- **Monocytes / macrophages.** IFN-β raised ANTXR2 in 5 of 5 units (median
  +0.94); IFN-α in 4 of 8.
- **T and B cells, keratinocytes.** No rise, as in Kang and Swindell.
- **Cell lines.** No rise.

**Not a canonical ISG.** Each gene's median log2FC was taken over the 125
active type I units. ANTXR2's median (+0.044) ranks 1,313 of 15,178 genes
(91st percentile); MX1 ranks 5th. Under IFN-γ ANTXR2 ranks 1,502 of 15,070
(90th); IRF1 ranks 7th.

**IFN-γ: cell-type-dependent in the opposite direction by lineage.**

| Cell group (active units) | Units (studies) | Up | ≥ 1.2× up / down | Median log2FC |
|---|---|---|---|---|
| All | 101 (80) | 60 | 36 / 18 | +0.07 |
| Monocytes / macrophages | 31 (26) | 21 | 16 / 6 | +0.30 (p 0.019) |
| Fibroblasts | 6 (5) | 4 | 2 / 0 | +0.13 |
| Keratinocytes | 7 (6) | 2 | 1 / 4 | −0.33 |
| Airway / other epithelium | 4 (4) | 1 | 1 / 2 | −0.27 |
| Endothelial | 3 (3) | 1 | 0 / 0 | −0.07 |
| Cell lines | 27 (24) | 13 | 4 / 4 | −0.01 |

- **Epithelium.** Independent data confirm the epithelial result:
  - Keratinocytes, our Swindell set aside: GSE76340 −2.00, GSE124939 −0.57
    (SLE) and −0.33 (normal); one study up (GSE53751, +0.60).
  - Primary airway: NHBE −0.68, nasal epithelium −0.29.
- **Myeloid cells: IFN-γ raises ANTXR2.** Our data have no myeloid cells
  under IFN-γ.
  - The myeloid rise does not track ISGF3 targets (Spearman +0.07) or GAF
    targets (−0.16), so it is not a secondary type I response visible in this
    data.
  - It is not uniform: 6 units fall ≥ 1.2×, two by 2-fold or more (GSE120944
    −1.99, GSE98368 −1.01).
- **Fibroblasts.** IFN-γ raises ANTXR2 in 4 of 6 units. Fibroblasts mount a
  strong ISGF3-target response to IFN-γ (median ISGF3 score 3.1).

**Type I vs IFN-γ in the same study and cells** (24 pairs, 16 studies): no
overall lean. Type I is higher in 13 of 24 (median difference +0.04,
Wilcoxon p = 0.29).
- The lean holds in epithelium: keratinocytes 3 of 3 pairs, nasal epithelium
  1 of 1.
- It does not hold in fibroblasts (1 of 3) or cell lines (3 of 6).
- In monocytes / macrophages type I is higher in 3 of 4 pairs, but IFN-γ
  also raises ANTXR2.

**IFN-λ.** 9 active units. Primary hepatocytes are up 3 of 3 (median +0.53);
the cell lines are not.

**Other cytokines: interferon is not ANTXR2's only or largest inducer.**
- **Fibroblasts** (same unit rule):
  - TNF: up in 6 of 7 studies, median +0.71 (1.6×), 5 at ≥ 1.2×.
  - IFN-α / -β / -γ: +0.17 / +0.20 / +0.13.
  - IL-1β: +0.04.
  - TGF-β1 lowers ANTXR2: median −0.32, 18 of 31 units down ≥ 1.2×, 3 up.
- **TNF and interferon in fibroblasts.**
  - Two TNF units also carry an ISG response (GSE31064 MX1 +6.2, GSE92466
    +4.7), consistent with TNF-induced IFN-β.
  - Three rise without much of one: GSE40560 +1.51 with MX1 +0.9; GSE98624
    +1.03 with MX1 +1.2; IMR-90 +0.45 with MX1 +2.9.
- **Monocytes / macrophages.** IFN-β +0.94 and IFN-γ +0.24 are the largest
  rises. IL-4 lowers ANTXR2 (−0.14; 13 of 33 down ≥ 1.2×); TNF does not raise
  it (−0.12).
- **Pooled across cell types** (which mixes lineages), several growth factors
  rank above the interferons by median: HGF +0.24, CXCL12, CD40L, M-CSF,
  FGF2.

## Reading

- **What replicates.** The bulk compendium reproduces the weak,
  cell-type-dependent type I induction in independent studies:
  - Fibroblasts are consistently up (11 of 12 independent studies, about
    1.15×), and the size tracks ISGF3 strength.
  - So are monocytes and macrophages.
  - T and B cells, keratinocytes and cell lines are not.
  - ANTXR2 is a modest responder (top ~9% of genes), not a canonical ISG.
- **The IFN-γ statement holds only in epithelium.** The story's IFN-γ
  statement rests on three epithelial systems (HTEC airway, keratinocytes,
  mouse colon organoids). Public data agree for epithelium but not for
  myeloid cells, where IFN-γ raises ANTXR2 in 21 of 31 units. Fibroblasts lean
  the same way, though with few units.
- **TNF.** In fibroblasts TNF raises ANTXR2 at least as much as type I
  interferon, partly without an ISG response.

Decided (D19, 2026-12-03): the story's IFN-γ clause is stated for epithelium;
this analysis stays out of the text and figures, ready for review.
