# Figure 3 captions (stimulation; three-figure plan, D12)

Panel titles live here, not in the panels. Figure 3 is means only. It opens in
vivo, then the stimulation panels of `story/STORY.md` §4 (to be drawn).

## In vivo opening — `scripts/fig3_means.py`

### Level by state — `panels/fig3_mean_by_state.{svg,png}`

**Title (draft).** In inflamed Crohn's ileum, ANTXR2 is higher in progenitor and
villus enterocytes.

**Caption notes.** IBDverse ileum, one point per donor (≥ 20 cells): ANTXR2
pooled CP10k over the donor's cells in each absorptive-lineage population
(as in Figure 1d), healthy / CD uninflamed / CD inflamed; box + strip, log2
axis. Printed: inflamed / healthy ratio of donor means, bold when q < 0.05
(donor bootstrap 10,000 draws, BH over 7 populations; `mean_by_state.py`):
LGR5hi 1.0×, stem MKI67 1.2×, prog MKI67 1.2×, prog crypt OLFM4hi 1.0×,
prog/prec OLFM4hi 1.3×, prog/prec OLFM4lo 1.4×, top villus 1.6×. Healthy vs
uninflamed: nothing (q ≥ 0.39). One donor with no ANTXR2 count is drawn at the
axis floor.

### Same patient — `panels/fig3_paired.{svg,png}`

**Title (draft).** Within the same patient, epithelial ANTXR2 is higher in the
inflamed biopsy, which is interferon-high.

**Caption notes.** One point per patient (15: Martin 2019 CD ileum, 4, re-aligned
reads; Kong 2023 CD ileum 6 and colon 2, Parikh 2019 UC colon 3, released counts;
both sides of a pair counted the same way). Value: log2 inflamed / neighbouring
uninflamed biopsy, mean over the patient's epithelial populations (≥ 20 cells
each side). ANTXR2 up in 12 of 15 (mean +0.55, Wilcoxon p = 0.002); ISG score
(MX1, ISG15, IFIT1, IFIT3, IFI6, IFI44L, STAT1, IRF7) up in 14 of 15. Across
patient × population the size of the ANTXR2 rise does not track the ISG rise
(Spearman 0.17), so the panel shows co-occurrence, not dependence.
