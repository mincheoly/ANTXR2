# GCA re-alignment: results

Re-alignment finished 2026-11-26; analysis chain re-run on the full set 2026-11-29.
STARsolo 2.7.11b, Cell Ranger-matching settings, three counting modes per library
(`Gene` exon-only, `GeneFull_Ex50pAS`, `GeneFull`).

## 1. The library set

| | count | |
|---|---|---|
| Libraries aligned and validated | **122** | 176,794 cells, 36,601 genes |
| Excluded | 1 | `HT-243_small-intestine`, see `realign/libs_excluded/README.md` |
| Produced per-group factors | 103 | 17 absent from `healthy_reference.h5ad`, 2 with no group >= 30 cells |

Two independent validation checks, both passing on all 122:

- **Completeness** — npz cell count equals the published barcode list. Cannot fail
  for depth reasons: the matrix is reindexed onto the whitelist, so it always
  carries the right number of cells however few reads were recovered.
- **Depth** — `realign/depth_qc.csv`. Median UMIs/cell: min 1001, median 5356,
  max 20,863. Cells under 200 UMIs: **zero in every library**. This is the check
  that caught the excluded library (median 11 UMIs/cell, 97.6% under 200).

## 2. The exon-only re-count reproduces the published matrix

`realign/libs_check.csv`, 122 libraries against released GCA Extended+ counts for
the same cells:

| | median | range |
|---|---|---|
| gene-level Spearman | 0.9989 | 0.904 - 0.9999 |
| per-cell total Spearman | 1.0000 | 0.966 - 1.0000 |
| released / recount | 0.9931 | 0.805 - 1.000 |

5 libraries fall below 0.99 gene-Spearman, together 836 cells (0.47% of the set).
The pipeline reproduces the published quantification, so the intron-inclusive
counts from the same runs are trustworthy.

## 3. Intron counting is not cell-type neutral for ANTXR2

`realign/factors/groups.csv`, median over samples:

| group | samples | cells | library gain | rho(lf_share, span) | ANTXR2 lf_share | ANTXR2 pct |
|---|---|---|---|---|---|---|
| Epithelial | 94 | 108,202 | 1.168 | 0.788 | **+1.178** | 86.0 |
| Fibroblast | 81 | 62,528 | 1.242 | 0.780 | **+0.558** | 75.9 |

`lf_share` is the log2 shift in a gene's share of the library when intronic reads
are counted, i.e. what a CP10k value does.

- The mechanism behaves as expected: `lf_share` tracks log10 gene span at
  rho ~0.78 in every group. Longer gene, more to gain.
- **Counting introns raises ANTXR2's library share 2.26x in epithelium but only
  1.47x in fibroblasts** (a 0.62 log2 gap). The overall library gain runs the
  other way (fibroblasts 1.242 > epithelium 1.168), so this is specific to
  ANTXR2, not a normalisation effect.
- Direction: exon-only data **under-represents epithelial ANTXR2 relative to
  fibroblast ANTXR2**. Part of any stromal-over-epithelial ANTXR2 enrichment seen
  in the exon-only GCA is an intron-counting artifact. Measured on the same reads.

## 4. The factors explain much, but not all, of the cross-atlas excess

`realign/validate/comparison.csv`, chemistry-matched factors (52-55 libraries),
GCA 3' v2 arm. `observed` = log2 library-share ratio, intron-inclusive atlas over
exon-only GCA; `predicted` = measured `lf_share` for the same group.

| group | atlas | genes | rho(obs, pred) | slope | ANTXR2 obs | pred | resid |
|---|---|---|---|---|---|---|---|
| Fibroblast | Tabula Sapiens | 14,302 | 0.638 | 1.105 | 1.293 | 0.599 | 0.694 |
| Fibroblast | IBDverse | 13,597 | 0.695 | 1.250 | 1.807 | 0.599 | 1.208 |
| GutEpithelial | Tabula Sapiens | 16,725 | 0.655 | 1.309 | 2.516 | 1.245 | 1.271 |
| GutEpithelial | IBDverse | 16,151 | 0.745 | 1.424 | 3.017 | 1.245 | 1.771 |

The 3' v3 arm has only **2** matched factor libraries, so treat it as indicative
only. The legacy 2-sample sigmoid / 1-sample gingiva sources are retained in the
output as a cross-check, not as an input.

## 5. Span-matched: a residual excess survives both corrections

ANTXR2 is at the **96.8th percentile of gene span**, and `rho_span_resid` is still
+0.23 to +0.53 after subtracting the predicted factor — the correction
under-corrects for length, so a percentile against all genes is inflated.
Comparing ANTXR2 only against genes within +/-0.1 log10 of its own span
(~650-680 genes):

| group | atlas | pct vs all genes | pct vs span-matched | excess over matched median |
|---|---|---|---|---|
| Fibroblast | Tabula Sapiens | 79.0 | 67.5 | +0.386 |
| Fibroblast | IBDverse | 81.3 | 68.3 | +0.327 |
| GutEpithelial | Tabula Sapiens | 86.0 | 73.9 | +0.664 |
| GutEpithelial | IBDverse | 94.2 | 86.0 | +0.700 |

(A +/-0.2 window gives the same answer to within 0.04 log2.)

**Conclusion.** Three things each take a share of the cross-atlas ANTXR2 gap:
the intron-counting factor (rho 0.64-0.75 across all genes), gene length (span
matching costs ANTXR2 ~10 percentile points), and a residual of +0.33 to +0.70
log2 that neither explains. The residual is about twice as large in epithelium as
in fibroblasts.

So correcting for intron counting does **not** make absolute ANTXR2 levels
comparable across quantification classes. The standing rule holds: compare
absolute values and ratios only within a class, and keep cross-atlas claims in the
within-atlas coupling register.

## Scripts

`gca_realign_queue.py` (alignment) -> `gca_realign_check.py` (vs released) ->
`gca_realign_factors.py` (per group x gene factors) -> `gca_realign_validate.py`
(cross-atlas). All three analysis scripts were patched on 2026-11-29 to read the
queue's npz; before that they only handled the 3 pre-queue `Solo.out` samples,
and `validate.py` silently dropped every library outside its hardcoded
`SAMPLE_CHEM`, resting the whole comparison on 2 fibroblast and 1 epithelial
sample.

## 6. Downstream: Figure 1 rebuilt (2026-11-29)

- `scripts/fig1_realigned_cells.py` turns the 105 libraries with healthy-reference
  cells (165,164 cells) into Figure 1 per-cell tables, intron-inclusive and exon-only.
- Only adult small-intestine fibroblasts among Figure 1's GCA inputs were
  re-aligned (5 of 7 donors at >= 20 cells). On those donors the exon re-count
  matches the release (ANTXR2 0.62 vs 0.63 CP10k), and intron counting moves
  ANTXR2 +0.55 log2.
- 1b: GCA small intestine uses its own intron-inclusive counts; other GCA organs
  and the dermal atlas are converted with chemistry-matched medians from this
  run. Gingiva 69 -> 60 (4.2x -> 3.7x the median organ), skin 41 -> 39; both
  intestines at the median. Old tables and panels kept in
  `fig1/{tables,panels}_pre_realign_2026-11-29/`.
- S1 rebuilt on all libraries.
