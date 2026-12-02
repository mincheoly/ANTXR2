# Open items

What is still owed or undecided, as of 2026-12-02. Remove an item when it is
settled: put the outcome in `story/STORY.md` or `story/DECISIONS.md`, and a
dated line in `notes/LOG.md`. Closed analyses (A1–A11) are indexed in
`notes/evidence/analyses.md`.

## Analyses

| # | Analysis | Unlocks | Status |
|---|---|---|---|
| A12 | Re-alignment beyond GCA small intestine (public reads, exon-only in use): other GCA organs for 1b / D4 (~121 libraries, ~5 TB raw, ~6–8 days on the same queue); dermal atlas (21 studies, mixed chemistries incl. MARS-seq and Seq-Well; several TB plus per-chemistry setup) | 1b, D4, 2b skin (Extended Data) | Owed; user decision before any download (D6). Parikh 2019 and HTEC are exon-only by decision, not owed |
| — | *Optional:* Tabula Sapiens fibroblasts, pooled across tissues, as a third fibroblast dataset (intron-inclusive, like IBDverse). Check the cell count first | 2b | To do |

## Figures

- **Figure 1, panels c–d.** The IBDverse UMAP and the crypt-to-surface level
  boxes (`fig1cd`) are drawn and in the assembled Figure 1, but the
  three-figure plan does not place them: the UMAP also appears inside 2a, and
  1d is the healthy-state level that 3b builds on. Keep, move or drop.
- **Figure 1, leftover titles.** 1a's body-wide label placement, and
  `fig1_panels.py`'s own `main()` (the a–e layout of 2026-11-22, superseded
  by `fig1_assemble.py`), still carry in-panel titles.
- **Palette.** The pastel theme is applied to Figure 3 only. Figures 1–2 are
  not switched; the 2c heatmap would need a pastel diverging scale.
- **Figure 3 significance marks.** "k/n up" per box vs stars: not settled.
- **Figure 3 size.** 7.0 × 9.05 in, near the page limit.
- **Figure 3 overlap.** Human dermal fibroblasts (Hagai) appear in both 3d
  and 3f.
- **HTEC in 3d.** The 5 time points × 2 donors are not independent
  replicates, so no test is drawn.
- **Extended Data.** Not assembled; the list is in `story/STORY.md`.
- **Script names.** Panel scripts keep older letters (`fig2f_htec.py` writes
  2e; `fig2d_epi_mean.py` writes `figED_typeI`; `fig2c_fib_ifn.py` writes an
  Extended Data panel). Rename, or leave as is.

## Wording

- **The claim's "Exogenous stimulation shows why".** Figure 3 states that the
  in vivo rise is not shown to be interferon-driven (the ANTXR2 rise does not
  track the ISG rise; no type I stimulation of human gut epithelium). The
  claim's "shows why" may read stronger than that. Align it, for example to
  "shows that interferon can raise it".

## Future work (Discussion; not for submission, D9)

Human vs mouse (and macaque) fibroblasts ± IFN-β; r9 CRISPRi; STAT1/2
CUT&RUN in CD14+ vs FCGR3A+ monocytes and fibroblasts ± IFN-β; a great-ape
fibroblast or monocyte IFN stimulation; a functional readout (collagen VI
uptake ± IFN-β). The paper's claims must stand on the public data alone, so
mechanism wording stays at "candidate" and "open".
