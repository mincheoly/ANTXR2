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

### Tendon / joint in 1b (contractures; checked 2026-12-02)

1b has no tendon or joint, the tissues behind contractures. The earlier
single-nucleus tendon atlases (Achilles, quadriceps) were excluded as
unplaceable (nucleus vs cell skew 2.2–15.7×; `notes/history/HFS_ATLAS_NOTES.md`).
Whole-cell candidates:
- **Kendal et al. 2020** (Sci Rep 10:13939; 8 healthy, 11 diseased tendons):
  not usable as is. No data statement or deposit found (GEO, ArrayExpress);
  Cell Ranger 2.1, so exon-only; 6,433 ex vivo cells over 19 tendons, fewer
  from the healthy ones, which come from three sites. Needs the authors.
- **E-MTAB-14339**, healthy synovium, 3 donors (44 M, 65 F, 53 M): whole
  cells, 10x 3′ v3.1, Cell Ranger 7.2 (introns counted, the 1b scale, no
  conversion). Count matrices public, ~60 MB; reads in ENA. Meets 1b's
  2-donor minimum; needs our own fibroblast call. Caveat: HFS joint disease
  is periarticular, not synovial; joint is not in 1b's a priori HFS set.
- **E-MTAB-15133**, enthesis (tendon 5 mm above bone), same group and
  chemistry, Cell Ranger 7.2; only 1 healthy donor (71 M, autopsy), below
  1b's minimum. Matrix ~210 MB.
- Not suitable: GSE317327 (fetal, single-nucleus), GSE150482 (cultured
  tendon progenitors), GSE213803 (multiome nuclei, tendinopathy),
  E-MTAB-11937 (bulk).

Decision owed: add synovium (and the single enthesis donor?) to 1b, or state
the gap in the caption. Download needs a go-ahead (D6).

## Figures

- **Figure 1, leftover titles.** 1a's body-wide label placement, and
  `fig1_panels.py`'s own `main()` (the a–e layout of 2026-11-22, superseded
  by `fig1_assemble.py`), still carry in-panel titles.
- **Figure 1 size.** Assembled from 1a + 1b it is 7.2 × 10.3 in: wider
  than Figures 2–3 (7.0 in) and taller than a page.
- **Palette.** The pastel theme is applied to Figure 3 only. Figures 1–2 are
  not switched; the 2c heatmap would need a pastel diverging scale.
- **Figure 3 significance marks.** "k/n up" per box vs stars: not settled.
- **Figure 3 size.** 7.0 × 9.0 in, near the page limit.
- **Figure 3 overlap.** Human dermal fibroblasts (Hagai) appear in both 3d
  and 3f.
- **HTEC in 3d.** The 5 time points × 2 donors are not independent
  replicates, so no test is drawn.
- **Extended Data.** Not assembled; the list is in `story/STORY.md`.
- **Script names.** Panel scripts keep older letters (`fig2f_htec.py` writes
  2e; `fig2d_epi_mean.py` writes `figED_typeI`; `fig2c_fib_ifn.py` writes an
  Extended Data panel). Rename, or leave as is.

## Future work (Discussion; not for submission, D9)

Human vs mouse (and macaque) fibroblasts ± IFN-β; r9 CRISPRi; STAT1/2
CUT&RUN in CD14+ vs FCGR3A+ monocytes and fibroblasts ± IFN-β; a great-ape
fibroblast or monocyte IFN stimulation; a functional readout (collagen VI
uptake ± IFN-β). The paper's claims must stand on the public data alone, so
mechanism wording stays at "candidate" and "open".
