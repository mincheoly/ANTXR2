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

### Contracture tissues in 1b: tendon, joint, muscle (checked 2026-12-02)

1b has no tendon, joint or skeletal muscle, the tissues behind contractures. The earlier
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


Skeletal muscle (interstitial fibroblasts are the main source of collagen VI in
muscle, Zou 2008; COL6 myopathies present with contractures):
- **Tabula Sapiens, on disk.** TS labels muscle fibroblasts (FAPs) "mesenchymal
  stem cell", so 1b's `contains("fibroblast")` filter drops them. By markers
  they are fibroblasts (PDGFRA in 92% of cells, DCN 100%). 5 donors, 22,058
  cells (abdominal wall, pelvic diaphragm), 10x 3′ v3, intron-inclusive. On
  the 1b scale (computed, not drawn): COL6/ANTXR2 18.5 (95% 14.4–23.7), 8th of
  20 organs, 1.12× the median, beside the gut; ANTXR2 1.88 CP10k, 3rd of 20.
  TS "tendon cell" in the same samples: 4 donors on 10x, 20–109 cells each,
  per-donor ratio 8.6–140; too few and too noisy to place.
- **Kedlian et al. 2024** (Nat Aging; CELLxGENE "Human skeletal muscle ageing
  atlas"): intercostal muscle, "Fibroblasts and Schwann cells", whole cells,
  12 donors, 20,611 cells, 10x 3′ v2/v3, h5ad 0.2 GB. Best external
  replication; counting mode not yet checked.
- **De Micheli et al. 2020** (GSE143704): 10 donors (43–81 y), a different
  muscle each, 10x 3′ v2, Cell Ranger 3 (exon-only); annotated matrix 40 MB.
  Reads public (~130 GB), so under D6 an exon-only use owes re-alignment.
- **Stewart et al. 2026** (GSE309114; Am J Physiol Cell Physiol 331:C13):
  gracilis from 3 children with cerebral-palsy contracture and 3 typically
  developing, whole cells, Cell Ranger 6.0.1 (exon-only by default); filtered
  h5 ~30 MB in total; reads in dbGaP (controlled), so exon-only is allowed.
  The only contracture single-cell set found; reports an expanded profibrotic
  FAP population. 3 vs 3, so descriptive at most.
- Not suitable: GSE130646 (one person), GSE200487 (one patient per
  condition), GSE310921 (spatial).

Decision owed: which contracture tissues go into 1b. Muscle from Tabula
Sapiens needs no download (fix the filter, rebuild 1b). Synovium, the single
enthesis donor, Kedlian and the CP set each need a go-ahead (D6). Any added
tissue stays outside the a priori HFS accent set. Alternative: state the
gap in the caption.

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
