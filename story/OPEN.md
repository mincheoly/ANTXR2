# Open items

What is still owed or undecided, as of 2026-12-02. Remove an item when it is
settled: put the outcome in `story/STORY.md` or `story/DECISIONS.md`, and a
dated line in `notes/LOG.md`. Closed analyses (A1–A14) are indexed in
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
- **Tabula Sapiens: in 1b since 2026-12-02 (D15).** 5 donors, rank 8 of 20
  on COL6/ANTXR2 (1.12× the median), 3rd on ANTXR2; not highlighted. TS
  "tendon cell" in the same samples: 4 donors on 10x, 20–109 cells each,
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

Decision owed: whether to add more contracture tissue to 1b beyond Tabula
Sapiens muscle. Synovium, the single enthesis donor, Kedlian and the CP set
each need a go-ahead (D6). Any added tissue stays outside the a priori HFS
accent set (D15). The caption can name tendon and joint as the gap.

## Figures

- **Figure 1, leftover titles.** 1a's body-wide label placement, and
  `fig1_panels.py`'s own `main()` (the a–e layout of 2026-11-22, superseded
  by `fig1_assemble.py`), still carry in-panel titles.
- **Figure 1 size.** Assembled from 1a + 1b it is 7.2 × 10.3 in: wider
  than Figures 2–3 (7.0 in) and taller than a page.
- **Old 1c UMAP colours.** `fig1cd_row.py`'s UMAP (old 1c, in no current
  figure) still uses generic categorical hues (orange enterocytes, blue stem)
  that clash with D16's meanings. Recolour only if it returns as Extended Data.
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

## Wording

- **IFN-γ statement vs public bulk data (A14; decision owed).** The story's
  "not by IFN-γ, even at matching canonical ISG induction" (D18) rests on
  three epithelial systems. CytoSig agrees for epithelium (keratinocytes 4 of
  7 units down ≥ 1.2×, primary airway 2 of 2 down) but not for myeloid cells:
  IFN-γ raises ANTXR2 in monocytes / macrophages (21 of 31 units, median
  +0.30, not tracking ISGF3 targets) and in 4 of 6 fibroblast units. Options:
  scope the γ clause to epithelium ("in epithelium, not by IFN-γ") and say
  IFN-γ raises it in macrophages in public data; or reword the qualifier.
  Detail: `notes/evidence/cytosig_bulk.md`.
- **TNF in fibroblasts (A14).** In public fibroblast data TNF raises ANTXR2
  (6 of 7 studies, median 1.6×) at least as much as type I interferon, three
  of them without much ISG response; TGF-β1 lowers it (18 of 31 units). A
  Discussion sentence is owed: interferon is one inducer, not the only one;
  the inflamed-gut rise (3b, 3c) may have more than one driver.
- **Novelty sentence.** No report of ANTXR2 / CMG2 as interferon-inducible was
  found in one web search (2026-12-02). The Interferome lookup stays dropped
  (D9); a PubMed search is owed before any "first" wording.
- **AS paragraph (Discussion).** The two AS papers (Mod Rheumatol 2015,
  miR-124 / ANTXR2; Nat Commun 2025, IFN signature and TNF inhibitor
  response) were checked at abstract level only.
- **Public JAK-inhibitor data.** A reanalysis (e.g. IBD biopsies before and
  after tofacitinib or upadacitinib) could test interferon dependence in vivo;
  not searched yet, and any download needs a go-ahead (D6).

## Future work (Discussion; not for submission, D9)

JAK-inhibitor dependence and IFNAR blockade at baseline (does tonic interferon
set ANTXR2's level and the fibroblast coupling?); type I and IFN-λ at matched
ISGF3 strength (S3a); human vs mouse (and macaque) fibroblasts ± IFN-β; r9 CRISPRi; STAT1/2
CUT&RUN in CD14+ vs FCGR3A+ monocytes and fibroblasts ± IFN-β; a great-ape
fibroblast or monocyte IFN stimulation; a functional readout (collagen VI
uptake ± IFN-β). The paper's claims must stand on the public data alone, so
mechanism wording stays at "candidate" and "open".
