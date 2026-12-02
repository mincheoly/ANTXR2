# Fibroblasts: interferon is the shared hit across datasets

Evidence behind `story/STORY.md` (Figure 2b-c, Extended Data). Moved out of
the story's §3.1 on 2026-12-02 with numbers unchanged; status tags as in the
story. "PC § x" is section x of the lab notebook,
`notes/history/planning_summaries/program_coexpression.md`.

All GCA numbers in this section are from the re-aligned reads
(`landscape_gca_re_ref`; postnatal fibroblasts, 18 donors, 3.8k cells).

**What we have**
- **IBDverse vs GCA fibroblasts** [have] (`fig2/tables/2_fib_scatter.csv`).
  Six programs sit at the ≥ 90th matched-gene percentile in both: hallmark
  IFN-α response, hallmark IFN-γ response, CytoSig IFN-γ, CytoSig IL-27,
  CytoSig IL-10 and hallmark complement. Four are interferon or
  STAT1-signalling (IL-27) programs; the other two are inflammatory. No program
  is ≤ 10th in both. All five non-TF IFN programs sit at the 86th–100th
  percentile in GCA. The whole profiles agree only modestly (Spearman 0.36
  over 113 non-TF programs), so IFN is the shared extreme of two otherwise
  loosely related profiles.
- **Skin dermal atlas** [have] (PC § "Skin fibroblasts"; exon-only, not
  re-aligned: 21 source studies with mixed chemistries, A12). IFN-α and IFN-γ are positive and q < 0.05 in both skin and
  IBDverse, with skin effects 4–10× smaller (IFN-α 0.030 vs 0.173). In the
  single A3 subtype: 0.046, 5 of 8 IFN programs.
- **Level in IBDverse fibroblasts, both registers** [have] (`notes/history/fig2_caption_drafts.md`,
  "IFN level by column"). Raw ρ 0.30–0.33 against 0.03 for matched genes. The
  IFN programs' median rank is 11–24 of ~113 by ρ (best 4–6) and 3–6.5 by
  percentile, the same in healthy, CD uninflamed and CD inflamed.
- **Among genes with fibroblast ECM roles** [have] (PC § "Can the
  matched-gene bar be beaten?"). In IBDverse fibroblasts ANTXR2 is the highest
  of 7 control genes on IFN programs (pct 93–99). In skin it is high (78–94),
  but LRP1 and PDGFRB match it.
- **Not immune contamination** [have] (PC § "Immune contamination").
  Fibroblast IFN coupling is unchanged after removing cells with pan-immune
  reads or donors' top ambient-Ig quarter.

**Panel 2b: cross-dataset scatter** [have]. `scripts/fig2_fib_scatter.py` ->
`fig2/panels/fig2_fib_scatter_gca` (Figure 2b), `_skin` (Extended Data); the
two-panel versions `fig2_fib_scatter_{nontf,all}` are the D3 drafts.
One point per program; x = IBDverse fibroblasts, y = GCA postnatal
fibroblasts (left) or the dermal atlas, pooled (right); coordinate =
matched-gene percentile; the 8 IFN programs pre-specified on 2026-11-18 are
highlighted. Each panel prints both datasets' donor split-half reliability.
Both versions drawn (D3):

| Version | Pair | Programs | Spearman | Reliability (x / y) | ≥ 90th in both | IFN set: rank by the lower of the two percentiles |
|---|---|---|---|---|---|---|
| no TF regulons | IBDverse × GCA | 113 | 0.36 | 0.35–0.63 / 0.14 | 6 (3 IFN set + IL-27, IL-10, complement) | 1, 2, 4, 7, 9 of 113 |
| no TF regulons | IBDverse × skin | 113 | 0.26 | 0.35–0.63 / 0.73 | none | 1, 5, 8, 9, 17 of 113 |
| with TF regulons | IBDverse × GCA | 559 | 0.18 | | 6 | 1, 2, 4, 7, 8, 12, 23, 62 of 559 |
| with TF regulons | IBDverse × skin | 561 | −0.04 | | 1 (PRDM2) | 3, 13, 19, 25, 46, 72, 82, 92 of 561 |

Reading: the non-TF version makes the point more cleanly. In skin, no
program reaches the 90th percentile in both, yet hallmark IFN-α response is
the top program of 113 by its lower percentile. The IFN regulons (IRF1,
IRF2, STAT1) sit at 55–57 in skin, and the 440 extra regulons mostly add
noise. Recommendation: non-TF version in the main figure, TF version in
Extended Data. GCA postnatal fibroblasts are the noisiest dataset
(reliability 0.14), so a modest cloud correlation there reads as a noise
ceiling, not as different biology.

**Selection-aware checks** (`scripts/fig2_modules.py`, `scripts/shared_axis.py`):
- **Module test: the pre-specified bar is NOT met.** Programs were clustered by
  score co-movement in IBDverse fibroblasts (r ≥ 0.5, fixed before ranking):
  118 programs → 22 modules. The IFN programs merge with IL-6/JAK-STAT3, OSM,
  LTA, IL-10, complement and allograft rejection into one 13-program
  inflammatory module. It ranks 2nd of 18 vs GCA (permutation p = 0.09) and
  3rd of 18 vs skin (p = 0.25); the bar was top 3 with p < 0.05 in both. Post
  hoc sensitivity only: with tighter cuts (r ≥ 0.6 / 0.7) an IFN-only module
  ranks 1st vs GCA (p = 0.009 / 0.005) but 5th / 4th vs skin (p = 0.24 /
  0.09). Reading: the gut replication is strong; skin supports direction but
  not rank.
- **Reliability (donor split-half, Spearman-Brown):** IBDverse fibroblasts
  0.35–0.63 by state; GCA postnatal 0.14, postnatal + fetal 0.47; skin 0.73.
  GCA postnatal agreement is capped by its own noise.
- **Within-cell calibration** (each IFN program's percentile ranked among all
  active non-TF programs of the same cell): IBDverse fibroblasts 94th–97th,
  GCA 96th, skin 82nd–87th. IFN stands out within fibroblasts, not just above
  the matched-gene bar.
- **Shared composition axis:** fibroblast IFN coupling (ρ and excess) is
  unchanged when cells are stratified within donor by long-gene share or
  mito + ribo share.
- **Number of matched genes (sensitivity, 2026-11-29; user: "200 genes might
  not be enough"; decision: keep 200).** The length-matched pool (within 0.15
  log10 of ANTXR2's span, above the expression floor) holds only 855–1,290
  genes per cell type, and the 200 are its closest on expression (within ~3×
  of ANTXR2). Rerunning the scoring with 1000 and with every length-matched
  gene (`scripts/anchor_sensitivity.py` ->
  `program_coexpr/output/anchor_sensitivity/summary.csv`; Extended Data
  `figED_anchor_sensitivity`): percentiles agree (Spearman, 200 vs 1000:
  IBDverse 0.80–0.99, median 0.94; GCA 0.73–0.96, 0.87; skin 0.86–0.95,
  0.90). Fibroblast IFN programs hold or rise: IBDverse 91–100 → 94–100th,
  GCA 86–100 → 91–100th, skin 62–87 → 84–94th. With 1000 the expression
  match is lost (matched genes span ~4,000-fold in expression) and most
  programs drift upward, clearest in skin, so 200 is the conservative set.
  Significance never rested on the count: p-values come from the donor
  bootstrap of the excess, not from ANTXR2's rank.

Optional, not done: Tabula Sapiens fibroblasts pooled across tissues as a third
dataset (intron-inclusive, like IBDverse). Check the cell count first.
