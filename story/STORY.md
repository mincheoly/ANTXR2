# ANTXR2: the current paper story

**Status:** current as of 2026-11-28. This is the single source of truth for
the story, the figure plan and the analyses still owed. It replaces
`archive/docs/planning_summaries/paper_story_2026-11-23.md`. Most numbers below
are quoted from the archived lab notebook
(`archive/docs/planning_summaries/program_coexpression.md`, cited as *PC §
section*) or from `story/fig1_captions.md` / `story/fig2_captions.md`, which
record their provenance.

Status tags: **[have]** done and holds up · **[partial]** done but the claim
needs narrowing or a check · **[to do]** not done.

---

## 1. The claim

> ANTXR2/CMG2, the gene lost in hyaline fibromatosis syndrome (HFS), is
> expressed almost everywhere. In fibroblasts, the cells HFS's collagen
> pathology was attributed to, the programs ANTXR2 co-varies with point
> not to collagen but to interferon, consistently across datasets. In gut
> epithelium, ANTXR2 tracks interferon tone and inflammation. Exogenous
> stimulation shows why: ANTXR2 is a **weak**, **type I**-specific,
> **human**-specific interferon-stimulated gene, with a candidate
> human-specific ISRE (the element ISGF3 binds) in its promoter.

The three qualifiers (weak, type I, human) are measurements, not hedges, and
belong in the abstract. "Weak": in the same Shaw experiment that puts ANTXR2 at
+1.13 log2, MX1 is at +9.89.

### The arc

1. **Figure 1: where ANTXR2 is.** Ubiquitous at varying levels. Fibroblasts
   get the close look because they make the collagen HFS was attributed to.
   Their COL6/ANTXR2 ratio singles out gingiva and skin, but not the gut,
   although the gut is HFS-involved.
2. **Figure 2: what ANTXR2 travels with.** A program screen in fibroblasts
   finds interferon as the hit shared across datasets. It then extends to
   epithelium: in gut, ANTXR2 tracks type I interferon tone and rises with
   inflammation, and other organs are the next test.
3. **Figure 3: why.** Stimulation data make it causal and set its scope:
   weak, type I, human-specific, with a candidate promoter element.

The inferential order matters and should be stated in the paper: **an
observational screen nominated interferon, which licensed the stimulation
data.** IFN was a screening result, not a prior hypothesis, so the screen gets
no planned-contrast exemption: its IFN claims need selection-aware evidence
(rank among all programs, consistency across datasets).

---

## 2. Figure 1: expression is broad; fibroblasts, because of collagen

Unchanged in substance. Built: `scripts/fig1_*.py`, panels in
`/data/antxr2/fig1/panels/`, captions in `story/fig1_captions.md`.

| Panel | Content | Status |
|---|---|---|
| 1a | Body pictogram + Tabula Sapiens tissue × cell-group dot plot (28 tissues × 6 groups, 10x 3′ v3, donor-equal weight). ANTXR2 in every tissue and group; within-group range 5–12× (stromal, endothelial, myeloid, lymphoid), 14× neural, 125× epithelial. Detected in 140 of 153 TS cell types. | [have] |
| 1b | Fibroblast ANTXR2 and COL6/ANTXR2 by organ (19 organs, intron-inclusive scale). | [have] |
| S1 | Counting-mode calibration: intron counting inflates long genes, by cell type. | [have] |

**The Figure 1 → 2 hinge, in numbers (1b; rebuilt 2026-11-29 on the
re-alignment).** On COL6/ANTXR2, gingiva is 3.7× the median organ (60) and
skin 2.4× (39), ranks 1 and 2 of 19. The two HFS-involved intestinal sites
sit at the median: small intestine 16.3 (rank 10, 1.00×), large intestine
16.0 (rank 12, 0.98×). Before the rebuild: gingiva 69 (4.2×), skin 41
(2.5×), small intestine 15.5, large intestine 15.8; the reading is unchanged. That is the precise sense
in which gut is "unrevealing": the ratio that fits skin and gingiva says
nothing about the gut, so we asked what else ANTXR2 co-varies with there. It
holds within single datasets too (D4).

Wording guardrails:
- Fibroblasts are studied *because of* the collagen biology. Not because
  ANTXR2 is stroma-specific: it isn't, and compartment rankings flip with
  counting mode.
- Panel 1b claims consistency with known HFS biology, not collagen
  biology. No composite vulnerability score.

Done 2026-11-29 (re-alignment finished, 122 libraries; `story/realign_results.md`):
- GCA small-intestine fibroblasts now use their own intron-inclusive counts
  (5 donors re-aligned; 2 not re-aligned stay converted). The re-aligned
  exon-only count of the same cells reproduces the released values (ANTXR2
  0.62 vs 0.63 CP10k; COL6/ANTXR2 5.21 vs 5.21), and counting introns moves
  ANTXR2 +0.55 log2 on them, close to the library-median factor (+0.61).
- Only small intestine was re-aligned. Gingiva, colon, stomach, oesophagus,
  salivary gland (GCA) and the dermal atlas stay converted, now donor by donor
  with chemistry-matched factors from the full set (fibroblast ANTXR2: 3′ v2
  +0.61, 55 libraries; 3′ v3 +0.73, 3; 5′ +0.26, 21), replacing the single
  gingiva library (+0.53). The 3′ v3 factor rests on 3 libraries; gingiva
  is half 3′ v3, so its value carries that uncertainty.
- S1 rebuilt on the full set (`scripts/fig1_s1_calibration.py`).

---

## 3. Figure 2: in fibroblasts ANTXR2 travels with interferon; in gut epithelium, with inflammation

### 3.1 Fibroblasts: interferon is the shared hit across datasets

**What we have**
- **IBDverse vs GCA fibroblasts** [have] (PC § "2b. Fibroblasts under the new
  estimator"). Six programs sit at the ≥ 90th matched-gene percentile in both
  atlases, and all six are interferon-type: IRF2 regulon, CytoSig IFNG,
  CytoSig IL27, hallmark complement, hallmark IFN-α, hallmark IFN-γ. No program
  is ≤ 10th in both. The whole profile does not transfer (Spearman 0.07–0.10),
  so IFN is the shared extreme of two otherwise discordant profiles.
- **Skin dermal atlas** [have] (PC § "Skin fibroblasts"). IFN-α and IFN-γ are
  positive and q < 0.05 in both skin and IBDverse, with skin effects 4–10×
  smaller (IFN-α 0.030 vs 0.173). In the single A3 subtype: 0.046, 5 of 8
  IFN programs.
- **Level in IBDverse fibroblasts, both registers** [have] (fig2_captions,
  "IFN level by column"). Raw ρ 0.30–0.33 against 0.03 for matched genes. The
  IFN programs' median rank is 11–24 of ~113 by ρ (best 4–6) and 3–6.5 by
  percentile, the same in healthy, CD uninflamed and CD inflamed.
- **Among genes with fibroblast ECM roles** [have] (PC § "Can the
  matched-gene bar be beaten?"). In gut fibroblasts ANTXR2 is the highest of
  7 control genes on IFN programs (pct 93–99). In skin it is high (78–94), but
  LRP1 and PDGFRB match it.
- **Not immune contamination** [have] (PC § "Immune contamination").
  Fibroblast IFN coupling is unchanged after removing cells with pan-immune
  reads or donors' top ambient-Ig quarter.

**Panel 2b: cross-dataset scatter** [partial: first draft 2026-11-28].
`scripts/fig2_fib_scatter.py` -> `fig2/panels/fig2_fib_scatter_{nontf,all}`.
One point per program; x = IBDverse fibroblasts, y = GCA postnatal
fibroblasts (left) or the dermal atlas, pooled (right); coordinate =
matched-gene percentile; the 8 IFN programs pre-specified on 2026-11-18 are
highlighted. Both versions drawn (D3):

| Version | Pair | Programs | Spearman | ≥ 90th in both | IFN set: rank by the lower of the two percentiles |
|---|---|---|---|---|---|
| no TF regulons | IBDverse × GCA | 113 | 0.14 | 5 (3 IFN set + IL-27, complement) | 1, 2, 3, 8, 12 of 113 |
| no TF regulons | IBDverse × GCA re-aligned (intron-incl.) | 113 | 0.36 | 6 (3 IFN set + IL-27, IL-10, complement) | 1, 2, 4, 7, 9 of 113 |
| no TF regulons | IBDverse × skin | 113 | 0.26 | none | 1, 5, 8, 9, 17 of 113 |
| with TF regulons | IBDverse × GCA | 558 | 0.10 | 6 (all IFN-type) | 1, 2, 3, 5, 14, 21, 43, 56 of 558 |
| with TF regulons | IBDverse × GCA re-aligned | 559 | 0.18 | 6 | 1, 2, 4, 7, 8, 12, 23, 62 of 559 |
| with TF regulons | IBDverse × skin | 561 | −0.04 | 1 (PRDM2) | 3, 13, 19, 25, 46, 72, 82, 92 of 561 |

Reading: the non-TF version makes the point more cleanly. In skin, no
program reaches the 90th percentile in both, yet hallmark IFN-α response is
the top program of 113 by its lower percentile. The IFN regulons (IRF1,
IRF2, STAT1) sit at 55–57 in skin, and the 440 extra regulons mostly add
noise. Recommendation: non-TF version in the main figure, TF version in
Extended Data.

**Checks run 2026-11-29** (`scripts/fig2_modules.py`, `scripts/shared_axis.py`):
- **Module test: the pre-specified bar is NOT met.** Programs were clustered by
  score co-movement in IBDverse fibroblasts (r ≥ 0.5, fixed before ranking):
  118 programs → 22 modules. The IFN programs merge with IL-6/JAK-STAT3, OSM,
  LTA, IL-10, complement and allograft rejection into one 13-program
  inflammatory module. It ranks 2nd of 18 vs GCA re-aligned (permutation
  p = 0.09) and 3rd of 18 vs skin (p = 0.25); the bar was top 3 with p < 0.05
  in both. Post hoc sensitivity only: with tighter cuts (r ≥ 0.6 / 0.7) an
  IFN-only module ranks 1st vs GCA (p = 0.009 / 0.005) but 5th / 4th vs skin
  (p = 0.24 / 0.09). Reading: the gut replication is strong; skin supports
  direction but not rank.
- **Reliability (donor split-half, Spearman-Brown):** IBDverse fibroblasts
  0.35–0.63; GCA re-aligned postnatal 0.14 (released 0.07), postnatal +
  fetal 0.47; skin 0.73. GCA postnatal agreement is capped by its own noise.
- **Within-cell calibration** (each IFN program's percentile ranked among all
  active non-TF programs of the same cell): IBDverse fibroblasts 94th–97th,
  GCA 96th (released and re-aligned), skin 82nd–87th. IFN stands out within
  fibroblasts, not just above the matched-gene bar.
- **Shared composition axis:** fibroblast IFN coupling (ρ and excess) is
  unchanged when cells are stratified within donor by long-gene share or
  mito + ribo share.

Analysis still needed before this panel can carry the claim:
1. **Selection-aware statistic.** [done: bar not met, above] Programs are redundant: the six shared hits
   are largely one IFN axis. So collapse programs into modules first (by
   gene overlap or score correlation). Rank modules by min(pct_A, pct_B), and
   report where the IFN module ranks in each dataset pair. Pre-register the
   bar before looking, e.g. "IFN module in the top 3 of N modules in both
   pairs".
2. **Same counting mode.** [done for GCA, 2026-11-29] `landscape_gca_re_ref`
   scores GCA from the re-aligned reads (`scripts/program_extract_realigned.py`;
   postnatal fibroblasts 18 donors / 3.8k cells vs 24 / 4.5k released; Kong
   2023 and two unpublished sets have no public reads). With matched counting
   the whole profile agrees better (Spearman 0.14 → 0.36), and all five
   non-TF IFN programs sit at the 86th–100th percentile in GCA (69th–98th
   before; JAK-STAT 69 → 89). The scatter now has a middle panel for it; use
   the re-aligned panel in place of the released one. Skin has no
   re-alignment planned: state it.
3. **Reliability beside the scatter.** GCA postnatal fibroblasts do not
   reproduce against themselves (donor split-half 0.04, reliability 0.07);
   fetal + postnatal is 0.20. IBDverse is 0.21–0.46, skin pooled 0.58. Use the
   GCA pool and report its reliability, so a near-zero cloud correlation is
   read as a noise ceiling, not as different biology.
4. *Optional:* Tabula Sapiens fibroblasts pooled across tissues as a third
   dataset. It counts introns, like IBDverse, which removes the counting-mode
   caveat for that pair. Check the cell count first.

### 3.2 Gut epithelium: ANTXR2 tracks interferon tone and inflammation

Motivation: Bracq et al. 2025 (EMBO Mol Med; mouse DSS colitis) tie CMG2 to
epithelial repair after injury. Their mechanism is Wnt in regenerating stem
cells; our earlier pre-registered Wnt test (H1) failed.

**Note the complementarity.** In our data, LGR5hi stem cells are the one
epithelial population with no IFN coupling (below matched genes in every
state). The human IFN link sits in progenitors and differentiated cells, not
in Bracq's compartment. Present this as a different arm of the inflammation
link, not as confirmation of Bracq.

**What we have, and how strong each piece is**

| Readout | Result | Test | Status |
|---|---|---|---|
| ANTXR2 mean vs type I score across samples | crypt OLFM4lo type I +0.14 (p < 0.001; by state inflamed +0.45, uninflamed +0.28, healthy +0.07), γ ≈ 0; LGR5hi stem +0.20 (p 0.004), γ −0.07; inflamed top villus +0.36 (p < 0.001) vs γ +0.09; fibroblasts n.s. | donor-clustered regression on donor × state samples (PC § "Type I vs IFN-gamma split") | [have]. Type I and γ scores correlate 0.6–0.9, so present this as the type I-leaning between-sample association it is |
| ANTXR2 mean by state | top villus 0.86 → 0.89 → 1.17 per 10k (healthy → uninflamed → inflamed); crypt OLFM4lo 0.82 → 0.83 → 1.07; Fig 1d boxes: top-villus donor median 0.84 → 1.14 | descriptive | [to do]: donor-level test |
| **IFN coupling, healthy vs inflamed** (governing test, D1) | Δρ inflamed − healthy, 5 non-TF IFN programs. **prog/prec crypt OLFM4lo** +0.09 to +0.17, 4 of 5 at q < 0.10 (q 0.006–0.077). **top villus** +0.04 to +0.10, 3 of 5 (q 0.048–0.072). **stem MKI67** +0.18 to +0.28, 2 of 4 (type I IFN q 0.048, IFN-γ CytoSig 0.071). Matched-gene register: 11 of 27 at q < 0.10 (prog/prec 5 of 5). Unchanged: LGR5hi stem (Δρ −0.05 to −0.06), prog crypt OLFM4hi, fibroblasts (coupled in all states). q is one BH over every active non-TF program × population test | memento donor bootstrap, 2000 draws, three-state run (`*__anova3__rho.csv`; table `fig2/tables/2_anova3_rho.csv`) | [have] |
| IFN coupling, three-state trend | same populations; 9 of 27 IFN tests at q < 0.10 (prog/prec q 0.001–0.04) | same draws | [have] |
| IFN coupling by state, cell resampling | excess rises healthy → uninflamed → inflamed: top villus 0.045 / 0.077 / 0.137; crypt OLFM4lo 0.024 / 0.048 / 0.127; MKI67 stem 0.012 / 0.032 / 0.094; LGR5hi −0.011 / −0.008 / −0.028 | cells within donor strata; treats the patient groups as fixed, so not the test for contrasts involving healthy donors (D1) | supporting only |
| **IFN coupling, uninflamed vs inflamed** | must be a within-donor comparison (D1). **Not possible in IBDverse ileum:** one sample per donor; 0 of 66 inflamed / 52 uninflamed CD donors contribute both. In GCA paired biopsies, too few patients have enough epithelial cells for coupling; the paired **mean** test is done (below) | paired, within patient | coupling: not feasible; mean: [have] |
| Not immune contamination | epithelial IFN coupling survives immune-doublet and ambient-Ig filters (crypt inflamed 0.224 → 0.193 / 0.228) | | [have] |

**On "it rises with IBD flares" (after D1, 2026-11-28).** Two different
contrasts hide in that phrase, and they need different data:
- *Disease + inflammation (healthy → inflamed CD):* supported by the
  governing donor bootstrap in three epithelial populations (stem MKI67,
  prog/prec crypt OLFM4lo, top villus), in both registers, at q < 0.10 over
  all tests. Not in LGR5hi stem or prog crypt OLFM4hi.
- *The flare step (uninflamed → inflamed, same patient):* needs paired
  biopsies, which IBDverse ileum does not have. The Gut Cell Atlas does
  (counted from `gca_extended` on 2026-11-28; inflamed + adjacent
  uninflamed from the same donor):
  - Martin 2019, CD ileum: 11 donors; 3.6k / 8.4k epithelial cells. Its
    libraries are in the re-alignment queue, so intron-inclusive counts are
    coming.
  - Kong 2023, CD ileum: 6 donors, 11k / 17k epithelial cells; colon 4
    donors. Exon-only, no public reads.
  - Parikh 2019, UC colon: 3 donors.

  ANTXR2 is sparse in these exon-only counts (epithelial raw mean 0.03–0.09
  UMI per cell). A paired mean test per population is feasible; paired
  coupling may not be until Martin's re-aligned counts land. Crude lineage
  totals (composition not controlled, not a result): Kong ileal epithelium
  0.24 vs 0.13 per 10k (inflamed vs uninflamed), Martin 0.076 vs 0.058,
  Parikh 0.17 vs 0.13, Kong colon 0.15 vs 0.18.

**Paired result (A1b, 2026-11-29; `scripts/a1b_paired.py` -> `/data/antxr2/a1b/`).**
Mean expression, within patient, inflamed vs neighbouring uninflamed biopsy;
per patient × population log2(inflamed / uninflamed) of pooled CP10k, ≥ 20
cells each side; Martin from the re-aligned reads, Kong and Parikh released.
- **Epithelium, one value per patient** (mean over its populations): ANTXR2
  up in 12 of 15 patients, mean +0.55 log2 (1.46×), Wilcoxon p = 0.002.
  Ileum alone 8 of 10, +0.42, p = 0.010; colon 4 of 5, +0.83, p = 0.19.
  The ISG score (MX1, ISG15, IFIT1, IFIT3, IFI6, IFI44L, STAT1, IRF7) rises
  in 14 of 15 (+1.10), so the inflamed side is interferon-high.
- By population (ileum, all studies): TA 8 of 9 up (+0.75, p = 0.027);
  enterocytes 7 of 8 (+0.58, p = 0.078); goblet lineages mixed (n.s.).
- Fibroblasts go the other way in Martin (0 of 4 up, −0.81; n.s.).
- Across patient × population, the size of the ANTXR2 rise does not track
  the size of the ISG rise (Spearman 0.17, p = 0.18).
- Same direction in Martin's released, re-aligned exon-only and re-aligned
  intron-inclusive counts, so not a counting artefact.
- Not tested: paired coupling. Too few patients with enough epithelial cells
  in both biopsies (3–9 per population), and ANTXR2 is sparse in the
  exon-only Kong counts.
- Caveat: within-population state shifts (e.g. maturation, which raises
  ANTXR2 in IBDverse) are not controlled.

**A1 and the shared axis (2026-11-29, `scripts/shared_axis.py`):**
- *Peer-relative change* (IFN Δρ minus the median Δρ of all ~470–500 active
  programs, same donor-bootstrap draws): prog/prec crypt OLFM4lo +0.09 to
  +0.17 (5 of 5 p ≤ 0.03; 79th–95th percentile of all program changes);
  stem MKI67 +0.12 to +0.23 (2–3 of 4 p < 0.05); top villus +0.03 to +0.10
  (4 of 5 p < 0.01). The median program barely moves (−0.004 to +0.055), so
  the IFN rise is specific, not a cell-wide lift.
- *Stratified by long-gene share or mito + ribo share* (within-donor
  tertiles): the healthy → inflamed IFN rises are unchanged or slightly
  larger in all three populations. Peer-relative under long-gene
  stratification: holds in prog/prec (5 of 5) and stem MKI67; weakens at the
  villus top (2 of 5 on ρ).
- *What the axis does inflate:* healthy-state raw coupling (e.g. prog/prec
  JAK-STAT ρ +0.28 → +0.14 with mito + ribo held fixed). Do not cite healthy
  epithelial raw ρ as evidence.
- *Within-cell calibration:* in inflamed villus the IFN programs rank only
  55th among the cell's programs (nearly everything is high there); inflamed
  stem MKI67 88th, prog/prec 65th. The epithelial claim is about the state
  change, not about IFN standing out within a single state.

The defensible sentence now: *ANTXR2's coupling to interferon programs is
higher in inflamed Crohn's ileum than in healthy ileum in progenitor,
proliferating-stem and villus enterocytes; within the same patient, epithelial
ANTXR2 expression is higher in inflamed than in neighbouring uninflamed
mucosa (12 of 15 patients, ~1.5×); and its expression tracks type I
interferon activity across samples.* The flare claim is about expression
level, not coupling.

**Two findings from the 2026-11-24/26 work that constrain the wording**
- **The inflammatory rise is partly cell-wide.** In inflamed epithelium
  ANTXR2's coupling rises to many programs, not only IFN. Over all 118 non-TF
  programs, mean ρ in prog/prec crypt OLFM4lo goes 0.14 → 0.19 (healthy →
  inflamed). The median program change is +0.03, while the 60 programs that
  pass the trend test change by +0.09. Whether IFN rises *more than this
  background* has not been tested (analysis A1).
- **In epithelium, IFN coupling within a single state is not distinctive.**
  IFN reads 86–99th matched-gene percentile there, but 16–52% of all
  programs reach ≥ 90th in those columns. So the epithelial claim is about
  *state change and means*, not about IFN being ANTXR2's top program. That
  stronger claim belongs to fibroblasts (3.1).

**Current draft panels** (scripts in `scripts/fig2*.py`, notes in
`story/fig2_captions.md`):
- `fig2b_simple`: 38 programs with a significant healthy → uninflamed →
  inflamed trend. Colour is ρ minus the program's mean (row-centred), rows
  grouped by theme. This is the state panel for 3.2.
- `fig2b_landscape`: the 118-program percentile landscape. Its draft title
  overstates the epithelial IFN level (see above); retitle it or move it to
  Extended Data.

### 3.3 Epithelium in other organs (user 2026-11-29: use the HTEC cells)

**Airway epithelium, HTEC ciliated cells** (GSE274751, 2 donors;
`scripts/htec_epithelium.py`):
- Coupling to the 5 IFN programs: unstimulated 61st–84th percentile (n.s.);
  IFN-α 91st–94th and IFN-β 95th–97th (q < 0.03); IFN-γ 61st–86th (n.s.);
  IFN-λ 88th–97th (borderline).
- Within-condition rank among all the cell's programs: α / β / λ 90th–94th,
  control 70th, γ 66th. Under type I IFN, the IFN programs stand out within
  the airway cell, which the gut villus does not show.
- Formal stimulated vs control contrasts (cells within donor × time): point
  estimates up under α and β (Δρ +0.07 to +0.21) but underpowered; only
  β JAK-STAT reaches p = 0.02 (q 0.12). The control arm is small.
- Mean: Figure 3a (ANTXR2 up 1.2–2.2× under α, 1.25–1.5× under β).

**Skin keratinocytes** (GSE36287, Swindell 2012, 3 donors, arrays;
`scripts/keratinocyte_ifn.py`, also serves A7): ANTXR2 does not rise with
IFN-α (+0.03 to +0.14 log2 on the expressed probes, n.s.) and falls with
IFN-γ (−0.50 / −0.61, p = 0.06–0.26). The IFN-α arm is mild here (MX1 ×2.9,
RSAD2 ×17; IFN-γ gives CXCL10 ×390).

Reading: a second epithelium (airway) reproduces the pattern under type I
IFN in vitro; skin keratinocytes do not show a type I rise at this dose.
No in vivo non-gut epithelium has been analysed; the HTEC data are 2 donors.
Word it as "airway epithelium in vitro", not "epithelium in general".

### 3.4 The growth axis, and Bracq's stem-cell theory (D2)

**What the growth axis is.** In the crypt, ANTXR2 sits at the low-growth
end. It is lowest in the most proliferative populations and co-varies
*against* growth and biosynthesis programs (E2F, MYC, mTORC1) within
populations, whether or not the cells are dividing. One gradient, seen in
three readouts:

1. **Mean level** (Fig 1d boxes, `scripts/fig1cd_row.py`; healthy ileum,
   donor-median CP10k):

   | stem LGR5hi | stem MKI67 | prog OLFM4int MKI67 | prog crypt OLFM4hi | prog/prec OLFM4hi | prog/prec OLFM4lo | top villus |
   |---|---|---|---|---|---|---|
   | 0.52 | 0.29 | 0.42 | 0.33 | 0.90 | 0.83 | 0.84 |

   - The lowest populations are the most proliferative (97% and 45% MKI67+).
   - The level belongs to the population, not to division: cycling and
     non-cycling cells within a population match (LGR5hi 0.53 vs 0.52).
   - Colon rises ~4× from stem to surface, with no dip.
   - Inflammation leaves the crypt populations unchanged and raises the
     villus end.
2. **Matched-gene ladder** (archived `program_landscape_differentiation.py`;
   the old Fig 1e):
   - Relative to LGR5hi stem, proliferative populations sit −0.80 to −0.96
     log2 (0–2nd anchor percentile) and differentiated enterocytes +0.63 to
     +1.53 (82–96th).
   - Holds within populations across maturation quartiles.
   - Gut Cell Atlas: transit-amplifying cells −0.96 (2nd percentile); the
     rest of GCA is too sparse to test.
3. **Co-expression tilt** (archived `program_landscape_cycling.py`,
   `program_landscape_cycle_conditioned.py`; in the current landscape this
   is the "Growth & biosynthesis" cluster, −34 percentile points in the
   crypt, −3 at the villus top, −4 in fibroblasts).
   - In every crypt population and every state, ANTXR2 sits at the 1st–8th
     matched-gene percentile on E2F / MYC V1 / mTORC1. That includes LGR5hi
     stem (E2F 1–5, MYC 3–8). At the villus top and in fibroblasts it is
     mid-range.
   - It survives removing MKI67+ cells: E2F z −1.17 → −1.10, and 20 of 23
     epithelial cells stay negative on the growth score among MKI67-negative
     cells. So it is growth / biosynthesis, not division.
   - Lymphocytes show it too, but are out of scope.

**Bracq's theory.** In CMG2-knockout mice after DSS colitis, epithelium
reverts to the fetal-like regenerative state normally. The next step fails:
fetal-like → Lgr5+ stem cells, with β-catenin not reaching the nucleus. Wnt
acts through CMG2–LRP6, so restitution fails. Baseline guts are normal.

**What the human data can say about it** (numbers from
`landscape_ref/coupling.csv`, read 2026-11-28):
- **ANTXR2 is in LGR5hi stem cells (0.52) and drops in the proliferating
  progenitors just above them.** It is not enriched in stem cells relative
  to differentiated cells.
- **In LGR5hi stem cells ANTXR2 co-varies with Bracq's own Wnt-output
  program:** ρ +0.26 to +0.27, 66th–86th matched-gene percentile, in all
  three states. This is the only epithelial population where it is above
  matched genes on that program (stem MKI67 7–60, prog/prec OLFM4lo 6–8).
  The other Wnt sets do not carry this. In this data they mostly track
  immune, proliferation or pathway-machinery genes ("Wnt gene sets" below),
  so their changes with inflammation (e.g. PROGENy WNT in LGR5hi, 78th →
  18th percentile) are not read as Wnt signalling.
- **Bracq's fetal-like YAP program is inactive in every IBDverse epithelial
  population** (activity SD < 0.2). The regenerative state where their
  phenotype appears is not sampled, so the transition itself cannot be
  tested here.
- The earlier pre-registered test (crypt Wnt-output coupling higher in
  inflamed tissue, H1) failed.
- LGR5hi stem cells are the one population with no IFN coupling.

So the human crypt is consistent with a Wnt-linked role in stem cells: there,
ANTXR2 tracks Wnt output, and elsewhere it marks low-growth states. It cannot
speak to the regenerative transition.

**How it could enter the paper.** As the human stem-cell context for Bracq's
model: one panel showing ANTXR2 tracking Wnt output in LGR5hi stem cells
while sitting away from growth programs in progenitors. Supporting work:
- **A8. Are the IFN and growth axes one axis?** Type I interferon is
  anti-proliferative, and in inflamed progenitors IFN coupling rises while
  growth coupling stays low.
  - Preliminary: the growth tilt exists where IFN coupling does not (LGR5hi
    stem in every state; healthy stem MKI67, MYC 2nd percentile vs IFN
    41st), so the growth axis is not IFN-driven.
  - The converse is untested: is the inflamed IFN rise partly a growth-axis
    effect? Check by partial coupling (IFN given a growth score) in inflamed
    progenitors.
- **A9. Bracq-specific tests.**
  - (a) Formalise the stem-cell Wnt-output coupling against matched genes,
    and LGR5hi vs stem MKI67 within shared donors (cells within donor
    strata).
  - (b) Find human epithelium where the fetal-like program is active and
    test ANTXR2 there. Candidates: GCA fetal small-intestine epithelium
    (already on disk; check the YAP_fetal program's activity first), or
    ulcer-edge / wound-associated epithelium in IBD if a dataset samples it.

Both are fixed as tests in the plan below.

#### Wnt gene sets: what each measures here (checked 2026-11-29)

Weights are the landscape's (`landscape_ref/weights.csv`): the first
principal component (PC1) of each set's gene–gene correlation, averaged over
all filled cells, one vector per program shared by every population.
"Match" is the cosine between that PC1 and the set's own signed equal
weights (1 = same direction, 0 = unrelated).

| Set | What it is | Genes used | Bracq genes shared (share of weight²) | Main genes in the score | Match |
|---|---|---|---|---|---|
| **`bracq:WNT_output`** | stem-cell Wnt targets: LGR5, ASCL2, AXIN2, RNF43, ZNRF3, SMOC2, EPHB2, EPHB3, SOX9, CCND1 | 10 | all | all 0.27–0.38 except CCND1 0.09 | 0.97 |
| `progeny:WNT` | signed perturbation footprint, mostly non-gut cells | 199 | RNF43 (1%) | SYK, VAV1, NCKAP1L, RHOH, FGD2 | 0.14 |
| `hallmark:WNT_BETA_CATENIN_SIGNALING` | pathway parts and Notch crosstalk, not targets | 35 | AXIN2 (5%) | CTNNB1, NUMB, NCOR2, CUL1, CSNK1E, RBPJ, NOTCH1, HEY2 | 0.92 |
| `cytosig:WNT3A` | top 100 genes responding to WNT3A | 97 | none | TBL1XR1, NFAT5, KDM7A, RB1, MAP3K1 | 0.32 |
| `collectri:TCF7L2` | curated TF targets | 95 | AXIN2, CCND1 (1%) | KIF15, NCAPG, MYBL2, SMC2, BIRC5, E2F1 (proliferation) | 0.50 |
| `collectri:LEF1` | curated TF targets | 75 | CCND1, EPHB2, EPHB3 (9%) | TCF4, EPHB2, APP, BCL2 | 0.34 |
| `collectri:TCF7` | curated TF targets | 21 | CCND1, EPHB2, EPHB3 (47%) | EPHB2, EPHB3 | 0.20 |
| `collectri:CTNNB1` | curated TF targets | 256 | 4 genes (1%) | TCF4, ZEB1, PTEN, DDX17 | 0.39 |

- **Only Bracq's set holds together here.** PC1 explains 30% of its genes'
  variation; for the others it is 4–9%. Its LGR5hi percentiles barely move
  with weighting (80 / 66 / 86 with PC1, 77 / 68 / 84 with equal weights).
  The others move a lot: e.g. the CTNNB1 regulon in healthy prog/prec crypt
  OLFM4lo is at the 94th percentile with PC1 and the 11th with equal weights.
- **The others mostly measure other axes in this tissue.** PROGENy WNT's
  score loads on immune and cytoskeletal genes; the TCF7L2 regulon's on
  proliferation, so it inherits ANTXR2's low-growth tilt; hallmark Wnt on
  pathway machinery and Notch.
- **Use.** Bracq's set is the primary Wnt readout. Hallmark Wnt/β-catenin is
  pathway context. PROGENy WNT, CytoSig WNT3A and the regulons go in a
  supplementary table and do not enter the Bracq claim.
- **Interpretive limit.** Bracq's set is close to a stem-cell identity
  signature. Within LGR5hi cells, coupling to it cannot separate "tracks Wnt
  signalling" from "is higher in the more stem-like cells". LGR5 also defines
  the population, so one member's range is cut off by selection. Word results
  as "tracks the stem-cell Wnt-target program".

#### Test plan for A8 / A9 (fixed 2026-11-29, before any test was run)

Already seen: the landscape point estimates (ρ, percentile, activity) for
these programs and populations, quoted above. No bootstrap test of them has
been run. Runs wait for the GPU instance and the re-aligned GCA count
matrices.

**Programs** (from Bracq's mechanism and the growth / IFN axes, not chosen
from the data):
- Primary: `bracq:WNT_output`.
- Context: `hallmark:WNT_BETA_CATENIN_SIGNALING`. Fetal-like:
  `bracq:YAP_fetal` (reported only where active, activity SD ≥ 0.2) and
  `collectri:TEAD1`.
- Supplementary only: `progeny:WNT`, `cytosig:WNT3A`, CollecTRI TCF7L2,
  LEF1, TCF7, CTNNB1.
- Growth (A8): hallmark E2F targets, MYC targets V1, mTORC1, G2M.
- IFN (A8): the 5 non-TF IFN programs.

**Cells:**
- IBDverse ileum: stem LGR5hi, stem MKI67, prog crypt OLFM4hi, prog/prec
  crypt OLFM4lo, top villus; each in healthy, CD uninflamed and CD inflamed
  (15 cells).
- GCA fetal small-intestine epithelium from the re-aligned
  (intron-inclusive) counts: Elmentaite 2021, Holloway 2021 and Yu 2021
  libraries (A9b).

**Tests:**
1. **One-sample:** ρ ≠ 0 (memento `estimate`). Expected to pass for most
   programs in most cells (raw ρ to the broad Wnt sets is +0.2 to +0.4
   everywhere), so it is reported but cannot by itself show a stem-cell
   link.
2. **Matched genes:** excess over the cell's 200 span-matched genes ≠ 0, and
   the percentile (same run). This is the test that can single out LGR5hi.
   - Resampling for 1–2: proposed donor bootstrap as governing (the claim is
     about people), cells within donor strata as supporting. Open (D5).
   - Multiple testing: one BH over primary + context programs × the 15
     cells; the supplementary sets get their own BH.
3. **LGR5hi vs stem MKI67 and vs prog crypt OLFM4hi,** within shared donors,
   per state. Cells resampled within donor strata (D1: a within-donor
   contrast). Both registers.
4. **LGR5hi Wnt coupling across states:** read from the existing three-state
   donor-bootstrap run (`Enterocyte_stem_OLFM4lo_LGR5hi__anova3__rho.csv`),
   trend and inflamed − healthy. No new compute.
5. **Robustness of the primary set** in LGR5hi, all states, tests 1–2:
   Bracq's set without LGR5, and with each of its 10 genes left out in turn.
   The LGR5hi result counts as robust only if the matched-gene excess stays
   positive without LGR5 and in every leave-one-out set, in all three
   states.
6. **A8, IFN vs growth,** in the three populations where the IFN rise holds
   (prog/prec crypt OLFM4lo, top villus, stem MKI67), healthy and inflamed:
   - (a) Stratified: within each donor, split cells into growth-score
     tertiles (E2F + MYC V1 score, landscape PC1 weights). Make the tertile
     the subtype stratum and re-estimate IFN coupling. Re-run the healthy →
     inflamed test on the stratified data (donor bootstrap, D1).
   - (b) Check by partial correlation: ρ(ANTXR2, IFN | growth) from the
     ANTXR2–IFN and ANTXR2–growth couplings (same bootstrap draws) and the
     IFN–growth score correlation.
   - Reading: if the IFN rise survives conditioning on growth, it is not the
     growth axis.
7. **A9b, fetal epithelium.** Gate first:
   - (i) ANTXR2 clears the raw-mean floor (0.07) in re-aligned fetal
     epithelium;
   - (ii) `bracq:YAP_fetal` is active (SD ≥ 0.2) in some fetal epithelial
     population.

   Only if both hold, run tests 1–2 (fetal-like and Wnt-output programs)
   there.

Whether panel 2g goes in is decided after these.

### Figure 2 layout (proposal)

| Panel | Content | Status |
|---|---|---|
| 2a | Gut dataset (IBDverse UMAP; was 1c) + screen schematic: programs, 200 span-matched genes, two registers | [have] UMAP; schematic [to do] |
| 2b | Fibroblast cross-dataset scatter, IFN top-right (non-TF version) | [partial]: draft drawn; A2 items 1–3 owed |
| 2c | Fibroblast IFN level: ρ vs matched genes, rank among programs, three states | [have] numbers; panel [to do] |
| 2d | Gut epithelium: ANTXR2 mean vs type I score across samples; mean by state (from 1d) | [have] / test [to do] |
| 2e | Gut epithelium: IFN coupling healthy → inflamed by population (donor bootstrap; `fig2b_simple` or an IFN-only cut of it); paired uninflamed → inflamed ANTXR2 mean, one line per patient (A1b) | [have] both; paired panel [to do] |
| 2f | Other organs' epithelium | [to do] (A3) |
| 2g? | Crypt context for Bracq: ANTXR2 low in growth states, tracking the stem-cell Wnt-target program in LGR5hi stem cells (§3.4) | candidate; decided after the §3.4 test plan |

Extended Data candidates: the 118-program landscape and its goblet/myeloid
supplement (S2); contamination controls; the ECM-role control genes;
per-dataset reliability.

---

## 4. Figure 3: a weak, type I, human-specific interferon-stimulated gene

Largely done (PC § "Stimulated airway epithelium" through "Promoter"). Scripts:
`program_htec_ifn.py`, `program_ifn_type_split.py`, `program_organoid_ifng.py`.

**Figure 3 is means only (user, 2026-11-29).** Every panel reports ANTXR2's
mean expression under stimulus; within-cell coupling stays in Figure 2.
HTEC and Hagai coupling results move to Figure 2 / Extended Data or out.

**Cell-type tally, IFN stimulus datasets only, means** (2026-11-29). Type I
IFN raises ANTXR2 in 4 cell types and not in 6; 1 inconclusive:

| Cell type | Experiment | Type I IFN | Within-experiment comparison |
|---|---|---|---|
| Dermal fibroblasts | Hagai IFN-β bulk (6 donors); Shaw; Hagai dsRNA | up (+0.53 log2, 6 of 6; dsRNA 1.5×) | — |
| Airway ciliated | HTEC (2 donors) | up (1.2–2.2×) | vs basal / club, same cultures |
| CD14+ monocytes | Kang 2018 PBMC IFN-β 6 h (8 donors) | up (1.57×, 8 of 8, p = 0.008) | vs lymphocytes, same pools |
| Dendritic cells | Kang 2018 | up (2.0×, 5 of 5, t p = 0.036) | |
| FCGR3A+ monocytes | Kang 2018 | flat (0.92×) | |
| B cells | Kang 2018 | flat / down (0.82×, n.s.) | |
| CD4 T cells | Kang 2018 | down trend (0.78×, 2 of 8 up, p = 0.055) | |
| CD8 T cells | Kang 2018 | flat / down (0.65×, n.s.) | |
| Airway club | HTEC | flat | |
| Airway basal | HTEC | down (0.5–0.8×) | |
| Skin keratinocytes | GSE36287 (3 donors) | inconclusive: IFN-α arm weak (MX1 +1.5 log2); fibroblast-scaled expectation ~+0.08 | |

Every Kang cell type mounts a similar ISG response (MX1 +4.9 to +5.9 log2),
so the split is not stimulus strength. Wording: *type I IFN raises ANTXR2
in a cell-type-dependent way: in fibroblasts, ciliated airway cells,
classical monocytes and dendritic cells, but not in lymphocytes,
non-classical monocytes, or airway basal and club cells.* Scripts:
`scripts/kang_pbmc_ifnb.py` (-> `/data/antxr2/kang/`), `keratinocyte_ifn.py`.
The human-only result (Shaw, Hagai) is from fibroblasts and should be
stated for that cell type.

| Panel | Content | Status |
|---|---|---|
| 3a | **ISG, weak.** HTEC ciliated cells: ANTXR2 mean α 1.2–2.2×, β 1.25–1.5× at every time point. Hagai dermal fibroblasts, paired bulk, IFN-β 8 h: human +0.53 log2, 6 of 6 donors | [have] |
| 3b | **Scale.** ANTXR2 against MX1 / IFIT1 / RSAD2 in the same experiments (Shaw: +1.13 vs MX1 +9.89; Hagai: +0.53 vs ISGs 5–9) | [have] |
| 3c | **Type I-specific.** HTEC: α/β induce and couple (8 of 8 IFN programs q < 0.05), γ and λ ≈ 1 (basal cells go down under γ). Mouse colon organoids + IFN-γ: no induction. Hagai dermal fibroblasts, IFN-β 6 h: coupling 7 of 8. Keratinocytes (GSE36287, 3 donors): IFN-γ lowers ANTXR2 (−0.5 to −0.6 log2), IFN-α does not raise it (mild arm). Ileal organoids + astrovirus (mostly type III; GSE171620): no bulk rise | [have]; "γ does not induce" now 3 systems; "α induces" HTEC + Hagai only |
| 3d | **Human-specific.** Shaw 2017, 10 species, type I IFN: human +1.13 (FDR 5e-18), no other species up; ANTXR2 present and expressed in all 10. Hagai bulk: rhesus −0.11, mouse −0.19, rat +0.08. Protein conserved (dN/dS 0.18–0.26, 86–91% identity): conserved sequence, unconserved regulation | [have] |
| 3e | **Motif: primate-specific, not human-specific.** The ISRE (`AGTTTCTTTTTCT`, chr4:80,125,370–382) sits +72 from the TSS of ENST00000506286, an upstream alternative first exon (the canonical TSS is 52 kb downstream), at the edge of an L1M1 repeat. It is identical in 17 of 19 primates in Ensembl's EPO alignment, including rhesus, which is not induced (Hagai). No non-primate aligns there or has a strict ISRE within 1 kb of any annotated TSS. So it cannot explain human-only induction | [done]: drop "human-specific motif" |

**A4 result (2026-11-29, `scripts/isre_species.py` -> `/data/antxr2/isre/`).**
The motif is primate-wide and present in rhesus, whose fibroblasts do not
induce ANTXR2. What it can support: a primate-specific ISRE that may make
induction possible; what makes human differ from rhesus is unexplained
(other cis changes, TSS usage of the upstream exon, or the single-study
rhesus result). Check next, if pursued: whether ENST00000506286's upstream
exon is used in human fibroblasts / epithelium (its usage decides whether
+72 is in a promoter at all), and rhesus vs human usage.

**Mechanism search (2026-11-29; user: overlap of an enhancer search and TF
regulons).** Scripts `mechanism_enhancers.py`, `mechanism_tf.py`; data
`/data/antxr2/mechanism/`, `/data/antxr2/raw/fantom5/`.
- **The +72 ISRE promoter is essentially unused.** FANTOM5 CAGE: the upstream
  exon's TSS (p32@ANTXR2) has 296 tags over 1,829 samples vs 180,309 for
  ANTXR2's main promoters (0.16%), mostly cell lines; zero in primary CD14+
  monocytes, DCs, T, B, NK cells, dermal fibroblasts and bronchial
  epithelium. FANTOM5 CD14+ monocytes treated with "IFN + N-hexane" (IFN type
  not confirmed) show no ANTXR2 change (128–140 vs mock 105–142 TPM) and no
  upstream TSS use. Drop the +72 element from the mechanism.
- **Rank 1, IFN-responsive elements in the locus** (ChIP-Atlas STAT1 / STAT2 /
  IRF9 / IRF1, chr4:79.85–80.20 Mb; ENCODE DNase in primary cells). ISGF3 binds
  intronic elements at +36, +65 and +66 kb and the canonical promoter, but
  those are either liver-line-only or open in every cell type. One element
  tracks the responder pattern: **r9, intron +56 kb (chr4:80,017,397–805)**,
  STAT1 + STAT2 bound under type I IFN (fibroblast-derived 2fTGH, fibrosarcoma),
  STAT1::STAT2 and GAS-type motifs, open in every responder cell type with
  DNase data (dermal, foreskin and lung fibroblasts; CD14+ monocytes; bronchial
  epithelium), open in ≤ 40% of T / B / NK samples. Secondary: r26 (−69 kb
  upstream; STAT1/2 + IRF1 bound in CD14+ monocytes; open in monocytes and
  bronchial epithelium, less specific).
- **Rank 2, regulons** (baseline ULM, CollecTRI; responders above every
  non-responder within the experiment): Kang 96 of 476 TFs, HTEC 50 of 520;
  only 4 in both (TBX5, NR1H4, ZBTB33, THRA), none a plausible IFN cofactor.
  Within Kang the CRE / ATF family (ATF3, CREB1) and IRF5 mark CD14+ monocytes
  and DCs, and ATF3 has a perfect motif in r9, but the ATF3 regulon is lower
  in ciliated than basal / club cells in HTEC.
- **Overlap: no transcription factor survives both ranks across experiments.**
  The data fit an accessibility model instead: the +56 kb STAT element is
  open in stromal, myeloid and epithelial cells and closed in lymphocytes
  (ENCODE), and in blood it also splits CD14+ from FCGR3A+ monocytes (below). Bronchial
  epithelium in ENCODE is cultured and basal-like, yet r9 is open there.
- **Single-cell ATAC, blood (2026-11-29; `scripts/mechanism_scatac.py`, 10x
  PBMC multiome 10k, RNA-annotated cell types):** r9 is open in exactly the
  responding blood cell types. Fragments per million: CD14+ monocytes 2.9,
  cDC 3.0 vs FCGR3A+ monocytes 1.2, pDC 0.8, CD4 T 0.8, NK 0.7, B 0.3, CD8 T
  0.2; cells with a fragment 5.5% / 6.7% vs ≤ 2.2%. **CD14+ vs FCGR3A+
  monocytes: 2.4× (186 of 3,388 vs 9 of 475 cells, Fisher p = 0.0003)**, while
  the canonical promoter is equal (32.2 vs 32.6 per million). r26 is
  myeloid-wide (CD14+ 6.7, FCGR3A+ 5.7) and does not split the monocytes.
  So within blood, the +56 kb STAT element explains both the lymphoid split
  and the within-monocyte split.
- **Airway (ciliated vs basal / club) is untested.** No public airway
  single-cell ATAC with cell labels was found in reach: LungMAP snATAC
  (GSE161383) is 5-kb bins without cell labels (raw reads are controlled
  access); ENCODE bronchial epithelium is cultured, basal-like and open at r9,
  which goes against the model there.
- **Species (2026-11-29; `scripts/mechanism_r9_species.py`, Ensembl
  EPO_EXTENDED):** r9 itself is old and conserved (aligns in 77 mammals;
  rhesus 96% identical over the core, mouse 63%). Of its four STAT-type PWM
  sites, the one ISGF3-type site (JASPAR STAT1::STAT2, chr4:80,017,509;
  human `AGAACTAGAAAGT`) is **great-ape-derived**: human, chimp, bonobo,
  gorilla and orangutan share an A where Old and New World monkeys, cow,
  sheep, horse and bat have C (`AGACCTAGAAAG`), and the C→A change raises the
  STAT1::STAT2 score from 0.76 to 0.88 (threshold 0.85). Mouse and dog carry
  other changes (0.63–0.65); gibbon has a different change (0.74). Every
  species with induction data except human lacks the site, matching
  human-only induction (rhesus, mouse, rat, cow, sheep, pig, horse, dog,
  bat). Prediction: great-ape cells induce ANTXR2; the claim rests on one
  base and a PWM threshold. The other three STAT1 sites are shared with
  rhesus.
  - **Decision (user, 2026-11-29): include only if great-ape data exist and
    support it. Not included.** The one same-design great-ape dataset,
    Hawash et al. 2021 (GSE155918; whole blood, human / chimpanzee / rhesus
    / baboon, gardiquimod or LPS, 4 and 24 h; `scripts/hawash_primates.py`),
    cannot test it: ANTXR2 falls in human whole blood under gardiquimod
    (−0.57 log2 at 4 h, 0 of 6 up; ISG15 +5.3) and in chimpanzee (−0.29), so
    the human positive control fails (whole blood is mostly cells that do
    not induce ANTXR2). No great-ape fibroblast, monocyte or epithelial IFN
    dataset was found.
- Remaining tests: an airway scATAC with ciliated / basal / club labels;
  a chimpanzee (or other great ape) fibroblast or monocyte IFN stimulation
  (none public found; this is what the species claim would need);
  STAT1/2 CUT&RUN in CD14+ vs FCGR3A+ monocytes and fibroblasts ± IFN-β;
  CRISPRi of r9 in fibroblasts or monocytes.

---

## 5. Analyses owed, ranked by what they unlock

| # | Analysis | Unlocks | Cost | Inputs |
|---|---|---|---|---|
| A1 | [done 2026-11-29, §3.2: peer-relative rise holds; mean test is A1b] **IFN-specific state change in gut epithelium.** Per population, IFN Δρ (healthy → inflamed) minus the median Δρ of all active programs, with the same donor-bootstrap draws (the adapter must keep its draws). Plus a donor-bootstrap test of ANTXR2's mean, inflamed vs healthy, by population | 2e; "more than a general rise" | low: data on disk | `landscape_ref/test_memento/*anova3*`, `fig1/cells/ibdverse.parquet` |
| A1b | [done 2026-11-29, mean; coupling not feasible, §3.2] **Paired uninflamed → inflamed** within donor (D1): GCA Martin 2019 (CD ileum, 11 donors; re-aligned counts), Kong 2023 (CD ileum, 6), Parikh 2019 (UC colon, 3). Mean per population first; coupling if detection allows | the "flare" sentence | medium | `fig1/cells/gca_extended.parquet`, re-aligned Martin libraries |
| A2 | **Fibroblast cross-dataset scatter**: draft done; GCA re-aligned done 2026-11-29. Module test and reliability done (§3.1): pre-specified bar not met | 2b; the "consistent across datasets" sentence | medium: GCA re-run after the queue | `landscape_ref`, `landscape_gca_ref`, `landscape_skin_ref` |
| A3 | [done with HTEC + keratinocytes, §3.3] **Other organs' epithelium**: dataset search (IFN-high vs IFN-low inflammation), pre-registration, extraction, both readouts | 2f; "epithelium" rather than "gut epithelium" | high: new data | to identify |
| A4 | [done: motif primate-wide, incl. non-induced rhesus, §4] **Promoter ISRE across species** vs induction | 3e; "human-specific motif" | low–medium | Ensembl / UCSC orthologous sequence |
| A5 | [done: no bulk rise; astrovirus response is mostly type III; ISG-high bystanders carry more ANTXR2 in 4 of 5 16 h samples (`scripts/triana_organoids.py`)] **Gut type I bridge**: GSE171620 (Triana 2021, human ileal organoids, astrovirus mock / 4 h / 16 h, endogenous IFN response) | links Figure 2's gut to Figure 3's stimulation | low–medium | GEO |
| A6 | [blocked: interferome.org down for maintenance on 2026-11-29] **Interferome lookup** for ANTXR2 (type I / II / III; human vs mouse) | independent corroboration of 3c/3d | very low | interferome.org |
| A7 | [done: keratinocytes GSE36287, §3.3] A second human type I vs γ stimulation dataset | 3c no longer rests on 2 HTEC donors | medium | to identify |
| A8 | IFN vs growth axis: IFN coupling within growth-score tertiles, plus partial correlation (§3.4 test plan, test 6) | separates the IFN rise from the growth axis | low; needs GPU | memento adapter |
| A9 | Bracq-specific (§3.4 test plan, tests 1–5 and 7): one-sample and matched-gene tests on the Bracq panel in 15 IBDverse cells; LGR5hi vs other crypt populations within donors; Bracq set robustness (no LGR5, leave-one-out); fetal epithelium from re-aligned GCA counts | panel 2g | medium; needs GPU and the re-aligned matrices | `landscape_ref`; re-aligned GCA fetal epithelium |

Wet-lab items stay out of scope for this paper, but are what would delete
"possible": human vs mouse (and macaque) fibroblasts ± IFN-β, an ISRE reporter
with and without +72, and a functional readout (collagen VI uptake ± IFN-β).

---

## 6. Decisions

Decided 2026-11-28:

- **D1. Tests for state contrasts.**
  - Any contrast that involves healthy tissue (healthy / uninflamed /
    inflamed trend; healthy vs inflamed) bootstraps donors.
  - Uninflamed vs inflamed is a within-donor comparison (cells resampled
    within donor), which needs paired biopsies.
  - Consequences:
    - The healthy → inflamed IFN rise holds in three epithelial populations
      (§3.2).
    - IBDverse ileum has no paired donors, so its earlier uninflamed vs
      inflamed tests leave the main line.
    - The paired test moves to GCA (A1b).
- **D2. Growth axis:** kept in view for its bearing on Bracq's stem-cell
  theory. Where it shows up and what it can and cannot say is in §3.4.
  Whether it becomes panel 2g waits on A8/A9.
- **D3. TF regulons:** both scatter versions drawn (§3.1). The non-TF
  version is cleaner and keeps the IFN set at ranks 1–17 of 113 in both
  pairs. Recommendation: non-TF in the main figure, TF version in Extended
  Data.
- **D4. Figure 1 → 2 hinge:** intended. Checked 2026-11-28: the gut's
  middling COL6/ANTXR2 holds within single datasets, so it is not a
  counting-mode artefact.
  - Gut Cell Atlas: gingiva 3.2× the median organ; large intestine 1.03×
    (2 of 6); small intestine 0.91× (last of 6).
  - Tabula Sapiens: skin 2.5×; small intestine 0.94× (11 of 17); large
    intestine 0.58× (last of 17).
  - Conversion factors scale every organ of a dataset alike, so within-dataset
    ranks do not depend on them.
  - Wording caveat: the ratio's link to HFS rests on two tissues (skin,
    gingiva). The hinge is motivation for looking at programs, not evidence;
    word it as an observation.

Open:

- **D5. Resampling for one-sample tests** (§3.4 test plan, tests 1–2). D1
  covers contrasts only. Proposed: donor bootstrap governs, because the
  claim is about people; cells within donor strata are reported as
  supporting. Waiting on your call.

---

## 7. Wording guardrails (standing)

- **Raw ρ is not centred on 0.** Random genes correlate +0.06 to +0.18 with
  random positively weighted programs (a long-gene vs mito / ribo axis;
  `bracq_tests.py null`). Specificity claims need the matched-gene register,
  a within-cell rank, or a stratified check.

- **Name the register.** Raw ρ ("does ANTXR2 move with the program") vs
  matched-gene excess / percentile ("more than a typical gene of its
  length"). A negative excess with a positive ρ is not negative coupling.
- **Say the qualifiers.** Weak, type I, human.
- **Not stromal-specific.** Fibroblasts are chosen for the collagen biology.
- **Scope:** epithelium and fibroblasts; lymphocytes not analysed.
- **Counting mode.** Compare absolute levels and ratios within a counting
  class only; IBDverse and Tabula Sapiens count introns, GCA and the dermal
  atlas do not.
- **LGR5hi stem is the exception** for IFN coupling; show it rather than
  average over it.
- **Within-cell coupling cannot name the upstream cytokine** (HTEC positive
  control); cytokine identity comes from stimulation and between-sample means.

---

## 8. What changed from the 2026-11-23 story

- Figure 2 now opens in fibroblasts with cross-dataset consistency, then
  moves to epithelium. Before, it opened with the crypt-to-villus gradient and
  the growth axis.
- The epithelial IFN claim is narrowed from "rises with inflammation in every
  population, above matched genes" to the state-change and mean-level
  statements in 3.2. Reasons: the donor bootstrap (D1; the rise holds in
  three of five epithelial populations, not every one), the cell-wide
  coupling rise, and the non-distinctive epithelial percentile.
- Other organs' epithelium is a new arm, not yet started.
- Dropped from the main line: Wnt / Bracq H1 (failed), partner availability,
  MRC2 absence in gut epithelium, the collagen within-subtype null (Extended
  Data candidate).
- 2026-11-28 (D1–D4): donor bootstrap for contrasts involving healthy
  tissue, which widens the healthy → inflamed result to three populations;
  the flare step needs paired GCA biopsies. Growth axis kept as the possible
  Bracq panel (§3.4). First fibroblast scatter drawn.
- 2026-11-29: Wnt gene sets checked (§3.4). Only Bracq's set measures
  intestinal Wnt output here, so PROGENy WNT's drop in inflamed LGR5hi cells
  is no longer read as Wnt signalling. Test plan for A8 / A9 fixed before
  any test was run.

- 2026-11-29 (still-owed items): module bar not met (IFN module 2nd / 3rd of
  18); IFN results survive composition-axis stratification; peer-relative
  epithelial rise holds; airway epithelium (HTEC) added as the other-organ
  arm; keratinocytes: γ lowers, α does not raise; the +72 ISRE is
  primate-wide (incl. rhesus), so "human-specific motif" is dropped;
  organoid astrovirus bridge negative at the bulk level; Interferome down.

- 2026-11-29: Figure 3 is means only. Kang 2018 PBMCs added: CD14+
  monocytes and dendritic cells rise, lymphocytes do not; the ISG claim is
  now "cell-type-dependent" (4 of 10 cell types up, keratinocytes
  inconclusive).

## 9. Suggested abstract shape

1. CMG2/ANTXR2 is a collagen VI receptor and Wnt co-receptor; its loss causes
   HFS; its mechanistic biology is almost entirely mouse-derived.
2. ANTXR2 is broadly expressed. In fibroblasts, the collagen-producing cells
   implicated in HFS, its receptor/substrate ratio fits skin and gingiva but
   not the HFS-involved gut.
3. A program co-expression screen places interferon programs at the top of
   ANTXR2's fibroblast profile in two gut datasets, and high in skin; as a
   module (with other inflammatory cytokine programs) it ranks 2nd–3rd of 18.
4. In gut epithelium ANTXR2 tracks type I interferon activity, and its
   interferon coupling is higher in inflamed Crohn's than in healthy ileum
   in progenitor, proliferating-stem and villus enterocytes; within the same
   patient, epithelial ANTXR2 is ~1.5× higher in inflamed mucosa. Airway
   epithelium shows the same coupling under type I IFN in vitro.
5. Stimulation shows type I IFN raises ANTXR2 modestly (~1.5–2× vs MX1
   ~950×) and cell-type-dependently: in fibroblasts, ciliated airway cells,
   classical monocytes and dendritic cells, not in lymphocytes or airway
   basal / club cells. In fibroblasts the induction is human-only among 11
   species, despite a conserved protein.
6. A primate-specific ISRE in an upstream promoter may permit induction, but
   it is shared with non-induced rhesus, so the human-specific step is open.
7. A regulatory input to human CMG2 that mouse models cannot report on.
