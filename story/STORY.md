# ANTXR2: the current paper story

**Status:** current as of 2026-11-29. This is the single source of truth for
the story, the figure plan and the analyses still owed. It replaces
`archive/docs/planning_summaries/paper_story_2026-11-23.md`. Most numbers below
are quoted from the archived lab notebook
(`archive/docs/planning_summaries/program_coexpression.md`, cited as *PC §
section*) or from `story/fig1_captions.md` / `story/fig2_captions.md`, which
record their provenance.

Status tags: **[have]** done and holds up · **[partial]** done but the claim
needs narrowing or a check · **[to do]** not done.

**Data rule (user, 2026-11-29).** Re-aligning is a method, not a result.
Every analysis uses intron-inclusive counts where they exist (IBDverse,
Tabula Sapiens, re-aligned GCA). Exon-only counts are allowed where no raw
reads are public, with a data-source note; where reads are public but not yet
re-aligned, the use is owed (A12), unless marked as an exception below.
Validation of the re-alignment lives in `story/realign_results.md`, not in the
story.

**What was re-aligned (audit 2026-11-29; full table in
`story/counting_mode_audit.md`).** Only Gut Cell Atlas small intestine. The
queue took every public library holding the landscape's epithelial or
fibroblast cells, postnatal and fetal: 122 libraries from 7 studies (Elmentaite 79, Martin 20, Holloway 9,
Dominguez 6, Yu 5, Wang 2, He 1). One gingiva library (GSM5005046, Williams
2021, 3′ v3) was re-aligned before the queue as a test; it now replaces its
released counts in 1b.
- In scope but not re-aligned: Fitzpatrick 2023 (8 duodenal 5′ v1
  libraries, 2.3k cells; no public reads found), two Holloway fetal libraries
  (no reads found), HT-243 (the archive holds a different library), Martin's
  two 3′ v1 libraries (one patient; chemistry not handled), Jaeger 2021 and
  Li 2019 (43 cells). These cells are left out of re-aligned analyses, not
  filled in from released counts.
- Exon-only counts still in use:
  - **no public reads** (allowed): Kong 2023 and the two unpublished sets;
  - **public reads, not re-aligned** (owed, A12): the other GCA organs in 1b
    and D4, and the dermal atlas (1b, 2b, §3.1);
  - **exceptions, exon-only by decision (user, 2026-11-29: "I wouldn't chase
    this"):** the Figure 3 stimulation ratios (counting-mode note in §4);
    Parikh 2019 in A1b (a within-patient ratio, so the counting factor
    cancels; re-counting adds reads but not patients); HTEC coupling in 2f
    (every claim is within HTEC against length-matched genes, and ANTXR2 is
    well detected in ciliated cells).

---

## 1. The claim

> ANTXR2/CMG2, the gene lost in hyaline fibromatosis syndrome (HFS), is
> expressed almost everywhere. In fibroblasts, the cells HFS's collagen
> pathology was attributed to, the programs ANTXR2 co-varies with point
> not to collagen but to interferon, consistently across gut datasets. In gut
> epithelium, ANTXR2 tracks interferon tone and inflammation. Exogenous
> stimulation shows why: ANTXR2 is a **weak**, **type I**,
> **cell-type-dependent** interferon-stimulated gene, and in fibroblasts the
> induction is **human-only**. What sets which cells respond is open: a
> STAT1/STAT2-bound intronic element matches the blood responders but not the
> airway ones, and no non-STAT interferon factor fits both (Extended Data).

The qualifiers are measurements, not hedges, and belong in the abstract.
"Weak": in the same Shaw experiment that puts ANTXR2 at +1.13 log2, MX1 is at
+9.89. "Human-only" is measured in fibroblasts and is stated for them.

### The arc

1. **Figure 1: where ANTXR2 is.** Ubiquitous at varying levels. Fibroblasts
   get the close look because they make the collagen HFS was attributed to.
   Their COL6/ANTXR2 ratio singles out gingiva and skin, but not the gut,
   although the gut is HFS-involved.
2. **Figure 2: what ANTXR2 travels with.** A program screen in fibroblasts
   finds interferon as the hit shared across datasets. It then extends to
   epithelium: in gut, ANTXR2 tracks type I interferon tone and rises with
   inflammation; airway epithelium in vitro shows the coupling under type I
   IFN.
3. **Figure 3: why.** Stimulation data make it causal and set its scope:
   weak, type I, cell-type-dependent, human-only in fibroblasts. A candidate
   element explains the blood pattern but not the airway one.

The inferential order matters and should be stated in the paper: **an
observational screen nominated interferon, which licensed the stimulation
data.** IFN was a screening result, not a prior hypothesis, so the screen gets
no planned-contrast exemption: its IFN claims need selection-aware evidence
(rank among all programs, consistency across datasets).

---

## 2. Figure 1: expression is broad; fibroblasts, because of collagen

Built: `scripts/fig1_*.py`, panels in `/data/antxr2/fig1/panels/`, captions
in `story/fig1_captions.md`.

| Panel | Content | Status |
|---|---|---|
| 1a | Body pictogram + Tabula Sapiens tissue × cell-group dot plot (28 tissues × 6 groups, 10x 3′ v3, donor-equal weight). ANTXR2 in every tissue and group; within-group range 5–12× (stromal, endothelial, myeloid, lymphoid), 14× neural, 125× epithelial. Detected in 140 of 153 TS cell types. | [have] |
| 1b | Fibroblast ANTXR2 and COL6/ANTXR2 by organ (19 organs, intron-inclusive scale). | [have] |
| S1 | Counting-mode calibration: intron counting inflates long genes, by cell type. | [have] |

**The Figure 1 → 2 hinge, in numbers (1b).** On COL6/ANTXR2, gingiva is
3.7× the median organ (60) and skin 2.4× (39), ranks 1 and 2 of 19. The two
HFS-involved intestinal sites sit at the median: small intestine 16.3 (rank
10, 1.00×), large intestine 16.0 (rank 12, 0.98×). That is the precise sense
in which gut is "unrevealing": the ratio that fits skin and gingiva says
nothing about the gut, so we asked what else ANTXR2 co-varies with there. It
holds within single datasets too (D4).

Wording guardrails:
- Fibroblasts are studied *because of* the collagen biology. Not because
  ANTXR2 is stroma-specific: it isn't, and compartment rankings flip with
  counting mode.
- Panel 1b claims consistency with known HFS biology, not collagen
  biology. No composite vulnerability score.

Data sources for 1b (methods, not results):
- Re-aligned, intron-inclusive counts: GCA small-intestine fibroblasts (5 of
  7 donors with ≥ 20 cells) and one gingiva donor (1 of 24; GSM5005046).
- The other GCA donors and organs and the dermal atlas are not re-aligned
  (their raw reads are mostly public; A12). They are converted donor by donor
  with chemistry-matched factors measured on the re-aligned libraries
  (fibroblast ANTXR2: 3′ v2 +0.61, 46 libraries; 3′ v3 +0.73, 3; 5′ +0.26,
  15). The 3′ v3 factor rests on 3 libraries; gingiva is half 3′ v3, so its
  value carries that uncertainty.

---

## 3. Figure 2: in fibroblasts ANTXR2 travels with interferon; in gut epithelium, with inflammation

### 3.1 Fibroblasts: interferon is the shared hit across datasets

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
- **Level in IBDverse fibroblasts, both registers** [have] (fig2_captions,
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

**Panel 2b: cross-dataset scatter** [have: draft redrawn 2026-11-29;
GCA comparison only in Figure 2 since 2026-11-30, skin in Extended Data].
`scripts/fig2_fib_scatter.py` -> `fig2/panels/fig2_fib_scatter_{nontf,all}`.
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

### 3.2 Gut epithelium: ANTXR2 tracks interferon tone and inflammation

Motivation: Bracq et al. 2025 (EMBO Mol Med; mouse DSS colitis) tie CMG2 to
epithelial repair after injury. Their mechanism is Wnt in regenerating stem
cells; our earlier pre-registered Wnt test (H1) failed, and the §3.4 tests do
not support a specific stem-cell Wnt link.

**Note the complementarity.** In our data, LGR5hi stem cells are the one
epithelial population with no IFN coupling (below its 200 matched genes in
every state, 9–39th percentile; with 1000 or all length-matched genes it
sits at their middle, 28–60th, so say "no IFN coupling", not "below matched
genes") and no change in mean with inflammation. The human IFN link sits in
progenitors and differentiated cells, not in Bracq's compartment. Present
this as a different arm of the inflammation link, not as confirmation of
Bracq.

**What we have, and how strong each piece is**

| Readout | Result | Test | Status |
|---|---|---|---|
| ANTXR2 mean vs type I score across samples | crypt OLFM4lo type I +0.14 (p < 0.001; by state inflamed +0.45, uninflamed +0.28, healthy +0.07), γ ≈ 0; LGR5hi stem +0.20 (p 0.004), γ −0.07; inflamed top villus +0.36 (p < 0.001) vs γ +0.09; fibroblasts n.s. | donor-clustered regression on donor × state samples (PC § "Type I vs IFN-gamma split") | [have]. Type I and γ scores correlate 0.6–0.9, so present this as the type I-leaning between-sample association it is |
| **ANTXR2 mean, healthy vs inflamed** | log2 ratio of donor means: top villus +0.67 (CI +0.47 to +0.87), prog/prec crypt OLFM4lo +0.44 (+0.25 to +0.63), prog/prec crypt OLFM4hi +0.34, prog OLFM4int MKI67 +0.25, stem MKI67 +0.24 (all q ≤ 0.015). Unchanged: LGR5hi stem (−0.06), prog crypt OLFM4hi (+0.04). Healthy vs uninflamed: nothing (q ≥ 0.39). Trend significant in top villus and prog/prec OLFM4lo | donor level (one sample per donor; 16–223 donors per arm), donor bootstrap 10,000 draws + Mann-Whitney, BH over 7 populations (`scripts/mean_by_state.py` -> `fig2/tables/2d_mean_by_state.csv`) | [have] |
| **IFN coupling, healthy vs inflamed** (governing test, D1) | Δρ inflamed − healthy, 5 non-TF IFN programs. **prog/prec crypt OLFM4lo** +0.09 to +0.17, 4 of 5 at q < 0.10 (q 0.006–0.077). **top villus** +0.04 to +0.10, 3 of 5 (q 0.048–0.072). **stem MKI67** +0.18 to +0.28, 2 of 4 (type I IFN q 0.048, IFN-γ CytoSig 0.071). Matched-gene register: 11 of 27 at q < 0.10 (prog/prec 5 of 5). Unchanged: LGR5hi stem (Δρ −0.05 to −0.06), prog crypt OLFM4hi, fibroblasts (coupled in all states). q is one BH over every active non-TF program × population test | memento donor bootstrap, 2000 draws, three-state run (`*__anova3__rho.csv`; table `fig2/tables/2_anova3_rho.csv`) | [have] |
| IFN coupling, three-state trend | same populations; 9 of 27 IFN tests at q < 0.10 (prog/prec q 0.001–0.04) | same draws | [have] |
| IFN coupling by state, cell resampling | excess rises healthy → uninflamed → inflamed: top villus 0.045 / 0.077 / 0.137; crypt OLFM4lo 0.024 / 0.048 / 0.127; MKI67 stem 0.012 / 0.032 / 0.094; LGR5hi −0.011 / −0.008 / −0.028 | cells within donor strata; treats the patient groups as fixed, so not the test for contrasts involving healthy donors (D1) | supporting only |
| IFN rise vs everything else | peer-relative rise, the growth axis and the composition axis checked (below) | | [have] |
| **ANTXR2 mean, uninflamed vs inflamed, same patient** (A1b) | below | paired, within patient | mean: [have]; coupling: not feasible |
| Not immune contamination | epithelial IFN coupling survives immune-doublet and ambient-Ig filters (crypt inflamed 0.224 → 0.193 / 0.228) | | [have] |

**The flare step: paired biopsies (A1b; `scripts/a1b_paired.py` -> `/data/antxr2/a1b/`).**
IBDverse ileum has one sample per donor (0 of 66 inflamed / 52 uninflamed CD
donors contribute both), so the within-patient contrast (D1) uses the GCA
paired biopsies: Martin 2019 (CD ileum; re-aligned reads only: 10 of its 11
paired patients were re-aligned, and 4 have ≥ 20 cells on both sides), Kong
2023 (CD ileum, 6 donors; colon, 4; released counts, no public reads) and
Parikh 2019 (UC colon, 3; released counts; raw reads are public, GSE116222,
but kept exon-only by decision, see the data rule). Mean expression,
within patient, inflamed vs neighbouring uninflamed biopsy; per patient ×
population log2(inflamed / uninflamed) of pooled CP10k, ≥ 20 cells each side.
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
- Not tested: paired coupling. Too few patients with enough epithelial cells
  in both biopsies (3–9 per population), and ANTXR2 is sparse in the
  exon-only Kong counts.
- Caveat: within-population state shifts (e.g. maturation, which raises
  ANTXR2 in IBDverse) are not controlled.

**What the IFN rise is not** (`scripts/shared_axis.py`, `scripts/bracq_tests.py growth`):
- *Not a cell-wide lift.* Peer-relative change (IFN Δρ minus the median Δρ
  of all ~470–500 active programs, same donor-bootstrap draws): prog/prec
  crypt OLFM4lo +0.09 to +0.17 (5 of 5 p ≤ 0.03; 79th–95th percentile of all
  program changes); stem MKI67 +0.12 to +0.23 (2–3 of 4 p < 0.05); top villus
  +0.03 to +0.10 (4 of 5 p < 0.01). The median program barely moves (−0.004
  to +0.055).
- *Not the composition axis.* Stratified within donor by long-gene share or
  mito + ribo share, the healthy → inflamed IFN rises are unchanged or
  slightly larger in all three populations. Peer-relative under long-gene
  stratification: holds in prog/prec (5 of 5) and stem MKI67; weakens at the
  villus top (2 of 5 on ρ).
- *Not the growth axis* (A8; type I IFN is anti-proliferative, so this was
  the main alternative). Re-estimated within donor × growth-score tertiles
  (E2F + MYC V1), donor bootstrap: prog/prec OLFM4lo Δρ +0.08 to +0.17 (as is
  +0.08 to +0.17), top villus +0.04 to +0.10 (unchanged), stem MKI67 +0.16 to
  +0.29. Partial correlation (IFN given growth), inflamed − healthy: holds for
  4 of 5 programs in prog/prec (p < 0.02), 3 of 5 at the villus top
  (p < 0.03), 3 of 5 in stem MKI67 (p < 0.05). Growth coupling itself does not
  change with inflammation. (`/data/antxr2/bracq/test6_{growth,partial}.csv`)
- *What the composition axis does inflate:* healthy-state raw coupling (e.g.
  prog/prec JAK-STAT ρ +0.28 → +0.14 with mito + ribo held fixed). Do not
  cite healthy epithelial raw ρ as evidence.
- *Within-cell calibration:* in inflamed villus the IFN programs rank only
  55th among the cell's programs (nearly everything is high there); inflamed
  stem MKI67 88th, prog/prec 65th. In epithelium IFN reads 86–99th
  matched-gene percentile within a state, but 16–52% of all programs reach
  ≥ 90th in those columns. The epithelial claim is about the state change and
  means, not about IFN standing out within a single state; that stronger
  claim belongs to fibroblasts (3.1).

The defensible sentence now: *ANTXR2's coupling to interferon programs is
higher in inflamed Crohn's ileum than in healthy ileum in progenitor,
proliferating-stem and villus enterocytes, beyond the change in other programs
and independent of growth state; its mean expression is higher in the same
populations (up to 1.6× at the villus top); within the same patient,
epithelial ANTXR2 is higher in inflamed than in neighbouring uninflamed mucosa
(12 of 15 patients, ~1.5×); and its expression tracks type I interferon
activity across samples.* The flare claim (same patient) is about expression
level, not coupling.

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
- Mean: Figure 3 (ANTXR2 up in ciliated cells in HTEC and in a second airway
  experiment).

**Skin keratinocytes** (GSE36287, Swindell 2012, 3 donors, arrays;
`scripts/keratinocyte_ifn.py`): ANTXR2 does not rise with IFN-α (+0.03 to
+0.14 log2 on the expressed probes, n.s.) and falls with IFN-γ (−0.50 /
−0.61, p = 0.06–0.26). The IFN-α arm is mild here (MX1 ×2.9, RSAD2 ×17;
IFN-γ gives CXCL10 ×390).

Reading: a second epithelium (airway) reproduces the coupling under type I
IFN in vitro; skin keratinocytes do not show a type I rise at this dose.
No in vivo non-gut epithelium has been analysed; the HTEC coupling data are 2
donors. Word it as "airway epithelium in vitro", not "epithelium in general".
The second airway experiment (Bejjani 2026, §4) is pseudobulk only, so it
gives means, not coupling.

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
   - Inflammation leaves LGR5hi stem and prog crypt OLFM4hi unchanged and
     raises the other five populations, most at the villus end (§3.2).
2. **Matched-gene ladder** (`scripts/program_landscape_differentiation.py`):
   - IBDverse: relative to LGR5hi stem, proliferative populations sit −0.80
     to −0.96 log2 (0–2nd anchor percentile) and differentiated enterocytes
     +0.63 to +1.53 (82–96th). Holds within populations across maturation
     quartiles.
   - GCA (re-aligned): TA −0.32 (20th percentile) and enterocytes +1.11 (92nd)
     relative to stem, but only 6 and 5 donors have enough of both; within
     population, the most mature quartile is above the least in TA (+0.92,
     98th, 16 donors) and enterocytes (+0.17, 76th, 26 donors). Same
     direction, thin.
3. **Co-expression tilt** (`scripts/program_landscape_cycling.py`; in the
   current landscape this is the "Growth & biosynthesis" cluster, −34
   percentile points in the crypt, −3 at the villus top, −4 in fibroblasts).
   - **Tested** (A9 test 2, donor bootstrap): in every crypt population and
     every state, ANTXR2 sits at the 1st–8th matched-gene percentile on E2F /
     MYC V1 / mTORC1 (q < 0.01). That includes LGR5hi stem. At the villus top
     and in fibroblasts it is mid-range.
   - It survives removing MKI67+ cells: E2F z −1.17 → −1.10, and 20 of 23
     epithelial cells stay negative on the growth score among MKI67-negative
     cells. So it is growth / biosynthesis, not division.
   - GCA (re-aligned) TA cells, cycling vs non-cycling quartile (16 donors;
     69% vs 3% MKI67+): ANTXR2 −0.42 log2 while matched genes rise +0.50;
     excess −0.93, 4th percentile, lower than the median anchor in 94% of
     donors.
   - The IFN rise is independent of it (§3.2, A8).

**Bracq's theory.** In CMG2-knockout mice after DSS colitis, epithelium
reverts to the fetal-like regenerative state normally. The next step fails:
fetal-like → Lgr5+ stem cells, with β-catenin not reaching the nucleus. Wnt
acts through CMG2–LRP6, so restitution fails. Baseline guts are normal.

**What the human data say (A9, tests run 2026-11-29 on a fixed plan;
`scripts/bracq_tests.py`, `/data/antxr2/bracq/`):**
- **LGR5hi stem cells, Bracq's Wnt-output set:** ρ +0.26 to +0.27 in all
  three states (p < 1e-4), but no more than matched genes: 80th, 66th, 86th
  percentile (excess p 0.11, 0.34, 0.045; plan q 0.19, 0.40, 0.09). Other
  crypt populations are at or below matched genes (prog/prec OLFM4lo 6th–8th;
  stem MKI67 below in uninflamed and inflamed).
- **Why the raw ρ looked stem-specific:** in LGR5hi cells most genes couple
  positively to Wnt programs, long genes most of all (Spearman 0.58 with
  length at ANTXR2-like expression). Genes of ANTXR2's length and expression
  sit at +0.21 with Bracq's set. Its heaviest genes are themselves long (LGR5
  146 kb, ZNRF3 173 kb, EPHB2 210 kb, SMOC2 232 kb), and IBDverse counts
  introns. (`genes_wnt.csv`, `panels/genes_wnt.png`)
- **LGR5hi vs neighbours, within donors:** raw ρ higher in LGR5hi in 5 of 6
  comparisons (Δρ +0.14 to +0.37, p ≤ 0.002); against matched genes only
  inflamed LGR5hi vs stem MKI67 differs (+0.28, p 0.001). Mostly a general
  rise in coupling, not something particular to Wnt.
- **Across states:** LGR5hi Wnt-output coupling does not change with
  inflammation (ρ 0.27, 0.26, 0.26; trend p 0.82).
- **Robustness rule** (fixed in advance): the matched-gene excess stays
  positive without LGR5 and with each gene left out, in all three states. It
  is met, but only shows the point estimate does not hinge on one gene; the
  full set is not significant to begin with.
- **Fetal epithelium** (A9b, re-aligned GCA, 47,674 cells, 23 donors): the
  gate passed (ANTXR2 above the floor in 6 fetal populations, 10–18 donors
  each; Bracq's fetal YAP program active in all). In fetal stem cells ANTXR2
  couples to the fetal YAP program (ρ +0.40, p 0.014; 96th percentile, excess
  p 0.051) and the Wnt-output set (ρ +0.29; 79th, p 0.18), but it is high on
  almost every program there (median 91st percentile). On Bracq's two sets no
  fetal population has ANTXR2 above matched genes; S-phase cycling cells are
  below (p 0.001, 0.025).
- Bracq's fetal YAP program is inactive in every IBDverse epithelial
  population (activity SD < 0.2).
- The earlier pre-registered test (crypt Wnt-output coupling higher in
  inflamed tissue, H1) failed.

**Conclusion.** The human data do not support a specific ANTXR2–Wnt link in
stem cells or a specific link to the fetal-like state. What holds: ANTXR2
marks low-growth states in the crypt (formally tested, replicated in GCA TA
cells), and that axis is separate from interferon. **Panel 2g is dropped from
the main figure**; at most one Extended Data panel or a sentence.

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
  variation; for the others it is 4–9%.
- **The others mostly measure other axes in this tissue.** PROGENy WNT's
  score loads on immune and cytoskeletal genes; the TCF7L2 regulon's on
  proliferation, so it inherits ANTXR2's low-growth tilt; hallmark Wnt on
  pathway machinery and Notch.
- **Use.** Bracq's set is the primary Wnt readout. PROGENy WNT, CytoSig WNT3A
  and the regulons go in a supplementary table if anywhere.
- **Interpretive limit.** Bracq's set is close to a stem-cell identity
  signature, and LGR5 also defines the population.

### Figure 2 layout (proposal)

Superseded by D11 (four figures; Figure 2 as of 2026-11-30 = 2a diagram, 2b
IBDverse × GCA scatter, 2c gene-gene heatmap, 2d gut epithelial coupling per
donor, 2e airway HTEC; D12). Kept for the panel history.

| Panel | Content | Status |
|---|---|---|
| 2a | Gut dataset (IBDverse UMAP; was 1c) + screen schematic: programs, 200 span-matched genes, two registers | [have] UMAP; schematic [to do] |
| 2b | Fibroblast cross-dataset scatter, IFN top-right (non-TF version), reliability on each panel | [have] draft |
| 2c | Fibroblast IFN level: ρ vs matched genes, rank among programs, three states | [have] numbers; panel [to do] |
| 2d | Gut epithelium: ANTXR2 mean vs type I score across samples; mean by state, donor-level test | [have] numbers; panel [to do] |
| 2e | Gut epithelium: IFN coupling healthy → inflamed by population (donor bootstrap; `fig2b_simple` or an IFN-only cut of it); paired uninflamed → inflamed ANTXR2 mean, one line per patient (A1b) | [have] both; paired panel [to do] |
| 2f | Airway epithelium (HTEC ciliated): IFN coupling by stimulus | [have] numbers; panel [to do] |

Extended Data candidates: the 118-program landscape and its goblet/myeloid
supplement (S2); contamination controls; the ECM-role control genes;
per-dataset reliability; the growth axis (crypt growth tilt, GCA TA
replication, A8 independence from IFN); the Bracq tests as a negative result.

---

## 4. Figure 3: a weak, type I, cell-type-dependent interferon-stimulated gene

Scripts: `program_htec_ifn.py`, `program_ifn_type_split.py`,
`program_organoid_ifng.py`, `kang_pbmc_ifnb.py`, `hae_ifn.py`,
`keratinocyte_ifn.py`.

**Figure 3 is means only (user, 2026-11-29).** Every panel reports ANTXR2's
mean expression under stimulus; within-cell coupling stays in Figure 2.

**In vivo opening (D12, 2026-11-30).** Figure 3 starts with the level in
inflamed gut epithelium, moved from the four-figure trial's epithelium figure:
ANTXR2 per donor by state in IBDverse ileum (inflamed / healthy 1.2-1.6× in 5 of
7 populations, q < 0.05) and same patient, inflamed vs uninflamed biopsy (up in
12 of 15). Two caveats go with it: the size of a patient's ANTXR2 rise does not
track the size of the ISG rise (Spearman 0.17), so the in vivo rise is not
shown to be interferon-driven; and no type I stimulation of human gut
epithelium exists in the data (mouse colon organoids got IFN-γ, ileal
organoids astrovirus, mostly type III; neither raised ANTXR2). State it as
"higher where interferon is high", then let the stimulation panels say what
interferon does.

**Counting mode (audit, 2026-11-29): Figure 3 stays on exon-only counts.**
Every stimulation dataset is exon-only: Cell Ranger < 7 for Kang, HTEC,
Bejjani and the organoids, transcript quantification for Hagai and Shaw, and
arrays for keratinocytes. Raw reads are public for most (Kang 43 GB, HTEC
640 GB, Bejjani 170 GB, Triana 238 GB, mouse organoids 32 GB). They are not
re-aligned, for three reasons:
- **Each number is a within-experiment, within-gene ratio** (stimulated /
  control, same library type and counting mode on both sides). Counting
  introns rescales a gene's counts by a factor set by its length and the
  chemistry (ANTXR2 +0.26 to +0.73 log2), and that factor cancels in the
  ratio.
- **The tally compares ratios within an experiment;** across experiments only
  directions are compared.
- **What intron counting could change is second order.** It would raise
  ANTXR2 UMIs about 1.2–1.7×, tightening the low-count cell types (airway
  basal and suprabasal, HTEC club), but it cannot reverse a direction already
  measured. Intronic reads also report nascent transcription, so the rise
  might appear earlier or larger at 2 h. "Weak" is stated for mature mRNA (exon
  counts) against MX1 measured the same way.
Within-cell coupling in HTEC (2f) is not a ratio, but it is also kept
exon-only by decision (data rule): its claims are within HTEC, against
length-matched genes.

**Cell-type tally, IFN stimulus datasets only, means** (2026-11-29). Type I
IFN raises ANTXR2 in 4 cell types and not in 5; airway basal cells disagree
between two experiments; 2 inconclusive:

| Cell type | Experiment | Type I IFN | Within-experiment comparison |
|---|---|---|---|
| Dermal fibroblasts | Hagai IFN-β bulk (6 donors); Shaw; Hagai dsRNA | up (+0.53 log2, 6 of 6; dsRNA 1.5×) | — |
| Airway ciliated | HTEC (2 donors); Bejjani 2026 IFN-β 1 nM (4 donors) | up in both: HTEC 1.2–2.2×; Bejjani +0.31 log2 at 2 h, +0.97 at 6 h, 4 of 4 donors at both | vs basal / secretory, same cultures |
| CD14+ monocytes | Kang 2018 PBMC IFN-β 6 h (8 donors) | up (1.57×, 8 of 8, p = 0.008) | vs lymphocytes, same pools |
| Dendritic cells | Kang 2018 | up (2.0×, 5 of 5, t p = 0.036) | |
| FCGR3A+ monocytes | Kang 2018 | flat (0.92×) | |
| B cells | Kang 2018 | flat / down (0.82×, n.s.) | |
| CD4 T cells | Kang 2018 | down trend (0.78×, 2 of 8 up, p = 0.055) | |
| CD8 T cells | Kang 2018 | flat / down (0.65×, n.s.) | |
| Airway secretory / club | HTEC; Bejjani | flat in both (Bejjani +0.29 / +0.02 log2, 3 and 2 of 4 up) | |
| Airway basal | HTEC; Bejjani | **disagree**: HTEC down (0.5–0.8×); Bejjani up (+0.77 / +0.78 log2, 4 of 4 at both times) | |
| Airway suprabasal | Bejjani | inconclusive (+0.29 log2, 3 and 2 of 4 up; 8 UMIs per control sample) | |
| Skin keratinocytes | GSE36287 (3 donors) | inconclusive: IFN-α arm weak (MX1 +1.5 log2); fibroblast-scaled expectation ~+0.08 | |

Every Kang cell type mounts a similar ISG response (MX1 +4.9 to +5.9 log2),
so the blood split is not stimulus strength. In Bejjani, basal cells mount
the strongest ISG response (MX1 +5.7 / +6.5) and ciliated cells the weakest
(+2.7 / +4.4), yet both raise ANTXR2. ANTXR2 counts are low in both airway
experiments (HTEC basal and club 12–49 UMIs per control; Bejjani 16–78 per
cell type × donor), which may explain the basal disagreement.

Wording: *type I IFN raises ANTXR2 in a cell-type-dependent way: in
fibroblasts, ciliated airway cells (two experiments), classical monocytes and
dendritic cells, but not in lymphocytes, non-classical monocytes or airway
secretory cells.* Do not cite airway basal cells either way. The human-only
result (Shaw, Hagai) is from fibroblasts and is stated for that cell type.

| Panel | Content | Status |
|---|---|---|
| 3a | **ISG, weak.** Hagai dermal fibroblasts, paired bulk, IFN-β 8 h: human +0.53 log2, 6 of 6 donors. Airway ciliated cells in two experiments (HTEC α 1.2–2.2×, β 1.25–1.5×; Bejjani β +0.31 / +0.97 log2) | [have] |
| 3b | **Scale.** ANTXR2 against MX1 / IFIT1 / RSAD2 in the same experiments (Shaw: +1.13 vs MX1 +9.89; Hagai: +0.53 vs ISGs 5–9) | [have] |
| 3c | **Type I-specific.** HTEC: α and β raise ANTXR2 in ciliated cells, γ and λ ≈ 1 (basal cells go down under γ). Mouse colon organoids + IFN-γ: no rise. Keratinocytes: IFN-γ lowers ANTXR2 (−0.5 to −0.6 log2), IFN-α does not raise it (mild arm). Ileal organoids + astrovirus (mostly type III; GSE171620): no bulk rise | [have]; "γ does not raise it" rests on 3 systems |
| 3d | **Cell-type-dependent.** The tally above; within-experiment splits in Kang (myeloid vs lymphoid; CD14+ vs FCGR3A+) and airway (ciliated vs secretory) | [have] |
| 3e | **Human-only in fibroblasts.** Shaw 2017, 10 species, type I IFN: human +1.13 (FDR 5e-18), no other species up; ANTXR2 present and expressed in all 10. Hagai bulk: rhesus −0.11, mouse −0.19, rat +0.08. Protein conserved (dN/dS 0.18–0.26, 86–91% identity): conserved sequence, unconserved regulation | [have] |
| ED (was 3f) | **Mechanism, negative.** r9 accessibility matches responders in blood, fails in airway; the locus-wide scan and the non-STAT factor test find nothing that fits both | **Extended Data** (user, 2026-11-29, D10) |

**Mechanism (2026-11-29; user: overlap of an enhancer search and TF
regulons).** Scripts `isre_species.py`, `mechanism_enhancers.py`,
`mechanism_tf.py`, `mechanism_scatac.py`, `mechanism_r9_species.py`,
`hae_ifn.py`; data `/data/antxr2/mechanism/`, `/data/antxr2/hae_ifn/`.
- **The +72 ISRE is out.** The motif (`AGTTTCTTTTTCT`, +72 from the TSS of the
  upstream alternative first exon ENST00000506286) is shared by 17 of 19
  primates, including non-induced rhesus. Its promoter is essentially unused:
  FANTOM5 CAGE gives 0.16% of ANTXR2's start-site tags there, mostly from cell
  lines, and zero in primary monocytes, DCs, lymphocytes, dermal fibroblasts
  and bronchial epithelium.
- **Enhancer search** (ChIP-Atlas STAT1 / STAT2 / IRF9 / IRF1 × ENCODE DNase in
  primary cells). One element tracks responders in blood and ENCODE: **r9,
  intron +56 kb (chr4:80,017,397–805)**, STAT1 + STAT2 bound under type I IFN,
  STAT1::STAT2 and GAS-type motifs, open in dermal, foreskin and lung
  fibroblasts, CD14+ monocytes and (cultured, basal-like) bronchial epithelium;
  open in ≤ 40% of T / B / NK samples. Secondary: r26 (−69 kb; myeloid-wide).
- **Blood single-cell ATAC** (10x PBMC multiome 10k): r9 fragments per million
  CD14+ monocytes 2.9, cDC 3.0 vs FCGR3A+ monocytes 1.2, pDC 0.8, CD4 T 0.8,
  NK 0.7, B 0.3, CD8 T 0.2. **CD14+ vs FCGR3A+ monocytes 2.4× (Fisher p =
  0.0003)** with the canonical promoter equal. So in blood r9 matches both the
  lymphoid split and the within-monocyte split.
- **Airway single-cell ATAC** (Bejjani 2026, GSE330156 snATAC 3 donors,
  GSE330157 multiome 2 donors; authors' pseudobulk per cell type × time):
  **r9 does not match the airway responders.** It is nearly closed in ciliated
  cells, the one airway type that responds in both experiments: snATAC 0.20
  per million in-peak counts (20 counts in 102 M) vs basal 0.95, secretory
  1.34; multiome 0 of 18 M in ciliated cells at 0 h vs basal 1.07, secretory
  1.42 per million. It does not open with IFN-β (snATAC ciliated 0.17 / 0.18
  at 2 / 6 h; secretory 1.34 → 0.76). The canonical promoter is equally open
  across types (17–24 per million).
- **Regulons** (baseline ULM, CollecTRI; responders above every non-responder
  within the experiment): Kang 96 of 476 TFs, HTEC 50 of 520; only 4 in both
  (TBX5, NR1H4, ZBTB33, THRA), none a plausible IFN cofactor. No transcription
  factor survives both the enhancer and regulon ranks across experiments.
- **r9 across species:** its single ISGF3-type site arose in great apes
  (human, chimp, bonobo, gorilla, orangutan share an A where monkeys and other
  mammals have C; STAT1::STAT2 score 0.76 → 0.88). **Decision (user,
  2026-11-29): include only if great-ape data exist and support it. Not
  included.** The one same-design great-ape dataset (Hawash 2021, whole blood,
  `scripts/hawash_primates.py`) fails its human positive control; no
  great-ape fibroblast, monocyte or epithelial IFN dataset was found.
- **Locus-wide scan for one element that fits both blood and airway**
  (`scripts/mechanism_locus_scan.py` -> `mechanism/locus_scan.csv`; criteria
  fixed before looking). Elements: the 68 airway snATAC peaks in
  chr4:79.85–80.20 Mb. A (airway): ciliated > secretory in all 3 donors at 0 h
  or 6 h. B (blood): CD14+ > FCGR3A+ monocytes (Fisher p < 0.05), and cDC and
  CD14+ above every lymphocyte type.
  - **No element passes both** (A 13, B 5, both 0; 1.0 expected by chance).
  - The B elements (r9's two peaks, −4 kb, −54 kb, r26), all STAT1/STAT2
    bound, are **more** open in secretory than ciliated cells, the wrong
    direction for airway.
  - Post hoc, not a criterion: the −54 kb element (STAT1/STAT2/IRF1 bound, 6
    type I experiments) passes B and "opens" with IFN-β in ciliated cells
    while closing in secretory cells. Per donor this rests on 0 → 4, 52 → 49
    and 9 → 26 counts, so it is noise. It is also most open in airway basal
    cells and open in ENCODE CD4 T cells. Not a candidate.

- **Non-STAT interferon factors, the last try** (user, 2026-11-29: "if
  negative, give up"; `scripts/mechanism_nonstat_tf.py` ->
  `mechanism/nonstat_tf*.csv`; criteria fixed before looking). Model: the
  chromatin is open in responders, and a second interferon factor that binds
  the locus is higher in responders. Factors: the DNA-binding non-STAT
  factors in the Hallmark IFN-α / IFN-γ sets (IRF1, 2, 4, 5, 7, 8, NFKB1,
  ELF1, BATF2, ARID5B, HIF1A, SP110), with the IRF and NF-κB families
  completed (IRF3, IRF6, RELA, RELB, REL, NFKB2); 18 in all. A factor passes
  if, at IFN-β 6 h, its mRNA is higher in every blood responder than every
  non-responder (Kang), higher in ciliated than secretory cells in all 4
  Bejjani donors, and it is ChIP-bound (ChIP-Atlas) at an element open in
  both ciliated cells and CD14+ monocytes / cDC.
  - 8 of the 68 elements are open in responders of both lineages: the
    canonical promoter peaks, an intronic element at +14.6 kb
    (chr4:80,058,784–996; the most open after the promoter), one at +15 kb
    and one at −125 kb. 14 factors are ChIP-bound at one of them.
  - Blood 2 (RELA, RELB), airway 5 (IRF2, IRF3, IRF5, IRF6, RELA), both 1
    (0.6 expected by chance). **No IRF passes blood**: non-responders express
    as much or more (IRF1 4.2 vs 1.8 CP10k, IRF7 19.4 vs 15.3, IRF8 8.8 vs
    1.0, ELF1 3.1 vs 1.1).
  - **RELA passes on paper and fails both follow-ups** (post hoc). Its blood
    margin is 5% (0.353 vs 0.335 CP10k), holds in 3 of 8 donors, and has a
    donor-bootstrap probability of 0.70. NF-κB *activity* (CollecTRI NFKB and
    RELA regulons, PROGENy NFkB) does not follow responders anywhere: in blood
    FCGR3A+ monocytes score above dendritic cells; in airway ciliated cells
    score **below** secretory cells in all 4 Bejjani donors and below club and
    basal cells in HTEC.
  - IRF6, IRF7 and BATF2 have no ChIP-Atlas data; none passes blood anyway.
  - **Negative. The search stops here (D10).**
- **Accessibility trend only** (user, 2026-11-29: drop expression beyond
  "nonzero"; `mechanism_nonstat_tf.py --trend` -> `mechanism/nonstat_trend.csv`;
  criteria fixed before looking). 13 factors detected in responders of both
  lineages and with ChIP data; 36 of the 68 airway peaks are bound by one.
  Direction only, no all-donor or significance bar: ciliated > secretory
  mean (0 h or 6 h), and CD14+ > FCGR3A+ with CD14+ and cDC above every
  lymphocyte type.
  - **Bound elements fit no better than unbound ones**: both lineages 1 of 36
    (3%) vs 2 of 26 unbound (8%); blood alone 14% vs 23%.
  - The three "fits" are ties. −4.3 kb (HIF1A / RELA / STAT1): ciliated 0.44
    vs secretory 0.42 at 0 h, reversed at 6 h and in the multiome. +15.1 kb:
    11 vs 2 counts, blood margins 10–20%. −69.3 kb: 1 of 3 donors.
  - **Closest partial fit: an intronic element at +14.6 kb**
    (chr4:80,058,784–996). Airway fits cleanly: ciliated cells are the most
    open airway type at 0, 2 and 6 h (89 / 100 / 118 counts vs secretory 17 /
    30 / 34), 3 of 3 donors at both times, and the multiome agrees. It is an
    interferon-type element: ChIP-bound by all five NF-κB subunits, IRF1, ELF1
    and STAT1, with κB, IRF1, ELF1 and STAT1::STAT2 motifs and no
    ciliated-lineage (RFX / FOXJ) motif. But it is equally open in every blood
    cell type (19–25 per million), so it says nothing about the blood split.
    It was already one of the 13 airway passers in the locus scan.
  - Reading: the best the data offer is two lineage-specific elements, +14.6
    kb for airway and r9 for blood, each flat or wrong in the other lineage.
    That is the generic "chromatin differs by cell type" statement, so it
    goes into Extended Data as an observation, not a mechanism.

Reading: r9 is a blood-and-fibroblast candidate, not a general explanation.
Ciliated airway cells raise ANTXR2 while every STAT-bound element in the locus
is less open in them than in non-responding secretory cells. So no single
accessible element explains cell-type dependence across lineages. The most the
data support is a lineage-restricted candidate: r9 for myeloid cells (and
plausibly fibroblasts), with the airway route unexplained. No non-STAT
interferon factor rescues a shared route either. The mechanism of
cell-type dependence is open, and the paper says so. The tests that would settle it (STAT1/2 CUT&RUN in
CD14+ vs FCGR3A+ monocytes and fibroblasts ± IFN-β; CRISPRi of r9; a great-ape
fibroblast or monocyte IFN stimulation) are future work for the Discussion,
not planned for submission (user, 2026-11-29).

---

## 5. Analyses owed, ranked by what they unlock

| # | Analysis | Unlocks | Status |
|---|---|---|---|
| A1 | IFN-specific state change in gut epithelium (peer-relative) + mean test by state | 2d, 2e | [done, §3.2] |
| A1b | Paired uninflamed → inflamed within patient (GCA Martin, Kong, Parikh) | the "flare" sentence | [done, mean; coupling not feasible] |
| A2 | Fibroblast cross-dataset scatter, module test, reliability | 2b | [done: module bar not met, §3.1] |
| A3 | Other organs' epithelium | 2f | [done with HTEC + keratinocytes, §3.3] |
| A4 | +72 ISRE across species | 3e | [done: primate-wide, dropped] |
| A5 | Gut type I bridge (Triana 2021 ileal organoids + astrovirus) | links Figure 2's gut to Figure 3 | [done: no bulk rise; response mostly type III] |
| A6 | Interferome lookup for ANTXR2 | independent corroboration of 3c/3e | **dropped** (user, 2026-11-29): site unreachable on two tries; not needed |
| A7 | Second human type I vs γ stimulation | 3c | [done: keratinocytes, §3.3] |
| A8 | IFN vs growth axis | separates the IFN rise from the growth axis | [done: independent, §3.2] |
| A9 | Bracq-specific tests (one-sample, matched-gene, within-donor, robustness, fetal) | panel 2g | [done: no specific link; 2g dropped, §3.4] |
| A10 | Second airway IFN-β experiment (Bejjani 2026): means by cell type, r9 accessibility | 3a, 3d, mechanism | [done, §4] |
| A11 | Mechanism, last try: locus-wide element scan; non-STAT interferon factors | mechanism (Extended Data) | [done: both negative, §4; search closed, D10] |
| A12 | Re-alignment beyond GCA small intestine (public reads, exon-only in use): other GCA organs for 1b / D4 (~121 libraries, ~5 TB raw, ~6–8 days on the same queue); dermal atlas (21 studies, mixed chemistries incl. MARS-seq and Seq-Well; several TB plus per-chemistry setup) | 1b, D4, 2b | [owed: user decision before any download]. Parikh 2019 and HTEC dropped from A12 (user, 2026-11-29): exon-only by decision |
| — | *Optional:* Tabula Sapiens fibroblasts as a third fibroblast dataset | 2b | [to do] |
| — | Figure panels: 2a schematic, 2c, 2d, 2e paired, 2f; Figure 3 assembly | figures | [to do] |

**Wet-lab work is not planned for submission (user, 2026-11-29).** It goes in
the Discussion as future work: human vs mouse (and macaque) fibroblasts ±
IFN-β, r9 CRISPRi, STAT1/2 CUT&RUN, and a functional readout (collagen VI
uptake ± IFN-β). The paper's claims must stand on the public data alone, so
mechanism wording stays at "candidate" and "open".

---

## 6. Decisions

Decided 2026-11-28:

- **D1. Tests for state contrasts.**
  - Any contrast that involves healthy tissue (healthy / uninflamed /
    inflamed trend; healthy vs inflamed) bootstraps donors.
  - Uninflamed vs inflamed is a within-donor comparison (cells resampled
    within donor), which needs paired biopsies.
  - Consequences: the healthy → inflamed IFN rise holds in three epithelial
    populations (§3.2); IBDverse ileum has no paired donors, so its
    uninflamed vs inflamed tests leave the main line; the paired test moves to
    GCA (A1b).
- **D2. Growth axis:** kept in view for its bearing on Bracq's stem-cell
  theory. Tested (A8, A9): a real, replicated property of crypt ANTXR2,
  independent of IFN, not a bridge to Bracq. 2g dropped from the main figure.
- **D3. TF regulons:** both scatter versions drawn (§3.1). Non-TF in the main
  figure, TF version in Extended Data.
- **D4. Figure 1 → 2 hinge:** intended. Checked 2026-11-28: the gut's
  middling COL6/ANTXR2 holds within single datasets.
  - Gut Cell Atlas: gingiva 2.6× the median organ (1 of 6); large intestine
    1.00× (3 of 6); small intestine 1.00× (4 of 6); salivary gland last
    (0.67×). Same scale as 1b: small intestine and one gingiva donor from
    re-aligned reads, the rest converted (`fig1b_collagen.py --within` ->
    `fig1/tables/1b_within_atlas.csv`; 2026-11-29 audit, replacing an
    all-released version that put small intestine last at 0.91×).
  - Tabula Sapiens: skin 2.5×; small intestine 0.94× (11 of 17); large
    intestine 0.58× (last of 17).
  - Wording caveat: the ratio's link to HFS rests on two tissues (skin,
    gingiva). The hinge is motivation for looking at programs, not evidence;
    word it as an observation.

Decided 2026-11-29:

- **D5. Resampling for one-sample tests:** donor bootstrap governs, because
  the claim is about people; cells within donor strata are reported as
  supporting. In the A9 tests both gave the same conclusions.
- **D6. Re-aligned data only** (see the data rule at the top).
- **D7. Figure 3 is means only;** coupling stays in Figure 2.
- **D8. Great-ape r9 site:** out unless great-ape data exist and support it.
- **D9. Public data only for submission.** No wet-lab experiments; the
  Interferome lookup is dropped. Mechanism stays a candidate in the text.
- **D12. Three main figures (user, 2026-11-30; replaces D11).** The four-figure
  trial's epithelium figure was weak: it mixed level and coupling, and the
  level rise is not shown to be interferon-driven. Split by readout, which is
  the 11-29 rule (coupling in Figure 2, means in the stimulation figure):
  - Figure 2, what ANTXR2 co-varies with (7.0 × 8.1 in): 2a screen diagram,
    2b IBDverse × GCA scatter, 2c gene-gene heatmap (10 IFN-α / 7 collagen /
    10 coagulation genes; b and c swapped, user 2026-11-30: global before
    specific), 2d gut epithelial IFN coupling per donor by state, 2e airway
    HTEC coupling by stimulus. Message: interferon coupling
    is present in fibroblasts in every state and appears in epithelium when
    interferon is present.
  - Figure 3, what raises ANTXR2's level (means; 7.0 × 9.05 in): 3a study-design
    illustration (disease state in vivo, interferon added in vitro; lanes
    end in their panels; user 2026-12-01), 3b per donor by state, 3c same
    patient (in vivo); 3d cultured cells by cell type then interferon, levels
    per donor (fibroblasts; airway ciliated by interferon; airway ciliated vs
    secretory; keratinocytes); 3e blood cells of one pool (Kang, six cell types,
    control vs IFN-β levels); 3f human-only (Hagai per donor; Shaw per species).
    `fig3a_setup.py`, `fig3_means.py`, `fig3_stim.py`; captions
    `story/fig3_captions.md`. Order: physiologic state before exogenous
    interferon (observation, then the test of sufficiency; continuous with
    2d; stimulation first would invite reading the in vivo rise as
    interferon-driven, which the data do not show).
  - Extended Data: type I vs IFN-γ association (`figED_typeI`), fibroblast IFN
    in every state (`fig2c_fib_ifn`), skin scatter, matched-gene count.
  - Every panel that shows a change is box + strip, one point per donor or
    patient (user 2026-11-30; dataviz skill; state ramp validated as an
    ordinal palette).
- **D11 (superseded by D12). Four figures, on trial (user, 2026-11-29: "try the 4 Figure idea for
  now").** Figure 2 = fibroblasts (2a screen + UMAP; 2b gene-gene heatmap,
  illustrative: ANTXR2's row above 10 IFN-α response, 7 collagen and 10
  coagulation genes; 2c IBDverse × GCA scatter. User 2026-11-30: the state
  panel adds nothing beyond the scatter and goes to Extended Data with the
  skin scatter); Figure 3 = gut and airway epithelium (level
  with inflammation, interferon coupling and the type I association, airway
  HTEC); Figure 4 = stimulation (the §4 panels, renumbered). Panel scripts keep
  their `fig2*` names for now; `scripts/fig_assemble.py` stacks each figure.
- **D10. Mechanism goes to Extended Data, and the search is closed** (user,
  2026-11-29). r9 fails in ciliated cells, the locus scan finds no shared
  element, and no non-STAT interferon factor fits both lineages. A
  cell-type-specific chromatin explanation is possible but too generic to be
  a finding. Extended Data: r9 in blood scATAC and in airway, the locus scan,
  the factor test and the accessibility-trend check (+14.6 kb fits airway
  only). Main text: one Discussion sentence.

---

## 7. Wording guardrails (standing)

- **Raw ρ is not centred on 0.** Random genes correlate +0.06 to +0.18 with
  random positively weighted programs (a long-gene vs mito / ribo axis;
  `bracq_tests.py null`), and long genes ride it hardest (in IBDverse, which
  counts introns). Specificity claims need the matched-gene register, a
  within-cell rank, or a stratified check.
- **Name the register.** Raw ρ ("does ANTXR2 move with the program") vs
  matched-gene excess / percentile ("more than a typical gene of its
  length"). A negative excess with a positive ρ is not negative coupling.
- **Say the qualifiers.** Weak, type I, cell-type-dependent; human-only in
  fibroblasts.
- **Not stromal-specific.** Fibroblasts are chosen for the collagen biology.
- **Scope:** epithelium and fibroblasts for co-expression; lymphocytes not
  analysed there (they appear in Figure 3 as stimulation means only).
- **Counting mode.** Compare absolute levels and ratios within a counting
  class only; IBDverse, Tabula Sapiens and the re-aligned GCA count introns,
  the released GCA, the dermal atlas and both airway experiments do not.
- **Re-alignment is a method.** Don't present released-vs-re-aligned
  comparisons as findings.
- **LGR5hi stem is the exception** for IFN coupling and the inflammatory mean
  rise; show it rather than average over it.
- **Within-cell coupling cannot name the upstream cytokine** (HTEC positive
  control); cytokine identity comes from stimulation and between-sample means.
- **Mechanism:** r9 explains the blood pattern only. Don't call it the
  mechanism of cell-type dependence. Main text says the basis of cell-type
  dependence is open and points to Extended Data.

---

## 8. What changed from the 2026-11-23 story

- Figure 2 now opens in fibroblasts with cross-dataset consistency, then
  moves to epithelium. Before, it opened with the crypt-to-villus gradient and
  the growth axis.
- The epithelial IFN claim is narrowed from "rises with inflammation in every
  population, above matched genes" to the state-change and mean-level
  statements in 3.2.
- Dropped from the main line: Wnt / Bracq H1 (failed), partner availability,
  MRC2 absence in gut epithelium, the collagen within-subtype null (Extended
  Data candidate).
- 2026-11-28 (D1–D4): donor bootstrap for contrasts involving healthy
  tissue, which widens the healthy → inflamed result to three populations;
  the flare step needs paired GCA biopsies. First fibroblast scatter drawn.
- 2026-11-29, morning: module bar not met (IFN module 2nd / 3rd of 18); IFN
  results survive composition-axis stratification; peer-relative epithelial
  rise holds; airway epithelium (HTEC) added as the other-organ arm;
  keratinocytes: γ lowers, α does not raise; the +72 ISRE is dropped; organoid
  astrovirus bridge negative at the bulk level. Figure 3 is means only; Kang
  2018 PBMCs added (cell-type-dependent induction). Mechanism search: r9.
- 2026-11-29, afternoon:
  - Every GCA analysis now uses the re-aligned reads (D6). The fibroblast
    scatter drops its released-data panel; the §3.1 shared hits are restated
    on re-aligned GCA (six programs ≥ 90th in both: four IFN / IL-27, plus
    IL-10 and complement; before, "all six IFN-type" came from released
    counts).
  - A8 / A9 written in: the IFN rise is independent of the growth axis; no
    specific Bracq link in stem or fetal epithelium; 2g dropped. Growth axis
    replicated in re-aligned GCA TA cells.
  - Mean by state tested at the donor level: up in 5 of 7 ileal populations
    with inflammation; LGR5hi and prog crypt OLFM4hi unchanged.
  - Second airway IFN-β experiment (Bejjani 2026): ciliated rise replicates;
    basal cells disagree with HTEC, so they leave the tally as non-responders;
    r9 is closed in ciliated cells, so r9 explains blood only.
  - D5 decided (donor bootstrap governs). Interferome dropped; wet-lab work
    moved to future work, not planned for submission (D9).
  - Stale lines fixed: the claim no longer cites a human-specific promoter
    ISRE; Shaw is 10 species, not 11.
- 2026-11-29, evening: locus-wide scan (no element fits blood and airway)
  and non-STAT interferon factor test (none fits; RELA passes on mRNA but
  fails donor robustness and NF-κB activity). Mechanism moved to Extended
  Data, search closed (D10); the claim and abstract no longer lead with r9.
  Accessibility-only check of non-STAT-bound elements: nothing fits both
  lineages beyond ties; +14.6 kb fits airway only.
- 2026-11-29, counting-mode audit:
  - Re-alignment scope stated exactly: GCA small intestine only (122
    libraries) plus one gingiva test library.
  - D4 recomputed on the 1b scale; small intestine is now 4 of 6 at 1.00×,
    not last.
  - The gingiva test library now replaces its released counts in 1b (gingiva
    60.2 → 60.9, still 3.7×).
  - Released rows removed from outputs that sat beside re-aligned ones: the
    within-cell rank table and the A1b Martin check. A1b numbers unchanged.
  - Parikh 2019 corrected: its raw reads are public.
  - Fibroblast factor library counts corrected to 46 / 3 / 15.
  - Figure 3 exon-only ratios accepted, with reasons.
  - Remaining re-alignment listed as A12. Parikh 2019 (A1b) and HTEC (2f)
    marked as exon-only exceptions (user).
- 2026-11-30, Figure 2: the state panel (old 2c) and the skin scatter go to
  Extended Data (user: the state split adds nothing beyond 2b). New 2c, an
  illustration: gene-gene heatmap in IBDverse fibroblasts, three states
  pooled, four alternating programs (IFN-α +, collagens −, IL-6/JAK/STAT3 +,
  cholesterol −), 7 genes each by item-rest ρ, ANTXR2's row as a strip above.
  ANTXR2 × block medians +0.14, +0.01, +0.21, −0.07. Complement was tried as
  the second positive and reads weakly gene by gene (+0.05). Healthy alone is
  too noisy at gene level (867 cells).
- 2026-11-30, 2c revised (user: the four blocks read as two programs split
  apart). Programs now chosen for separate blocks, from program genes only
  (`fig2c_heatmap_search.py`): IFN-α response, collagens, coagulation.
  Coagulation genes are independent of the IFN genes (+0.02) and track ANTXR2
  (+0.12). No second negative separates from collagens: every program where
  ANTXR2 sits low co-varies with the collagen genes (+0.09 to +0.28), one
  matrix axis in these fibroblasts.
- 2026-12-01, old 3e (cell types, fold change) folded into 3d as a second row
  (user: "fit it into 3d in a reasonable way... a 2 row panel"): Kang's six
  blood cell types as control vs IFN-β levels (donors with ≥ 20 cells both
  sides: CD14+ 8/8, DC 5/5, FCGR3A+ 5/8, B 1/8, CD4 T 2/8, CD8 T 2/7), airway
  secretory beside ciliated in row 1. MX1 not drawn (user: that immune cells
  respond to interferon is obvious; caption only). Then lettered as its own
  panel again (user: "turn label back into 3e"): 3d cultured cells, 3e blood,
  3f species.
- 2026-12-01, pastel palette for Figure 3 (user: "let's try a pastel theme
  overall"): mid-tone marks with pastel fills, colour by meaning (states teal
  ramp; control grey; type I coral; IFN-γ blue; IFN-λ mustard; ANTXR2 violet),
  defined once in `fig2b_landscape.py` (P_*), checked with
  `scripts/validate_palette.py` (a Python port of the dataviz validator).
  Figures 1-2 not yet switched. 3d now shows levels per donor (control and
  interferon, own unit per experiment), not fold changes (user).
- 2026-12-01, Figure 3: weak and type I panels merged into 3d, by cell type
  then interferon, MX1 comparison removed (user); 3a's read-out sketch
  dropped, lanes end in the panels they feed (b, c; d-f). CD14+ monocytes and
  Bejjani ciliated cells appear in both 3d and 3e, human fibroblasts in 3d and
  3f.
- 2026-12-01, 3a redrawn as an illustration (user: "not really the kind of
  diagram I had in mind"; more graphics for stimulation and disease, drop the
  right half): donors -> ileal biopsies (healthy, uninflamed, inflamed with
  blunted villi and interferon-high cells) and cultured cells -> control dish
  vs dish under a lightning bolt (IFN types), both into the same read-out
  (ANTXR2 per donor, condition vs reference). Style after published
  study-design panels (Martin 2019, IBDverse, Kang 2018, Hagai 2018).
- 2026-12-01, Figure 3a is a set-up diagram (user: the shift from Figure 2's
  within-condition co-variation to differences across state / stimulus was
  not obvious): conditions, one value per donor, between- vs within-donor
  comparison, which panel asks what. The data panels move to 3b-3g and are
  2.3 in tall (figure 7.0 × 8.85 in). Order kept: physiologic state first.
- 2026-11-30, Figure 3 drafted (D12 layout): the §4 panels drawn as box +
  strip (`fig3_stim.py`). Old 3a (weak) and 3b (scale) are one panel, 3c:
  ANTXR2 and MX1 log2 fold change in the same donors of three experiments
  (fibroblasts +0.53 vs +8.9; CD14+ monocytes +0.71 vs +5.8; airway ciliated
  +1.1 vs +4.3). HTEC timepoints are not independent (2 donors), so 3d draws
  no test.
- 2026-11-30, three main figures (D12): the epithelium figure is split by
  readout. Coupling (per-donor box + strip, 2d; HTEC box + strip, 2e) joins
  Figure 2; the level panels (box + strip) open the stimulation figure, now
  Figure 3; type I vs γ to Extended Data. Per-donor coupling
  (`donor_ifn_coupling.py`) reproduces the test's pattern: median excess
  healthy → uninflamed → inflamed, prog/prec OLFM4lo +0.05 / +0.07 / +0.14,
  stem MKI67 −0.01 / +0.07 / +0.15, top villus +0.04 / +0.12 / +0.14;
  LGR5hi −0.03 / −0.03 / −0.06. Fibroblasts cannot be shown per donor (7-10
  donors with ≥ 30 cells, about 45 cells each, healthy estimates above 1);
  their pooled excess is +0.21 to +0.31 in every state, but the inflamed SE is
  0.10-0.15, so say "no detectable change", not "constant".
- 2026-11-30, 2d significance (user): the plotted quantity (excess averaged
  over the IFN programs) tested by donor bootstrap of the pooled estimate,
  draws kept from one three-state memento run per population. Inflamed vs
  healthy: stem MKI67 +0.25 (q 0.026), prog/prec OLFM4lo +0.15 (q 0.008), top
  villus +0.08 (q 0.026); LGR5hi and prog crypt OLFM4hi n.s. Uninflamed vs
  healthy: none. Brackets drawn only where significant.
- 2026-11-30, 2d test (user: "why not just do grouped test 0, 1, 2"): one
  trend test per population (healthy 0, uninflamed 1, inflamed 2;
  precision-weighted slope, as in the three-state run, which computed trend
  alongside the pairwise contrasts from the start), on the plotted quantity.
  Same three populations: stem MKI67 q 0.011, prog/prec OLFM4lo q 0.003, top
  villus q 0.011; LGR5hi 0.26, OLFM4hi 0.60. 2d shows the trend; inflamed vs
  healthy (D1) stays in the caption. Caveat for the text: the score treats
  uninflamed CD mucosa as halfway, and IBDverse uninflamed and inflamed are
  different patients.
- 2026-11-30, Figure 2 order (user): the heatmap becomes 2b (10 IFN-α / 7
  collagen / 10 coagulation genes; collagens stop at 7 because the 8th-10th
  are sparse and dilute the block), the IBDverse × GCA scatter becomes 2c.
- 2026-11-30, 2b and 2c swapped (user: "fits the global before specific
  narrative better"; first said c and d, meant b and c): the IBDverse × GCA
  scatter (every program, two datasets) is 2b, the gene-gene heatmap 2c.
  Scripts and tables renamed to match (`fig2c_heatmap.py`,
  `fig2c_heatmap_search.py`, `tables/2c_heatmap_*`). Figure 2 stays 7.0 ×
  8.1 in. Changelog entries above that call the heatmap 2b or the scatter 2c
  predate this.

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
   interferon coupling and mean expression are higher in inflamed Crohn's
   than in healthy ileum in progenitor, proliferating-stem and villus
   enterocytes, independent of growth state; within the same patient,
   epithelial ANTXR2 is ~1.5× higher in inflamed mucosa. Airway epithelium
   shows the same coupling under type I IFN in vitro.
5. Stimulation shows type I IFN raises ANTXR2 modestly (~1.5–2× vs MX1
   ~950×) and cell-type-dependently: in fibroblasts, ciliated airway cells,
   classical monocytes and dendritic cells, not in lymphocytes, non-classical
   monocytes or airway secretory cells. In fibroblasts the induction is
   human-only among 10 species, despite a conserved protein.
6. What sets which cells respond is open: no regulatory element or non-STAT
   interferon factor in public data fits responders across blood and airway.
7. A regulatory input to human CMG2 that mouse models cannot report on.
