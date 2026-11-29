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

**The Figure 1 → 2 hinge, in numbers (1b).** On COL6/ANTXR2, gingiva is 4.2×
the median organ (69) and skin 2.5× (41), ranks 1 and 2 of 19. The two
HFS-involved intestinal sites sit at the median: large intestine 15.8 (rank
12, 0.95×), small intestine 15.5 (rank 14, 0.93×). That is the precise sense
in which gut is "unrevealing": the ratio that fits skin and gingiva says
nothing about the gut, so we asked what else ANTXR2 co-varies with there. It
holds within single datasets too (D4).

Wording guardrails:
- Fibroblasts are studied *because of* the collagen biology. Not because
  ANTXR2 is stroma-specific: it isn't, and compartment rankings flip with
  counting mode.
- Panel 1b claims consistency with known HFS biology, not collagen
  biology. No composite vulnerability score.

Pending: **[partial]** 1b converts exon-only GCA values with measured factors.
Re-run on GCA's own intron-inclusive counts when the re-alignment finishes
(122 libraries done; the queue was still running on 2026-11-28).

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
| no TF regulons | IBDverse × skin | 113 | 0.26 | none | 1, 5, 8, 9, 17 of 113 |
| with TF regulons | IBDverse × GCA | 558 | 0.10 | 6 (all IFN-type) | 1, 2, 3, 5, 14, 21, 43, 56 of 558 |
| with TF regulons | IBDverse × skin | 561 | −0.04 | 1 (PRDM2) | 3, 13, 19, 25, 46, 72, 82, 92 of 561 |

Reading: the non-TF version makes the point more cleanly. In skin, no
program reaches the 90th percentile in both, yet hallmark IFN-α response is
the top program of 113 by its lower percentile. The IFN regulons (IRF1,
IRF2, STAT1) sit at 55–57 in skin, and the 440 extra regulons mostly add
noise. Recommendation: non-TF version in the main figure, TF version in
Extended Data.

Analysis still needed before this panel can carry the claim:
1. **Selection-aware statistic.** Programs are redundant: the six shared hits
   are largely one IFN axis. So collapse programs into modules first (by
   gene overlap or score correlation). Rank modules by min(pct_A, pct_B), and
   report where the IFN module ranks in each dataset pair. Pre-register the
   bar before looking, e.g. "IFN module in the top 3 of N modules in both
   pairs".
2. **Same counting mode.** IBDverse counts introns; GCA and skin do not. Re-run
   GCA on the re-aligned intron-inclusive counts (queue nearly done). Skin has
   no re-alignment planned: state it.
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
| **IFN coupling, uninflamed vs inflamed** | must be a within-donor comparison (D1). **Not possible in IBDverse ileum:** one sample per donor; 0 of 66 inflamed / 52 uninflamed CD donors contribute both. The between-patient tests run earlier (nothing passes) are dropped from the main line | paired, cells within donor (to do in GCA, A1b) | [to do] |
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

The defensible sentence today: *ANTXR2's coupling to interferon programs is
higher in inflamed Crohn's ileum than in healthy ileum in progenitor,
proliferating-stem and villus enterocytes, and its expression tracks type I
interferon activity across samples.* "Flares" waits for the paired test
(A1b).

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

### 3.3 Epithelium in other organs [to do: not started]

The story needs this to say "epithelium", not "gut epithelium". Nothing has
been run. Proposal:
- **Pick datasets by interferon state, not just by inflammation.** The most
  informative design pairs a type I IFN-high condition with an inflamed but
  IFN-low one in the same tissue. That separates "tracks interferon" from
  "tracks inflammation".
  - Skin keratinocytes: cutaneous lupus (type I-driven) vs psoriasis or
    atopic dermatitis (IL-17 / type 2) vs healthy.
  - Airway ciliated and secretory cells: viral infection such as COVID-19
    nasal or bronchial samples (type I/III-high). This matches the HTEC cell
    type in Figure 3.
  - Kidney tubular epithelium in lupus nephritis, or salivary gland
    epithelium in Sjögren's, if epithelial cell numbers allow.

  Accessions are to be identified. Check each atlas's counting mode on
  intake (rule: compare within a counting class only).
- **Readouts identical to gut**, fixed before reading any data: ANTXR2 mean
  vs type I and γ set scores across samples (donor-clustered), and ANTXR2-IFN
  coupling by state with both tests.
- This is a replication of a named result, so pre-register the prediction,
  the populations and the threshold in this file before opening the data.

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
  PROGENy WNT coupling in LGR5hi falls with inflammation (ρ 0.47 → 0.38 →
  0.32; 78th → 18th percentile), untested.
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

### Figure 2 layout (proposal)

| Panel | Content | Status |
|---|---|---|
| 2a | Gut dataset (IBDverse UMAP; was 1c) + screen schematic: programs, 200 span-matched genes, two registers | [have] UMAP; schematic [to do] |
| 2b | Fibroblast cross-dataset scatter, IFN top-right (non-TF version) | [partial]: draft drawn; A2 items 1–3 owed |
| 2c | Fibroblast IFN level: ρ vs matched genes, rank among programs, three states | [have] numbers; panel [to do] |
| 2d | Gut epithelium: ANTXR2 mean vs type I score across samples; mean by state (from 1d) | [have] / test [to do] |
| 2e | Gut epithelium: IFN coupling healthy → inflamed by population (donor bootstrap; `fig2b_simple` or an IFN-only cut of it); paired uninflamed → inflamed when A1b lands | [have] healthy → inflamed; paired [to do] |
| 2f | Other organs' epithelium | [to do] (A3) |
| 2g? | Crypt context for Bracq: ANTXR2 low in growth states, tracking Wnt output in LGR5hi stem cells (§3.4) | candidate; your call after A8/A9 |

Extended Data candidates: the 118-program landscape and its goblet/myeloid
supplement (S2); contamination controls; the ECM-role control genes;
per-dataset reliability.

---

## 4. Figure 3: a weak, type I, human-specific interferon-stimulated gene

Largely done (PC § "Stimulated airway epithelium" through "Promoter"). Scripts:
`program_htec_ifn.py`, `program_ifn_type_split.py`, `program_organoid_ifng.py`.

| Panel | Content | Status |
|---|---|---|
| 3a | **ISG, weak.** HTEC ciliated cells: ANTXR2 mean α 1.2–2.2×, β 1.25–1.5× at every time point. Hagai dermal fibroblasts, paired bulk, IFN-β 8 h: human +0.53 log2, 6 of 6 donors | [have] |
| 3b | **Scale.** ANTXR2 against MX1 / IFIT1 / RSAD2 in the same experiments (Shaw: +1.13 vs MX1 +9.89; Hagai: +0.53 vs ISGs 5–9) | [have] |
| 3c | **Type I-specific.** HTEC: α/β induce and couple (8 of 8 IFN programs q < 0.05), γ and λ ≈ 1 (basal cells go down under γ). Mouse colon organoids + IFN-γ: no induction. Hagai dermal fibroblasts, IFN-β 6 h: coupling 7 of 8. Between-sample means name the cytokine where within-cell coupling cannot (methods point) | [have]; rests partly on 2 HTEC donors |
| 3d | **Human-specific.** Shaw 2017, 10 species, type I IFN: human +1.13 (FDR 5e-18), no other species up; ANTXR2 present and expressed in all 10. Hagai bulk: rhesus −0.11, mouse −0.19, rat +0.08. Protein conserved (dN/dS 0.18–0.26, 86–91% identity): conserved sequence, unconserved regulation | [have] |
| 3e | **Candidate mechanism.** Human promoter carries a canonical ISRE at +72 (`AGTTTCTTTTTCT`) plus a core match at −179; mouse has none in the window. ChIP-Atlas STAT1 / IRF occupancy at GAPDH level, consistent with a weak responder | [partial]: see A4 |

**What "human-specific motif" needs before it can be said** (A4). The motif
claim was made from human vs mouse only. Induction is absent in rhesus
(Hagai) and in 9 non-primate species (Shaw). If rhesus carries the same +72
ISRE, the motif does not explain the species pattern.

The test: align the orthologous promoter windows for every species with an
induction measurement (human, chimp if available, rhesus, mouse, rat, cow,
sheep, pig, horse, dog, both bats, chicken). Score the ISRE at the
+72-aligned position, and tabulate motif against induction. Also widen the
window and check alternative TSSs, since the same scan misses MX1's known
ISREs.

---

## 5. Analyses owed, ranked by what they unlock

| # | Analysis | Unlocks | Cost | Inputs |
|---|---|---|---|---|
| A1 | **IFN-specific state change in gut epithelium.** Per population, IFN Δρ (healthy → inflamed) minus the median Δρ of all active programs, with the same donor-bootstrap draws (the adapter must keep its draws). Plus a donor-bootstrap test of ANTXR2's mean, inflamed vs healthy, by population | 2e; "more than a general rise" | low: data on disk | `landscape_ref/test_memento/*anova3*`, `fig1/cells/ibdverse.parquet` |
| A1b | **Paired uninflamed → inflamed** within donor (D1): GCA Martin 2019 (CD ileum, 11 donors; re-aligned counts), Kong 2023 (CD ileum, 6), Parikh 2019 (UC colon, 3). Mean per population first; coupling if detection allows | the "flare" sentence | medium | `fig1/cells/gca_extended.parquet`, re-aligned Martin libraries |
| A2 | **Fibroblast cross-dataset scatter**: draft done. Still owed: module-level, selection-aware ranking; GCA on re-aligned counts; reliability alongside | 2b; the "consistent across datasets" sentence | medium: GCA re-run after the queue | `landscape_ref`, `landscape_gca_ref`, `landscape_skin_ref` |
| A3 | **Other organs' epithelium**: dataset search (IFN-high vs IFN-low inflammation), pre-registration, extraction, both readouts | 2f; "epithelium" rather than "gut epithelium" | high: new data | to identify |
| A4 | **Promoter ISRE across species** vs induction | 3e; "human-specific motif" | low–medium | Ensembl / UCSC orthologous sequence |
| A5 | **Gut type I bridge**: GSE171620 (Triana 2021, human ileal organoids, astrovirus mock / 4 h / 16 h, endogenous IFN response) | links Figure 2's gut to Figure 3's stimulation | low–medium | GEO |
| A6 | **Interferome lookup** for ANTXR2 (type I / II / III; human vs mouse) | independent corroboration of 3c/3d | very low | interferome.org |
| A7 | A second human type I vs γ stimulation dataset | 3c no longer rests on 2 HTEC donors | medium | to identify |
| A8 | IFN vs growth axis: partial coupling (IFN given a growth score) in inflamed progenitors (§3.4) | separates the IFN rise from the growth axis | low | memento adapter |
| A9 | Bracq-specific: (a) stem-cell Wnt-output coupling formally, LGR5hi vs stem MKI67 within donors; (b) ANTXR2 where the fetal-like program is active (GCA fetal epithelium first) | panel 2g | low–medium | `landscape_ref`; GCA fetal epithelium |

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

---

## 7. Wording guardrails (standing)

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

## 9. Suggested abstract shape

1. CMG2/ANTXR2 is a collagen VI receptor and Wnt co-receptor; its loss causes
   HFS; its mechanistic biology is almost entirely mouse-derived.
2. ANTXR2 is broadly expressed. In fibroblasts, the collagen-producing cells
   implicated in HFS, its receptor/substrate ratio fits skin and gingiva but
   not the HFS-involved gut.
3. A program co-expression screen finds interferon, alone, at the top of
   ANTXR2's fibroblast profile across independent datasets.
4. In gut epithelium ANTXR2 tracks type I interferon activity, and its
   interferon coupling is higher in inflamed Crohn's than in healthy ileum
   in progenitor, proliferating-stem and villus enterocytes. Within-patient
   flare comparison and other organs pending.
5. Stimulation shows ANTXR2 is a weak type I ISG (~2× vs MX1 ~950×), induced
   in human cells but in none of 11 other species, despite a conserved protein.
6. A human ISRE nominates a mechanism (pending the cross-species check).
7. A regulatory input to human CMG2 that mouse models cannot report on.
