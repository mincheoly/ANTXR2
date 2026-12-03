# ANTXR2: the paper story

**Current as of 2026-12-02.** This file is the current story only: the claim,
what each figure and panel shows, and the wording rules. Edit it in place when
the story changes; record what changed in `notes/LOG.md`.

| Looking for | Where |
|---|---|
| What is still open (analyses, figure choices, wording) | `story/OPEN.md` |
| Decisions in force, with dates and reasons | `story/DECISIONS.md` |
| Panel titles, captions and method notes | `story/fig1_captions.md`, `fig2_captions.md`, `fig3_captions.md` |
| The evidence and robustness checks behind each claim | `notes/evidence/` |
| What changed, and when | `notes/LOG.md` |
| Superseded plans, caption drafts, earlier phases | `notes/history/` |

Status tags: **[have]** done and holds up · **[partial]** done, but the claim
needs narrowing or a check · **[to do]** not done.

**Data rule (D6).** Intron-inclusive counts wherever they exist: IBDverse,
Tabula Sapiens, and the Gut Cell Atlas (GCA) small intestine re-aligned from
raw reads (122 libraries, plus one gingiva library). Exon-only counts are used
in three cases only:
- no public reads: Kong 2023 and the two unpublished GCA sets;
- public reads not yet re-aligned, which is owed (A12): the other GCA organs
  in 1b and the dermal fibroblast atlas;
- exceptions by decision: the Figure 3 stimulation ratios, Parikh 2019 in 3c
  and the HTEC coupling in 2e.

Re-alignment is a method, not a result. Audit:
`notes/evidence/counting_mode_audit.md`; validation:
`notes/evidence/realign_results.md`.

---

## The claim

> ANTXR2/CMG2, the gene lost in hyaline fibromatosis syndrome (HFS), is
> expressed almost everywhere. In fibroblasts, the cells HFS's collagen
> pathology was attributed to, the programs ANTXR2 co-varies with point
> not to collagen but to interferon, consistently across gut datasets. In gut
> epithelium, ANTXR2 tracks interferon tone and inflammation. Exogenous
> stimulation is consistent with this co-expression with interferon programs:
> ANTXR2 is a **weak**, **ISGF3 / type I-leaning**, **cell-type-dependent**
> interferon-stimulated gene, and in fibroblasts the induction is
> **human-only**. What sets which cells respond is open: a
> STAT1/STAT2-bound intronic element matches the blood responders but not the
> airway ones, and no non-STAT interferon factor fits both (Extended Data).

The qualifiers are measurements, not hedges, and belong in the abstract.
"Weak": in the same Shaw experiment that puts ANTXR2 at +1.13 log2, MX1 is at
+9.89. "ISGF3 / type I-leaning", not "type I-specific" (D18): raised by IFN-α
and -β; in epithelium, not by IFN-γ, including where IFN-γ induced canonical
ISGs as strongly as type I did (keratinocytes; every IFN-γ system here is
epithelial, D19); IFN-λ, which also signals through ISGF3,
induced the ISGF3 targets less than type I and did not raise ANTXR2
detectably, so type I itself vs a strong ISGF3 response is not separated (S3). "Human-only" is measured in fibroblasts and is
stated for them.

## The arc

1. **Figure 1: where ANTXR2 is.** Ubiquitous at varying levels. Fibroblasts
   get the close look because they make the collagen HFS was attributed to.
   Their COL6/ANTXR2 ratio singles out gingiva and skin, but not the gut,
   although the gut is HFS-involved.
2. **Figure 2: what ANTXR2 co-varies with, within a condition.** A program
   screen in fibroblasts finds interferon as the hit shared across gut
   datasets; gene by gene, ANTXR2 tracks interferon and coagulation genes, not
   collagens. In gut epithelium the interferon coupling rises with
   inflammation; in airway epithelium it appears under type I interferon.
   Message: interferon coupling is present in fibroblasts in every state and
   appears in epithelium when interferon is present.
3. **Figure 3: what raises ANTXR2's level, between conditions.** In vivo, the
   level is higher in inflamed gut epithelium, across donors and within the
   same patient. In vitro, interferon raises it weakly, leaning on ISGF3 / type I, in
   some cell types and not others, and in fibroblasts only in human:
   consistent with the co-expression with interferon programs in Figure 2.
   Physiologic state comes first: it continues 2d, and stimulation first
   would invite reading the in vivo rise as interferon-driven, which the data
   do not show.
4. **Extended Data: why some cells respond.** Open; no element or factor fits
   both blood and airway.

The inferential order matters and should be stated in the paper: **an
observational screen nominated interferon, which licensed the stimulation
data.** IFN was a screening result, not a prior hypothesis, so the screen gets
no planned-contrast exemption: its IFN claims need selection-aware evidence
(rank among all programs, consistency across datasets).

Write it in that order: screen → hit → independent test. Co-expression is the
funnel, not the claim; the claims about level rest on the stimulation data.
- **The screen is over programs, not genes.** ANTXR2 was fixed in advance (the
  HFS gene), so "why ANTXR2" needs no answer. Its yield does, stated plainly:
  of 113 non-TF programs, 6 reach the 90th matched-gene percentile in both gut
  datasets, 3 of them interferon programs (the other 3 IL-27, IL-10,
  complement); the IFN set ranks 1, 2, 4, 7 and 9 by the lower of the two.
- **Known biology recovered: 2c.** The canonical ISGs correlate with each
  other (within-block median +0.32), as do the collagens (+0.36) and the
  coagulation genes (+0.28); ANTXR2's row joins the ISG and coagulation
  blocks, not the collagens. That is the screen's positive control; no
  separate positive-control screen is run (A13 closed).
- **Methods, not caveats.** The matched-gene design, the contamination checks,
  the anchor-number sensitivity and the reliability estimates are methods
  (Extended Data). The main text states each result in its register and does
  not hedge it. The selection-aware bar that skin did not meet is a result, and
  stays in the text.

---

## Figure 1: expression is broad; fibroblasts, because of collagen

Scripts `scripts/fig1_*.py`; panels `/data/antxr2/fig1/panels/`; assembled by
`fig1_assemble.py` (rows 1a, 1b); captions `story/fig1_captions.md`. The gut
dataset and the crypt-to-surface level are shown where they are used: the
IBDverse UMAP is step 1 of 2a, and ANTXR2 by ileal absorptive population is
3b (healthy alongside CD uninflamed and inflamed).

| Panel | Shows | Status |
|---|---|---|
| 1a | Body pictogram + Tabula Sapiens tissue × cell-group dot plot (28 tissues × 6 groups, 10x 3′ v3, donor-equal weight). ANTXR2 in every tissue and group; within-group range 5–12× (stromal, endothelial, myeloid, lymphoid), 14× neural, 125× epithelial. Detected in 140 of 153 TS cell types. | [have] |
| 1b | Fibroblast ANTXR2 and COL6/ANTXR2 by organ (20 organs, intron-inclusive scale; skeletal muscle not highlighted, D15). | [have] |
| S1 | Counting-mode calibration: intron counting inflates long genes, by cell type (Extended Data). | [have] |

**The Figure 1 → 2 hinge (1b).** On COL6/ANTXR2, gingiva is 3.7× the median
organ (60) and skin 2.4× (39), ranks 1 and 2 of 20. The two HFS-involved
intestinal sites sit at the median: small intestine 16.3 (rank 11, 0.99×),
large intestine 16.0 (rank 13, 0.97×). Skeletal muscle, the one contracture
tissue with comparable fibroblast data, sits with them (18.5, rank 8, 1.12×);
it is shown but not highlighted, because the cells behind HFS contractures
are not known (D15). That is the precise sense in which gut
is "unrevealing": the ratio that fits skin and gingiva says nothing about the
gut, so we asked what else ANTXR2 co-varies with there. It holds within single
datasets too (D4).

Data sources for 1b: re-aligned, intron-inclusive counts for GCA
small-intestine fibroblasts (5 of 7 donors with ≥ 20 cells) and one gingiva
donor (1 of 24). The other GCA donors and organs and the dermal atlas are
converted donor by donor with chemistry-matched factors measured on the
re-aligned libraries (fibroblast ANTXR2: 3′ v2 +0.61, 46 libraries; 3′ v3
+0.73, 3; 5′ +0.26, 15). The 3′ v3 factor rests on 3 libraries; gingiva is
half 3′ v3, so its value carries that uncertainty.

---

## Figure 2: what ANTXR2 co-varies with

7.0 × 8.1 in; `scripts/fig_assemble.py fig2`; panels
`/data/antxr2/fig2/panels/`; captions `story/fig2_captions.md`. Co-variation
within a condition (noise-corrected correlation across cells, memento).
Evidence: `notes/evidence/fibroblasts.md`, `notes/evidence/epithelium.md`.

| Panel | Shows | Key numbers | Script | Status |
|---|---|---|---|---|
| 2a | How each program is tested: ANTXR2's ρ with a program score, placed among 200 genes matched on genomic span and expression; drawn on one real case | IBDverse healthy fibroblasts, hallmark IFN-α response: ρ 0.20, 91st percentile, excess +0.21 | `fig2a_screen.py` | [have] |
| 2b | IBDverse × GCA fibroblasts, one point per program (matched-gene percentile; 113 non-TF programs) | 6 programs ≥ 90th in both: hallmark IFN-α and IFN-γ response, CytoSig IFN-γ, IL-27, IL-10, hallmark complement; IFN set ranks 1, 2, 4, 7, 9 of 113 by the lower percentile; Spearman 0.36; GCA reliability 0.14 | `fig2_fib_scatter.py` | [have] |
| 2c | Gene-gene heatmap, IBDverse fibroblasts (states pooled): 10 IFN-α, 7 collagen, 10 coagulation genes; ANTXR2's row as a strip above | ANTXR2 × block medians +0.11 / +0.01 / +0.12; within blocks +0.32 / +0.36 / +0.28 | `fig2c_heatmap.py` | [have]; an illustration, not a test |
| 2d | Gut epithelial IFN coupling per donor (excess over matched genes), healthy / CD uninflamed / CD inflamed, 5 ileal populations | Trend test, q: stem MKI67 0.011, prog/prec OLFM4lo 0.003, top villus 0.011; LGR5hi 0.26, prog crypt OLFM4hi 0.60. Inflamed vs healthy agrees (+0.25, +0.15, +0.08) | `fig2d_coupling_donors.py` (values `donor_ifn_coupling.py`) | [have] |
| 2e | Airway ciliated cells (HTEC, 2 donors): IFN programs' matched-gene percentile by stimulus | Control 61st–84th (n.s.); IFN-α 91st–94th and IFN-β 95th–97th (q < 0.03); IFN-γ 61st–86th (n.s.); IFN-λ 82nd–97th (n.s.) | `fig2f_htec.py` | [have] |

**What Figure 2 supports.**
- **Fibroblasts.** IFN is the shared extreme of two otherwise loosely related
  profiles (IBDverse × GCA). It stands out within the cell as well: 94th–97th
  among the cell's own programs in IBDverse, 96th in GCA. Raw ρ is 0.30–0.33
  against 0.03 for matched genes, the same in all three states. It is not
  immune contamination, and it holds with 1000 matched genes (D13). The skin
  dermal atlas agrees in direction with 4–10× smaller effects.
- **Selection-aware bar, not met.** The pre-specified module test put the
  inflammatory module that holds the IFN programs 2nd of 18 against GCA
  (p = 0.09) and 3rd against skin (p = 0.25); the bar was top 3 with p < 0.05
  in both. The gut replication is strong; skin supports the direction, not
  the rank.
- **Gut epithelium.** ANTXR2's interferon coupling is higher in inflamed
  Crohn's ileum than in healthy ileum in proliferating-stem, progenitor and
  villus enterocytes. The rise exceeds the change in other programs, is not the
  composition axis, and is independent of growth state. LGR5hi stem cells have
  no IFN coupling in any state. Fibroblasts are not drawn per donor (too few
  cells per donor); pooled, their IFN excess is +0.21 to +0.31 in every state,
  with no detectable change.
- **Airway.** Under type I IFN, the IFN programs reach the top of the airway
  cell's programs (90th–94th within the cell), which the gut villus does not
  show. Two donors, in vitro.

---

## Figure 3: what raises ANTXR2's level

7.0 × 9.0 in; `scripts/fig_assemble.py fig3`; captions
`story/fig3_captions.md`. Means only (D7). Box + strip, one point per donor or
patient; colour by meaning, one palette for all figures (D16). Evidence:
`notes/evidence/epithelium.md` (b–c), `notes/evidence/stimulation.md` (d–f).

| Panel | Shows | Key numbers | Script | Status |
|---|---|---|---|---|
| 3a | Study design: physiologic state in vivo (healthy, CD uninflamed, CD inflamed biopsies) and interferon added in vitro (control dish vs dish under interferon); each lane points to its panels | — | `fig3a_setup.py` | [have] |
| 3b | ANTXR2 per donor by state, 7 ileal absorptive-lineage populations (IBDverse) | Inflamed / healthy 1.2–1.6× in 5 of 7 (q < 0.05; top villus 1.6×); LGR5hi stem and prog crypt OLFM4hi 1.0×; healthy vs uninflamed: nothing | `fig3_means.py` | [have] |
| 3c | Same patient, inflamed vs neighbouring uninflamed biopsy, epithelium (Martin 2019, Kong 2023, Parikh 2019; 15 patients) | ANTXR2 up in 12 of 15 (+0.55 log2, Wilcoxon p = 0.002); ISG score up in 14 of 15 | `fig3_means.py` | [have] |
| 3d | Cultured cells, by cell type then interferon; levels per donor, controls shown | Dermal fibroblasts IFN-β CPM 118 → 159 (6 of 6). HTEC ciliated α 10 of 10, β 10 of 10, γ 6 of 10, λ 7 of 10. Bejjani ciliated 0.093 → 0.177 (4 of 4), secretory flat (2 of 4). Keratinocytes α 2 of 3, γ 0 of 3 | `fig3_stim.py` | [have] |
| 3e | Blood cells of one pool (Kang 2018 PBMC, IFN-β 6 h), six cell types | CD14+ monocytes 0.23 → 0.31 (8 of 8), dendritic cells 0.44 → 0.94 (5 of 5); FCGR3A+ monocytes 5 of 8, B 1 of 8, CD4 T 2 of 8, CD8 T 2 of 7 | `fig3_stim.py` | [have] |
| 3f | Human-only in fibroblasts: Hagai 2018 per donor pair; Shaw 2017 per species | Hagai human +0.53 (6 of 6), rhesus −0.10, mouse −0.25, rat +0.13. Shaw human +1.13 (FDR 5e-18), the only species of 10 up | `fig3_stim.py` | [have] |

**What Figure 3 supports.**
- **In vivo: higher where interferon is high.** ANTXR2 is higher in inflamed
  ileum in 5 of 7 populations, and within the same patient in 12 of 15. Two
  limits: the size of a patient's ANTXR2 rise does not track the size of the
  ISG rise (Spearman 0.17), and no type I stimulation of human gut epithelium
  exists in the data (mouse colon organoids got IFN-γ, ileal organoids
  astrovirus, mostly type III; neither raised ANTXR2). So the in vivo rise is
  not shown to be interferon-driven. The same-patient claim is about level,
  not coupling.
- **Weak.** Shaw: ANTXR2 +1.13 vs MX1 +9.89 log2; Hagai: +0.53 vs ISGs 5–9.
  MX1 rises +4.3 to +8.9 log2 in the same donors (S3b).
- **ISGF3 / type I-leaning.** α and β raise ANTXR2 in airway ciliated cells; γ and λ do not
  detectably (HTEC). IFN-γ lowers it in keratinocytes, and mouse colon
  organoids show no rise. "γ does not raise it" rests on these 3 systems,
  all epithelial, so it is stated for epithelium (D19). In public bulk data
  IFN-γ raises ANTXR2 in macrophages (A14; kept for review, not the text).
- **How strong each stimulus was (S3a).** Every arm was active. In HTEC
  ciliated cells IFN-γ induced its own targets (IRF1 5.8×, GBP1 4.8×, CIITA
  6.4×) but the ISGF3 targets only 1.5× (MX1; type I 9–11×); IFN-λ induced
  them 3.7×. So in the airway, interferon type and ISGF3 strength go together:
  over the α, β and λ samples ANTXR2's rise follows MX1's (Spearman 0.55, 30
  donor × time points), though not within α and β alone (0.23). The one
  comparison at equal canonical ISG induction is the keratinocytes (MX1 +1.54
  log2 under IFN-α, +1.39 under IFN-γ; ISG15 +1.64 / +1.54): IFN-γ lowers
  ANTXR2 there (0 of 3 up), and the mild IFN-α arm does not raise it
  detectably. Wording (D18, D19): *ISGF3 / type I-leaning: raised by type I
  interferon; in epithelium, not by IFN-γ, even at matching canonical ISG
  induction; IFN-λ,
  which signals through the same ISGF3 complex but induced it more weakly
  here, did not raise it detectably. Whether ANTXR2 needs type I itself or
  only a strong ISGF3 response is open.*
- **Cell-type-dependent.** Type I IFN raises ANTXR2 in fibroblasts, ciliated
  airway cells (two experiments), classical monocytes and dendritic cells, but
  not in T or B cells, non-classical monocytes or airway secretory cells (NK
  cells too sparse to call: 3 ANTXR2 UMIs in 897 control cells). Every blood
  cell type mounts a similar ISG response (MX1 +4.9 to +5.9 log2; S3b), so the
  split is not stimulus strength.
- **Human-only, in fibroblasts.** The protein is conserved (dN/dS 0.18–0.26,
  86–91% identity): conserved sequence, unconserved regulation.

---

## Extended Data

| Item | Source | Status |
|---|---|---|
| Fibroblast IFN coupling in every state, both registers | `fig2c_fib_ifn.py` -> `fig2c_fib_ifn` | drawn |
| IBDverse × skin dermal atlas scatter | `fig2_fib_scatter.py` -> `fig2_fib_scatter_skin` | drawn |
| Scatter with TF regulons (D3) | `fig2_fib_scatter_all` | drawn (draft style) |
| Number of matched genes: 200 vs 1000 (D13) | `anchor_sensitivity.py` -> `figED_anchor_sensitivity` | drawn |
| Type I vs IFN-γ association across gut samples | `fig2d_epi_mean.py` -> `figED_typeI` | drawn |
| Counting-mode calibration (S1) | `fig1_s1_calibration.py` | drawn |
| How strong each stimulus was (S3): canonical ISGs by interferon type (HTEC ciliated cells, keratinocytes); MX1 vs ANTXR2 in the same donors, by cell type (D17) | `figS3_isg.py` -> `figS3_isg` | drawn |
| The 118-program landscape and its goblet / myeloid supplement | `fig2b_landscape.py`; caption draft in `notes/history/fig2_caption_drafts.md` | drawn (old style) |
| Contamination controls; ECM-role control genes; per-dataset reliability | `notes/evidence/fibroblasts.md` | numbers |
| Growth axis: ANTXR2 along the crypt-to-surface axis in ileum and rectum (`fig1cd_row.py`, right half of `fig1cd`) and the matched-gene ladder; crypt growth tilt, GCA TA replication, independence from IFN; the Bracq tests as a negative result (D2) | `notes/evidence/growth_axis_bracq.md` | crypt-to-surface boxes drawn (old style); rest numbers |
| Mechanism, negative: r9 in blood and airway single-cell ATAC, the locus-wide scan, the non-STAT factor test, +14.6 kb fits airway only (D10) | `notes/evidence/mechanism.md` | numbers |

Not yet assembled (OPEN.md).

---

## Wording guardrails

General:
- **Raw ρ is not centred on 0.** Random genes correlate +0.06 to +0.18 with
  random positively weighted programs (a long-gene vs mito / ribo axis;
  `bracq_tests.py null`), and long genes ride it hardest (in IBDverse, which
  counts introns). Specificity claims need the matched-gene register, a
  within-cell rank, or a stratified check.
- **Name the register.** Raw ρ ("does ANTXR2 move with the program") vs
  matched-gene excess / percentile ("more than a typical gene of its
  length"). A negative excess with a positive ρ is not negative coupling.
- **Say the qualifiers.** Weak, ISGF3 / type I-leaning, cell-type-dependent;
  human-only in fibroblasts.
- **Not stromal-specific.** Fibroblasts are studied because of the collagen
  biology, not because ANTXR2 is stroma-specific: it isn't, and compartment
  rankings flip with counting mode.
- **Scope:** epithelium and fibroblasts for co-expression; lymphocytes are not
  analysed there (they appear in Figure 3 as stimulation means only).
- **Counting mode.** Compare absolute levels and ratios within a counting
  class only; IBDverse, Tabula Sapiens and the re-aligned GCA count introns,
  the released GCA, the dermal atlas and both airway experiments do not.
- **Re-alignment is a method.** Don't present released-vs-re-aligned
  comparisons as findings.

Figure 1:
- Panel 1b claims consistency with known HFS biology, not collagen biology.
  No composite vulnerability score.
- The ratio's link to HFS rests on two tissues (skin, gingiva). The hinge is
  motivation for looking at programs, not evidence; word it as an
  observation.

Figure 2:
- **LGR5hi stem is the exception** for IFN coupling and for the inflammatory
  rise in level; show it rather than average over it. Say "no IFN coupling",
  not "below matched genes".
- The epithelial claim is about the state change, not about IFN standing out
  within a single state; that stronger claim belongs to fibroblasts. Don't
  cite healthy epithelial raw ρ as evidence (the composition axis inflates
  it).
- Fibroblast coupling across states: "no detectable change", not "constant".
- Airway: "airway epithelium in vitro", not "epithelium in general".
- **Within-cell coupling cannot name the upstream cytokine** (HTEC positive
  control); cytokine identity comes from stimulation and between-sample means.

Figure 3:
- In vivo: "higher where interferon is high", then let the stimulation panels
  say what interferon does.
- Don't cite airway basal cells either way (the two experiments disagree).
- "Human-only" is stated for fibroblasts.
- "Weak" is stated for mature mRNA (exon counts) against MX1 measured the same
  way.
- **"ISGF3 / type I-leaning", never "type I-specific"** (D18; S3a): in
  epithelium, not γ, even at matching canonical ISG induction; λ not tested
  at matching strength.
- **IFN-γ: say "in epithelium"** (D19). Every IFN-γ system here is
  epithelial; public bulk data show IFN-γ raising ANTXR2 in macrophages.
- **Reviewer reserve (A14, D19).** Kept out of the text, ready for review
  (`notes/evidence/cytosig_bulk.md`): in the CytoSig bulk compendium type I
  raises ANTXR2 in fibroblasts in 11 of 12 independent studies (~1.15×) and
  in monocytes / macrophages, not in T / B cells, keratinocytes or cell
  lines; ANTXR2 ranks in the top ~9% of genes (MX1 5th). Also there: IFN-γ
  raises it in macrophages, and TNF raises it in fibroblasts (6 of 7, 1.6×),
  so don't call the in vivo rise interferon-driven.
  Binding to go with the macrophage IFN-γ rise (A15): in primary human
  macrophages IFN-γ-activated STAT1 binds the ANTXR2 promoter and a
  myeloid-open upstream GAS element (−69 kb; GSE43036); it explains nothing
  in epithelium (`mechanism.md`).
  Agreed one-line summary, for a reviewer reply, not the Discussion (user,
  2026-12-03): *The ANTXR2 locus carries STAT-bound elements of both classes: ISGF3-type
  sites bound under type I interferon (in cell lines), and GAS-type sites
  bound by IFN-γ-activated STAT1 in primary human macrophages, where IFN-γ
  raises ANTXR2. Which cells respond to which interferon differs, and
  accessibility at these elements does not account for it; whether
  occupancy differs between responding and non-responding cells is untested.*
- Blood: "not in T or B cells", not "not in lymphocytes" (NK cells are too
  sparse to call).
- **Mechanism:** r9 explains the blood pattern only. Don't call it the
  mechanism of cell-type dependence. The main text says the basis of
  cell-type dependence is open and points to Extended Data.
- **The limitation is the claim.** State r9 as a correlation between
  accessibility and response in blood, and say plainly that no corresponding
  element was found for the airway responders. Don't present it as an
  explanation that fails in airway, and don't say no element exists: ATAC
  measures accessibility, not occupancy. Distal ISRE binding is largely
  cell-type-specific and predicted by baseline chromatin (Leviyang 2021), and
  in mouse macrophages ISGs can be driven through STAT2–IRF9 at sites already
  open (Platanitis 2019), so an inducible gene need not gain a peak. The scan
  covered chr4:79.85–80.20 Mb; the airway ATAC is deep enough at r9 (102 M
  in-peak counts in ciliated cells), so r9's closure there is measured, not
  missed.

---

## Discussion points

- **Earlier ANTXR2 findings in inflammation.** Where interferon is high,
  ANTXR2 differences may partly reflect interferon tone, but only in cell
  types that respond (fibroblasts, ciliated cells, classical monocytes,
  dendritic cells). In T- and B-cell-rich samples an interferon effect would
  not show. A possibility to name, not a reinterpretation: our own in vivo
  rise is not shown to be interferon-driven (Spearman 0.17).
- **Ankylosing spondylitis (AS).** ANTXR2 is a reported AS risk locus (not
  genome-wide significant in every study). One study
  reports lower ANTXR2 and higher miR-124 in AS peripheral blood, with
  miR-124 suppressing ANTXR2 in Jurkat T cells (Mod Rheumatol 2015). A subset
  of AS patients carries a raised type I IFN signature that predicts poor TNF
  inhibitor response (Nat Commun 2025). An ISG would be expected to rise with
  IFN tone, but in blood type I IFN raises ANTXR2 only in classical monocytes
  and dendritic cells, not in the T and B cells that dominate PBMC. So the two
  reports need not conflict, and the testable question is ANTXR2 in CD14+
  monocytes of IFN-high vs IFN-low AS patients. Both AS papers were checked at
  abstract level only; read them in full before citing.
- **IFN-λ.** Type III receptors are restricted to barrier epithelia, so a
  weaker ISGF3 response to IFN-λ than to type I in airway cells (S3a) is
  expected, not anomalous.
- **Experiments the data cannot replace, named.** JAK-inhibitor dependence
  and IFNAR blockade at baseline (does tonic interferon set ANTXR2's level and
  the fibroblast coupling?); type I and IFN-λ at matched ISGF3 strength; plus
  the mechanism tests in OPEN.md (STAT1/2 CUT&RUN, r9 CRISPRi, great-ape
  cells).
- **Novelty.** No report of ANTXR2 / CMG2 as interferon-inducible was found
  (one web search, 2026-12-02; the Interferome lookup was dropped, D9).
  Check PubMed before writing "first". ANTXR2 is in Shaw 2017's
  cross-species data, which we reanalyse.

---

## Suggested abstract shape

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
   classical monocytes and dendritic cells, not in T or B cells, non-classical
   monocytes or airway secretory cells. The induction is ISGF3 / type
   I-leaning: in epithelium, not by IFN-γ even at matching canonical ISG
   induction. In
   fibroblasts the induction is
   human-only among 10 species, despite a conserved protein.
6. What sets which cells respond is open: no regulatory element or non-STAT
   interferon factor in public data fits responders across blood and airway.
7. A regulatory input to human CMG2 that mouse models cannot report on.
