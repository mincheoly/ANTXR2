# Epithelium: interferon coupling and level with inflammation

Evidence behind `story/STORY.md` (Figure 2d-e for coupling, Figure 3b-c for
level). Moved out of the story's §3.2-3.3 on 2026-12-02 with numbers
unchanged; status tags as in the story. "PC § x" is section x of the lab
notebook, `notes/history/planning_summaries/program_coexpression.md`.

## Gut epithelium

Motivation: Bracq et al. 2025 (EMBO Mol Med; mouse DSS colitis) tie CMG2 to
epithelial repair after injury. Their mechanism is Wnt in regenerating stem
cells; our earlier pre-registered Wnt test (H1) failed, and the growth-axis tests
(`growth_axis_bracq.md`) do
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
  claim belongs to fibroblasts (`fibroblasts.md`).

The defensible sentence now: *ANTXR2's coupling to interferon programs is
higher in inflamed Crohn's ileum than in healthy ileum in progenitor,
proliferating-stem and villus enterocytes, beyond the change in other programs
and independent of growth state; its mean expression is higher in the same
populations (up to 1.6× at the villus top); within the same patient,
epithelial ANTXR2 is higher in inflamed than in neighbouring uninflamed mucosa
(12 of 15 patients, ~1.5×); and its expression tracks type I interferon
activity across samples.* The flare claim (same patient) is about expression
level, not coupling.

## Epithelium in other organs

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
The second airway experiment (Bejjani 2026, `stimulation.md`) is pseudobulk only, so it
gives means, not coupling.
