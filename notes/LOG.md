# Activity log

What changed in the story, figures and analyses, newest first. Add an entry
under today's date whenever the story, a figure or a decision changes; keep
`story/STORY.md` free of dates and history. Commit messages
(`git log --format='%h %ad %s' --date=short`) have the per-commit detail.
Panel letters in an entry are those of its date.

### 2026-12-03

- A15 one-line summary agreed for a reviewer reply, not the Discussion
  (user): STORY reserve guardrail and `mechanism.md`.
- A15, last mechanism check (user): GAF vs ISGF3 elements. In GSE43036 human
  macrophages IFN-γ-activated STAT1 binds the ANTXR2 promoter and r26 (−69 kb,
  GAS motifs, myeloid-open), matching A14's macrophage IFN-γ rise; r9 is not
  STAT1-bound there. Pre-set GAS-route criterion: no passer (r26 open in
  airway epithelium). Kept in reserve with A14; mechanism wording unchanged.
- A14 done (user go-ahead): CytoSig per-profile matrix downloaded (280 MB,
  `/data/antxr2/cytosig/`) and read for ANTXR2 (`scripts/cytosig_ifn.py`,
  `notes/evidence/cytosig_bulk.md`). Type I: fibroblasts up in 11 of 12
  independent studies (~1.15×, tracks ISGF3 strength), monocytes /
  macrophages up, T / B cells, keratinocytes and cell lines flat; ANTXR2 ranks
  in the top ~9% of genes, MX1 5th. IFN-γ lowers ANTXR2 in epithelium but
  raises it in macrophages (21 of 31 units); TNF raises it in fibroblasts
  (6 of 7).
- D19 (user): the IFN-γ clause reads "in epithelium, not by IFN-γ" (claim
  paragraph, Figure 3 bullet and wording, guardrails, abstract, 3d title);
  A14 kept in reserve for review, summarised in a STORY guardrail.

### 2026-12-02

- Qualifier "type I" → "ISGF3 / type I-leaning", never "type I-specific"
  (D18; user). Claim, arc, Figure 3 bullets, guardrails, abstract, Extended
  Data caption updated.
- Outside review read against the data (user: "some of these ideas are worth
  incorporating"). Taken: screen → hit → independent test as the written
  order, with the screen's yield stated (STORY, arc); robustness checks are
  methods, not caveats; "type I" gets its dose check (S3a: IFN-γ active but
  ISGF3 targets 1.5× vs 9–11× in airway; equal MX1 in keratinocytes, IFN-γ
  still lowers ANTXR2; λ not separated from strength); mechanism stated as
  the limitation (accessibility, not occupancy; Leviyang 2021, Platanitis
  2019); Discussion points on earlier inflammation findings, AS (miR-124 in
  T cells vs the myeloid-only rise), IFN-λ, and the experiments not done.
  Adapted: the suggested "ANTXR2 among canonical ISGs" panel does not fit
  (the screen is over programs for one gene, and ANTXR2's ρ with the IFN
  score is 0.2–0.33, far below ISGs'); proposed instead a positive-control
  screen (A13), then closed it unrun (user: the controls already shown
  suffice, chiefly 2c, where the canonical ISGs correlate with each other).
  Softened: "every published ANTXR2 comparison is partly IFN
  tone" (our own in vivo rise is not shown to be IFN-driven). Not re-opened:
  Interferome (D9); a PubMed check is owed for the novelty sentence.
- Figure S3 (D17; user: MX1 removed too early, belongs in S3): canonical ISGs
  by interferon type (HTEC ciliated, keratinocytes) and MX1 vs ANTXR2 in the
  same donors by cell type. `figS3_isg.py`; HTEC gene table from the h5ad.
- Wording fix: blood "not in lymphocytes" → "not in T or B cells"; NK cells
  are too sparse to call (3 ANTXR2 UMIs in 897 control cells).
- One palette for all figures (D16; user: no strong preference, as long as
  colours discriminate adjacent data). New `scripts/palette.py` holds the
  roles; every main and Extended Data panel script reads them. ANTXR2 purple
  #6022ad (was violet #6250d6 / #7464d8, which collapsed onto IFN-γ blue),
  IFN-γ #537de2, type I coral, IFN-λ mustard, state teal ramp, control grey,
  background light grey, HFS ink. Changed: 1a ramp red → purple; 1b HFS red
  → black; 2a score strip violet → coral, ANTXR2 marks purple, text ink; 2b,
  2e and Extended Data IFN programs violet → coral (2e by stimulus, as 3d);
  2d states grey → teal; 3a tissue pink → neutral; S1 ANTXR2 purple, other
  genes ink, 3′ v3 grey diamonds, fit line ink; ED type I vs IFN-γ coral /
  blue. Caption fix: 3a interferon-high cells were described as violet but
  drawn coral. All panels rebuilt; Figures 1–3 reassembled (sizes unchanged).
- Skeletal muscle added to 1b, not highlighted (D15; user: "be honest and
  include it in 1b"). `fig1_tables.fib_rows` now keeps Tabula Sapiens muscle
  "mesenchymal stem cell" (the muscle's fibroblasts); 1b has 20 organs. Muscle
  is rank 8 on COL6/ANTXR2 (1.12×), 3rd on ANTXR2. Knock-on numbers: median
  organ 16.3 → 16.4; small intestine rank 11 (0.99×), large intestine 13
  (0.97×); D4 Tabula Sapiens skin 2.4×, small intestine 0.93× (12 of 18),
  large intestine 0.57× (last of 18). Caption fix: skin's ANTXR2 rank in
  Tabula Sapiens read 15/17 but was 14/17; it is 15/18 now. All other organ
  rows unchanged (diffed). Figure 1 reassembled.
- Skeletal muscle for 1b (user: muscle interstitial fibroblasts contribute
  to contractures). Tabula Sapiens muscle FAPs (5 donors, labelled
  "mesenchymal stem cell", so 1b's filter drops them) would sit 8th of 20 on
  COL6/ANTXR2 (1.12× the median), 3rd on ANTXR2; not drawn. External sets:
  Kedlian 2024 (12 donors, 0.2 GB), De Micheli 2020 (10 donors, exon-only,
  reads public), Stewart 2026 (CP contracture 3 vs 3 children). OPEN.md.
- Tendon in 1b (user: contractures are among the most common features):
  tendon was in the HFS atlas arm as two single-nucleus atlases and excluded
  as unplaceable; the 2026-11-22 rebuild dropped it silently. Due diligence
  on whole-cell data: Kendal 2020 has no public deposit and is exon-only;
  healthy synovium (E-MTAB-14339, 3 donors) and enthesis (E-MTAB-15133, 1
  healthy donor) are intron-counted whole-cell sets. Options in OPEN.md.
- Figure 1 is 1a–b (user: "for Figure 1c-d I believe that was folded into
  other figures"; checked): the IBDverse UMAP is step 1 of 2a, the ileal
  crypt-to-surface level is 3b (same populations and donor values, by state),
  and the rectum sub-panel with the matched-gene ladder is Extended Data, as
  decided on 2026-11-23. `fig1_assemble.py` now stacks 1a and 1b only
  (7.2 × 10.3 in); the 1c–d captions moved to
  `notes/history/fig1_caption_drafts.md`; S1 is Extended Data.
- The claim's Figure 3 sentence (user): "Exogenous stimulation shows why"
  became "Exogenous stimulation is consistent with this co-expression with
  interferon programs"; the arc's Figure 3 item says the same.
- Repository reorganized so the current state is in one place
  (user: "STORY.md should only be the most up to date story, everything else
  should go elsewhere"):
  - `story/` holds only the current state: `STORY.md` (rewritten: claim,
    arc and the three figures as of D12, Extended Data list, wording
    guardrails, abstract shape), `DECISIONS.md` (D1-D14), `OPEN.md`, and the
    three caption files with current panels only.
  - `notes/` holds everything else: this log (was STORY §8), `evidence/`
    (the detail that was STORY §3.1-3.4 and §4, plus the counting-mode audit,
    the re-alignment results and an A1-A12 index) and `history/`
    (superseded plans, superseded caption drafts, `fig1_rebuild.md`, and the
    former `archive/docs/`: the lab notebook, the 2026-11-23 story,
    ANALYSIS_SUMMARY and the earlier-phase notes).
  - `archive/` keeps retired code only (scripts, notebook).
  - Recorded as decisions: D13 (200 matched genes, from 2026-11-29) and D14
    (2d trend test, from 2026-11-30). The arc now follows D12.

### 2026-12-01

- Old 3e (cell types, fold change) folded into 3d as a second row
  (user: "fit it into 3d in a reasonable way... a 2 row panel"): Kang's six
  blood cell types as control vs IFN-β levels (donors with ≥ 20 cells both
  sides: CD14+ 8/8, DC 5/5, FCGR3A+ 5/8, B 1/8, CD4 T 2/8, CD8 T 2/7), airway
  secretory beside ciliated in row 1. MX1 not drawn (user: that immune cells
  respond to interferon is obvious; caption only). Then lettered as its own
  panel again (user: "turn label back into 3e"): 3d cultured cells, 3e blood,
  3f species.
- Pastel palette for Figure 3 (user: "let's try a pastel theme
  overall"): mid-tone marks with pastel fills, colour by meaning (states teal
  ramp; control grey; type I coral; IFN-γ blue; IFN-λ mustard; ANTXR2 violet),
  defined once in `fig2b_landscape.py` (P_*), checked with
  `scripts/validate_palette.py` (a Python port of the dataviz validator).
  Figures 1-2 not yet switched. 3d now shows levels per donor (control and
  interferon, own unit per experiment), not fold changes (user).
- Figure 3: weak and type I panels merged into 3d, by cell type
  then interferon, MX1 comparison removed (user); 3a's read-out sketch
  dropped, lanes end in the panels they feed (b, c; d-f). CD14+ monocytes and
  Bejjani ciliated cells appear in both 3d and 3e, human fibroblasts in 3d and
  3f.
- 3a redrawn as an illustration (user: "not really the kind of
  diagram I had in mind"; more graphics for stimulation and disease, drop the
  right half): donors -> ileal biopsies (healthy, uninflamed, inflamed with
  blunted villi and interferon-high cells) and cultured cells -> control dish
  vs dish under a lightning bolt (IFN types), both into the same read-out
  (ANTXR2 per donor, condition vs reference). Style after published
  study-design panels (Martin 2019, IBDverse, Kang 2018, Hagai 2018).
- Figure 3a is a set-up diagram (user: the shift from Figure 2's
  within-condition co-variation to differences across state / stimulus was
  not obvious): conditions, one value per donor, between- vs within-donor
  comparison, which panel asks what. The data panels move to 3b-3g and are
  2.3 in tall (figure 7.0 × 8.85 in). Order kept: physiologic state first.

### 2026-11-30

- Figure 3 drafted (D12 layout): the stimulation panels drawn as box +
  strip (`fig3_stim.py`). Old 3a (weak) and 3b (scale) are one panel, 3c:
  ANTXR2 and MX1 log2 fold change in the same donors of three experiments
  (fibroblasts +0.53 vs +8.9; CD14+ monocytes +0.71 vs +5.8; airway ciliated
  +1.1 vs +4.3). HTEC timepoints are not independent (2 donors), so 3d draws
  no test.
- 2b and 2c swapped (user: "fits the global before specific
  narrative better"; first said c and d, meant b and c): the IBDverse × GCA
  scatter (every program, two datasets) is 2b, the gene-gene heatmap 2c.
  Scripts and tables renamed to match (`fig2c_heatmap.py`,
  `fig2c_heatmap_search.py`, `tables/2c_heatmap_*`). Figure 2 stays 7.0 ×
  8.1 in. Earlier entries (below) that call the heatmap 2b or the scatter 2c
  predate this.
- 2d test (user: "why not just do grouped test 0, 1, 2"): one
  trend test per population (healthy 0, uninflamed 1, inflamed 2;
  precision-weighted slope, as in the three-state run, which computed trend
  alongside the pairwise contrasts from the start), on the plotted quantity.
  Same three populations: stem MKI67 q 0.011, prog/prec OLFM4lo q 0.003, top
  villus q 0.011; LGR5hi 0.26, OLFM4hi 0.60. 2d shows the trend; inflamed vs
  healthy (D1) stays in the caption. Caveat for the text: the score treats
  uninflamed CD mucosa as halfway, and IBDverse uninflamed and inflamed are
  different patients.
- 2d significance (user): the plotted quantity (excess averaged
  over the IFN programs) tested by donor bootstrap of the pooled estimate,
  draws kept from one three-state memento run per population. Inflamed vs
  healthy: stem MKI67 +0.25 (q 0.026), prog/prec OLFM4lo +0.15 (q 0.008), top
  villus +0.08 (q 0.026); LGR5hi and prog crypt OLFM4hi n.s. Uninflamed vs
  healthy: none. Brackets drawn only where significant.
- Three main figures (D12): the epithelium figure is split by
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
- Figure 2 order (user): the heatmap becomes 2b (10 IFN-α / 7
  collagen / 10 coagulation genes; collagens stop at 7 because the 8th-10th
  are sparse and dilute the block), the IBDverse × GCA scatter becomes 2c.
- 2c revised (user: the four blocks read as two programs split
  apart). Programs now chosen for separate blocks, from program genes only
  (`fig2c_heatmap_search.py`): IFN-α response, collagens, coagulation.
  Coagulation genes are independent of the IFN genes (+0.02) and track ANTXR2
  (+0.12). No second negative separates from collagens: every program where
  ANTXR2 sits low co-varies with the collagen genes (+0.09 to +0.28), one
  matrix axis in these fibroblasts.
- Figure 2: the state panel (old 2c) and the skin scatter go to
  Extended Data (user: the state split adds nothing beyond 2b). New 2c, an
  illustration: gene-gene heatmap in IBDverse fibroblasts, three states
  pooled, four alternating programs (IFN-α +, collagens −, IL-6/JAK/STAT3 +,
  cholesterol −), 7 genes each by item-rest ρ, ANTXR2's row as a strip above.
  ANTXR2 × block medians +0.14, +0.01, +0.21, −0.07. Complement was tried as
  the second positive and reads weakly gene by gene (+0.05). Healthy alone is
  too noisy at gene level (867 cells).

### 2026-11-29

- Evening, after the audit (from the commits): Figure 2 draft panels 2a
  (screen schematic, then a mechanism diagram on a real case), 2c-2f with
  captions; Figure 2 assembled as the fibroblast figure (four-figure trial,
  D11); Figure 3 (epithelium) assembled (a mean by state, b same patient, c
  coupling change, d type I vs γ, e airway HTEC). Matched-gene count
  sensitivity (user: "200 genes might not be enough"): 200 kept (D13); 1000
  and all length-matched genes agree (Spearman 0.73-0.99), fibroblast IFN
  holds or rises; LGR5hi wording softened to "no IFN coupling".
- Counting-mode audit:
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
- Evening: locus-wide scan (no element fits blood and airway)
  and non-STAT interferon factor test (none fits; RELA passes on mRNA but
  fails donor robustness and NF-κB activity). Mechanism moved to Extended
  Data, search closed (D10); the claim and abstract no longer lead with r9.
  Accessibility-only check of non-STAT-bound elements: nothing fits both
  lineages beyond ties; +14.6 kb fits airway only.
- Afternoon:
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
- Morning: module bar not met (IFN module 2nd / 3rd of 18); IFN
  results survive composition-axis stratification; peer-relative epithelial
  rise holds; airway epithelium (HTEC) added as the other-organ arm;
  keratinocytes: γ lowers, α does not raise; the +72 ISRE is dropped; organoid
  astrovirus bridge negative at the bulk level. Figure 3 is means only; Kang
  2018 PBMCs added (cell-type-dependent induction). Mechanism search: r9.

### 2026-11-28

- D1–D4 decided: donor bootstrap for contrasts involving healthy
  tissue, which widens the healthy → inflamed result to three populations;
  the flare step needs paired GCA biopsies. First fibroblast scatter drawn.
- Figure 2 now opens in fibroblasts with cross-dataset consistency, then
  moves to epithelium. Before, it opened with the crypt-to-villus gradient and
  the growth axis.
- The epithelial IFN claim is narrowed from "rises with inflammation in every
  population, above matched genes" to the state-change and mean-level
  statements in 3.2.
- Dropped from the main line: Wnt / Bracq H1 (failed), partner availability,
  MRC2 absence in gut epithelium, the collagen within-subtype null (Extended
  Data candidate).

### Before 2026-11-28

- 2026-11-28: story rewritten around the program screen
  (`story/STORY.md`, replacing
  `notes/history/planning_summaries/paper_story_2026-11-23.md`); files outside
  it moved to `archive/` (`archive/README.md` lists each old path).
- Earlier phases (partner availability, the HFS atlas survey, the Wnt / Bracq
  tests, the first co-expression pipeline, dataset subsetting) are written up
  in `notes/history/`; see `notes/README.md`.
