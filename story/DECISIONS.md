# Decisions in force

The story's standing decisions, with dates and reasons. Add new decisions here
with the next number. When a decision is replaced, move it to "Superseded" at
the bottom and say what replaced it. Evidence files are in `notes/evidence/`.

## Analysis

- **D1. Tests for state contrasts** (2026-11-28).
  - Any contrast that involves healthy tissue (healthy / uninflamed /
    inflamed trend; healthy vs inflamed) bootstraps donors.
  - Uninflamed vs inflamed is a within-donor comparison (cells resampled
    within donor), which needs paired biopsies.
  - Consequences: the healthy → inflamed IFN rise holds in three epithelial
    populations (`epithelium.md`); IBDverse ileum has no paired donors, so its
    uninflamed vs inflamed tests leave the main line; the paired test moves to
    GCA (A1b, Figure 3c).
- **D2. Growth axis** (2026-11-28; tested 2026-11-29): kept in view for its
  bearing on Bracq's stem-cell theory. Tested (A8, A9): a real, replicated
  property of crypt ANTXR2, independent of IFN, not a bridge to Bracq. Panel
  2g dropped from the main figure; Extended Data at most
  (`growth_axis_bracq.md`).
- **D3. TF regulons** (2026-11-28): both scatter versions drawn. Non-TF in the
  main figure, TF version in Extended Data.
- **D4. Figure 1 → 2 hinge** (2026-11-28): intended. Checked: the gut's
  middling COL6/ANTXR2 holds within single datasets.
  - Gut Cell Atlas: gingiva 2.6× the median organ (1 of 6); large intestine
    1.00× (3 of 6); small intestine 1.00× (4 of 6); salivary gland last
    (0.67×). Same scale as 1b: small intestine and one gingiva donor from
    re-aligned reads, the rest converted (`fig1b_collagen.py --within` ->
    `fig1/tables/1b_within_atlas.csv`; 2026-11-29 audit, replacing an
    all-released version that put small intestine last at 0.91×).
  - Tabula Sapiens: skin 2.4×; small intestine 0.93× (12 of 18); large
    intestine 0.57× (last of 18). With skeletal muscle (D15), 5th of 18, 1.16×.
  - Wording caveat: the ratio's link to HFS rests on two tissues (skin,
    gingiva). The hinge is motivation for looking at programs, not evidence;
    word it as an observation.
- **D5. Resampling for one-sample tests** (2026-11-29): donor bootstrap
  governs, because the claim is about people; cells within donor strata are
  reported as supporting. In the A9 tests both gave the same conclusions.
- **D6. Data rule: intron-inclusive counts wherever they exist** (user,
  2026-11-29). Re-aligning is a method, not a result. Every analysis uses
  intron-inclusive counts where they exist (IBDverse, Tabula Sapiens,
  re-aligned GCA). Exon-only counts are allowed where no raw reads are public,
  with a data-source note; where reads are public but not yet re-aligned, the
  use is owed (A12), unless marked as an exception. Validation of the
  re-alignment lives in `notes/evidence/realign_results.md`, not in the story.
  - What was re-aligned: only GCA small intestine, 122 libraries from 7
    studies, plus one gingiva library (GSM5005046) re-aligned before the queue
    as a test, which replaces its released counts in 1b. Full table, and the
    in-scope cells left out: `notes/evidence/counting_mode_audit.md`.
  - Exceptions, exon-only by decision (user, 2026-11-29: "I wouldn't chase
    this"): the Figure 3 stimulation ratios (reasons in
    `notes/evidence/stimulation.md`); Parikh 2019 in 3c (a within-patient
    ratio, so the counting factor cancels; re-counting adds reads but not
    patients); HTEC coupling in 2e (every claim is within HTEC against
    length-matched genes, and ANTXR2 is well detected in ciliated cells).
  - No new download or alignment starts without the user's go-ahead, given
    with a size and time estimate.
- **D7. Figure 3 is means only** (user, 2026-11-29); within-cell coupling
  stays in Figure 2.
- **D8. Great-ape r9 site** (user, 2026-11-29): included only if great-ape
  data exist and support it. None found, so it is out.
- **D9. Public data only for submission** (user, 2026-11-29). No wet-lab
  experiments; the Interferome lookup is dropped. Mechanism stays a candidate
  in the text. Wet-lab follow-ups are future work for the Discussion (OPEN.md).
- **D10. Mechanism goes to Extended Data, and the search is closed** (user,
  2026-11-29). r9 fails in ciliated cells, the locus scan finds no shared
  element, and no non-STAT interferon factor fits both lineages. A
  cell-type-specific chromatin explanation is possible but too generic to be
  a finding. Extended Data: r9 in blood scATAC and in airway, the locus scan,
  the factor test and the accessibility-trend check (+14.6 kb fits airway
  only). Main text: one Discussion sentence.
- **D13. 200 matched genes** (2026-11-29; user: "200 genes might not be
  enough"; decision: keep 200). With 1000 or all length-matched genes the
  percentiles agree and fibroblast IFN holds or rises, but the expression match
  is lost and most programs drift upward, so 200 is the conservative set.
  Significance never rested on the count (`fibroblasts.md`; Extended Data).
- **D14. Figure 2d test** (user, 2026-11-30: "why not just do grouped test 0,
  1, 2"): one trend test per population across healthy → uninflamed →
  inflamed (scores 0, 1, 2; precision-weighted slope), on the plotted
  quantity, BH over the 5 populations. Inflamed vs healthy (D1) goes in the
  caption. Caveat for the text: the score treats uninflamed CD mucosa as
  halfway, and IBDverse uninflamed and inflamed are different patients.

## Figures

- **D12. Three main figures** (user, 2026-11-30; replaces D11). The
  four-figure trial's epithelium figure was weak: it mixed level and
  coupling, and the level rise is not shown to be interferon-driven. Split by
  readout, which is the D7 rule (coupling in Figure 2, means in the
  stimulation figure):
  - Figure 2, what ANTXR2 co-varies with (7.0 × 8.1 in): 2a screen diagram,
    2b IBDverse × GCA scatter, 2c gene-gene heatmap (10 IFN-α / 7 collagen /
    10 coagulation genes; b and c swapped, user 2026-11-30: global before
    specific), 2d gut epithelial IFN coupling per donor by state, 2e airway
    HTEC coupling by stimulus. Message: interferon coupling is present in
    fibroblasts in every state and appears in epithelium when interferon is
    present.
  - Figure 3, what raises ANTXR2's level (means; 7.0 × 9.0 in): 3a
    study-design illustration (disease state in vivo, interferon added in
    vitro; lanes end in their panels; user 2026-12-01), 3b per donor by state,
    3c same patient (in vivo); 3d cultured cells by cell type then interferon,
    levels per donor; 3e blood cells of one pool (Kang, six cell types,
    control vs IFN-β levels); 3f human-only (Hagai per donor; Shaw per
    species). Order: physiologic state before exogenous interferon
    (observation, then the test of sufficiency; continuous with 2d;
    stimulation first would invite reading the in vivo rise as
    interferon-driven, which the data do not show).
  - Figure 1 is 1a–b. Its old 1c–d were folded in (user 2026-11-23: move
    1c–d to Figure 2, the matched-gene gradient to Extended Data): the
    IBDverse UMAP is step 1 of 2a, the ileal crypt-to-surface level is 3b;
    the rectum sub-panel and the matched-gene ladder are Extended Data
    (growth axis).
  - Extended Data: type I vs IFN-γ association (`figED_typeI`), fibroblast
    IFN in every state (`fig2c_fib_ifn`), skin scatter, matched-gene count.
  - Every panel that shows a change is box + strip, one point per donor or
    patient (user 2026-11-30; dataviz skill; state ramp validated as an
    ordinal palette).
- **D15. Skeletal muscle in 1b, not highlighted** (user, 2026-12-02: "be
  honest and include it in 1b"; not highlighted, user and Claude agree).
  - Why include: contractures are among the most common HFS features, and
    muscle interstitial fibroblasts are the main source of collagen VI in
    muscle (Zou 2008). Tabula Sapiens labels them "mesenchymal stem cell",
    so the "fibroblast" label filter had left muscle out. Its placement
    (rank 8 of 20, 1.12× the median) neither helps nor hurts the hinge.
  - Why not highlighted: the accent marks HFS involvement fixed a priori
    (skin, gingiva, intestine, the defining lesion sites). Which cells
    drive HFS contractures (periarticular tissue, capsule, skin, muscle) is
    not established, and post-mortem hyaline deposits are reported in many
    tissues, so a deposits criterion would light up much of the panel.
  - Scope of the label fix: muscle only. Other Tabula Sapiens stromal types
    that are fibroblast-like by markers but have their own identity are not
    added: ovarian stroma (3 donors), adipose stromal cells (5; Fat is
    already in 1b), keratocytes (3), adventitial cells (lung 3, salivary 2),
    ear stroma (2), and single-donor types.
- **D16. One palette for all figures, colour by meaning** (user, 2026-12-02:
  "no strong preference on palette selection as long as the colors are used
  well to discriminate adjacent data"; replaces Figure 3's own pastel theme
  of 2026-12-01). Roles are defined once in `scripts/palette.py`, with the
  validation in its docstring (dataviz skill checks):
  - ANTXR2 purple, and its ramp for the 1a levels. Type I interferon and the
    interferon response (ISG score, IFN programs) coral, and its ramp for the
    2a score strip. IFN-γ blue, IFN-λ mustard. Disease state a teal ramp.
    Control and non-highlighted data grey; background point clouds light
    grey. HFS-involved organs ink (no hue).
  - What it fixed: Figure 1 used red for HFS and for ANTXR2 level, Figure 2
    violet for both ANTXR2 and IFN programs, Figure 3 coral for interferon;
    disease state was grey in 2d and teal in 3b; the old violets collapsed
    onto the IFN-γ blue. Now every pair of role colours clears the
    normal-vision floor (≥ 15) and the colour-blind target (≥ 8), except
    coral vs control grey (7.4, legal because labelled) and teal vs grey
    under colour-blindness (never in one panel; states read by lightness).
  - 2e takes the stimulus colours of 3d (same HTEC experiment). The 2c
    correlation scale (blue ↔ red) is a separate, diverging job. Box fills
    keep the pastel tint (alpha 0.32) everywhere.
- **D17. Figure S3: the ISG yardstick, in Extended Data** (user, 2026-12-02:
  "I have prematurely removed the MX1 figures - I still don't think they
  belong in main figure, but I think should be in Figure S3 (canonical ISG
  expression across type 1, 2, 3 IFN)"). S3a: canonical ISGF3 and IFN-γ
  (GAF) targets by interferon type in HTEC ciliated cells and keratinocytes;
  S3b: MX1 and ANTXR2 in the same donors, type I, by cell type (the old 3c
  comparison, widened to every 3d–e cell type). It answers the dose objection
  to "type I"; the resulting wording is D18.
- **D18. "ISGF3 / type I-leaning", not "type I-specific"** (user,
  2026-12-02: "we can say ISGF3/type I leaning, rather than type I
  specific"). The qualifier in the claim, the abstract and the guardrails.
  Basis (S3a): IFN-γ does not raise ANTXR2 even at matching canonical ISG
  induction (keratinocytes), and IFN-λ, the other ISGF3 interferon, induced
  its targets more weakly than type I and did not raise ANTXR2 detectably,
  so type I itself vs a strong ISGF3 response is not separated.
- **D19. IFN-γ clause stated for epithelium; CytoSig kept in reserve**
  (user, 2026-12-03: "Keeping claims specific is probably good for this kind
  of paper that mostly analyzes very broad datasets"; on A14: "not sure if
  i would include it in the story, or just have in our back pocket").
  "Not by IFN-γ" becomes "in epithelium, not by IFN-γ": all three IFN-γ
  systems (HTEC airway, keratinocytes, mouse colon organoids) are
  epithelial, and public bulk data show IFN-γ raising ANTXR2 in macrophages
  (21 of 31 units). The CytoSig analysis (A14), its macrophage IFN-γ and
  fibroblast TNF results stay out of the text and figures, ready for review.
- **Figure conventions** (user):
  - No titles or subtitles inside panels; titles and method notes live in
    `story/fig*_captions.md` (2026-11-23).
  - Figures run global → specific: broadest view first, then zoom
    (2026-11-24).
  - SVG is the master, PNG the preview.
  - Colours follow D16.
  - In Figure 3 the MX1 comparison is caption only (2026-12-01: that immune
    cells respond to interferon is obvious).

## Superseded

- **D11. Four figures, on trial** (user, 2026-11-29: "try the 4 Figure idea
  for now"; replaced by D12 on 2026-11-30). Figure 2 = fibroblasts (2a
  screen + UMAP; 2b gene-gene heatmap, illustrative: ANTXR2's row above 10
  IFN-α response, 7 collagen and 10 coagulation genes; 2c IBDverse × GCA
  scatter. User 2026-11-30: the state panel adds nothing beyond the scatter
  and goes to Extended Data with the skin scatter); Figure 3 = gut and airway
  epithelium (level with inflammation, interferon coupling and the type I
  association, airway HTEC); Figure 4 = stimulation. Panel scripts kept their
  `fig2*` names; `scripts/fig_assemble.py` stacks each figure.
