# Stimulation: counting mode and the cell-type tally

Evidence behind `story/STORY.md` (Figure 3). Moved out of the story's §4 on
2026-12-02 with numbers unchanged; status tags as in the story. "PC § x" is
section x of the lab notebook,
`notes/history/planning_summaries/program_coexpression.md`.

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

**How strong each stimulus was** (S3, `figS3_isg.py`, 2026-12-02). HTEC
ciliated cells, median over 2 donors × 5 times: MX1 10.8× (α), 9.3× (β), 1.5×
(γ), 3.7× (λ); IFIT1 15.1 / 12.0 / 1.4 / 3.9×; IRF1 3.1 / 2.4 / 5.8 / 1.2×,
GBP1 4.4 / 3.4 / 4.8 / 1.5×, CIITA 3.3 / 2.2 / 6.4 / 1.5×; ANTXR2 1.5 / 1.4 /
1.0 / 1.0×. ANTXR2 vs MX1 log2 fold change across the α, β and λ points:
Spearman 0.55 (p = 0.002, 30 points); α and β only 0.23 (p = 0.34); all four
0.62. Keratinocytes (means of 3 donors): MX1 +1.54 / +1.39, ISG15 +1.64 /
+1.54, IFIT1 +1.87 / +0.34 log2 under IFN-α / IFN-γ; ANTXR2 +0.14 / −0.50.
Reading: the γ comparison in airway is at unequal ISGF3 strength; in
keratinocytes it is at equal canonical ISG induction, and IFN-γ still does not
raise ANTXR2. λ vs type I is not separated from strength. Hence "ISGF3 / type
I-leaning", not "type I-specific" (D18), with the γ clause stated for
epithelium, where every IFN-γ system here is (D19). Kang NK cells: 3 → 15
ANTXR2 UMIs over 897 → 1024 cells pooled, 1 donor evaluable; not called.

Wording: *type I IFN raises ANTXR2 in a cell-type-dependent way: in
fibroblasts, ciliated airway cells (two experiments), classical monocytes and
dendritic cells, but not in T or B cells, non-classical monocytes or airway
secretory cells.* Do not cite airway basal cells either way. The human-only
result (Shaw, Hagai) is from fibroblasts and is stated for that cell type.
