# Mechanism of cell-type dependence: negative

Evidence behind `story/STORY.md` (Extended Data; decision D10). Moved out of
the story's §4 on 2026-12-02 with numbers unchanged; status tags as in the
story. "PC § x" is section x of the lab notebook,
`notes/history/planning_summaries/program_coexpression.md`.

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
