# The growth axis, and Bracq's stem-cell theory

Evidence behind `story/STORY.md` (Extended Data; decision D2). Moved out of
the story's §3.4 on 2026-12-02 with numbers unchanged; status tags as in the
story. "PC § x" is section x of the lab notebook,
`notes/history/planning_summaries/program_coexpression.md`.

**What the growth axis is.** In the crypt, ANTXR2 sits at the low-growth
end. It is lowest in the most proliferative populations and co-varies
*against* growth and biosynthesis programs (E2F, MYC, mTORC1) within
populations, whether or not the cells are dividing. One gradient, seen in
three readouts:

1. **Mean level** (boxes of the old Fig 1d, now 3b and Extended Data;
   `scripts/fig1cd_row.py`; healthy ileum,
   donor-median CP10k):

   | stem LGR5hi | stem MKI67 | prog OLFM4int MKI67 | prog crypt OLFM4hi | prog/prec OLFM4hi | prog/prec OLFM4lo | top villus |
   |---|---|---|---|---|---|---|
   | 0.52 | 0.29 | 0.42 | 0.33 | 0.90 | 0.83 | 0.84 |

   - The lowest populations are the most proliferative (97% and 45% MKI67+).
   - The level belongs to the population, not to division: cycling and
     non-cycling cells within a population match (LGR5hi 0.53 vs 0.52).
   - Colon rises ~4× from stem to surface, with no dip.
   - Inflammation leaves LGR5hi stem and prog crypt OLFM4hi unchanged and
     raises the other five populations, most at the villus end (`epithelium.md`).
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
   - The IFN rise is independent of it (`epithelium.md`, A8).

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

## Wnt gene sets: what each measures here (checked 2026-11-29)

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
