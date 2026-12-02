# Figure 2 captions (co-variation; three-figure plan, D12)

Panel titles live here, not in the panels: panels carry only their letter,
axis labels and legends. Layout (`scripts/fig_assemble.py fig2`, 7.0 × 8.1 in):
a screen diagram; b IBDverse × GCA scatter | c gene-gene heatmap; d gut
epithelial coupling per donor | e airway HTEC. Panels in
`/data/antxr2/fig2/panels/`, tables in `/data/antxr2/fig2/tables/`. Earlier
panels and caption drafts (the 118-program landscape, S2, the state-change
panels, the four-figure trial): `notes/history/fig2_caption_drafts.md`.

## 2a — `scripts/fig2a_screen.py` -> `panels/fig2a_screen.{svg,png}`, `tables/2a_example.json`

**Title (draft).** How each program is tested: ANTXR2's correlation with a
program score, placed among 200 genes like it.

**Caption notes.** Mechanism diagram drawn on one real case: IBDverse ileum,
pooled fibroblasts, healthy (867 cells, 25 donors), hallmark IFN-α response
(96 genes). (1) Cells of one population in one state (black on the IBDverse
UMAP, 1.85 M cells). (2) Each cell gets a program score, the weighted sum of
the program's genes with PC1 weights (top 6 shown; strip = 36 real cells,
sorted). (3) ANTXR2 and 200 genes matched to it on genomic span and expression
are each correlated with the score across cells, corrected for counting noise
(memento). (4) ANTXR2's ρ (0.20) among the matched genes' ρ (histogram, the
real 200 values; mean −0.01): 91st percentile, excess +0.21. Right: this is
repeated for every program (118 non-TF) × cell type × state; donors are pooled
within an estimate and resampled (bootstrap) for every test; BH over all
program × cell type tests. The three uses: above its matched genes (excess > 0;
2b, 2d), the same in another dataset (2b), changed with inflammation (2d). The ANTXR2 value is recomputed here and checked against the
landscape table.

## 2b — `scripts/fig2_fib_scatter.py` -> `panels/fig2_fib_scatter_gca.{svg,png}`; Extended Data `fig2_fib_scatter_skin`; D3 drafts `fig2_fib_scatter_{nontf,all}`

Figure 2b is the GCA comparison alone (`fig2_fib_scatter_gca`); the dermal
atlas comparison (`fig2_fib_scatter_skin`) is Extended Data.

**Title (draft).** Interferon programs are the extreme ANTXR2 shares across
fibroblast datasets whose profiles otherwise disagree.

**Caption notes.**
- One point per program; ANTXR2's percentile among its 200 span-matched genes
  (PC1 scheme; programs with activity SD >= 0.2). x = IBDverse ileal
  fibroblasts, mean over the states where the program is active (>= 2 of 3).
  y = Gut Cell Atlas postnatal fibroblasts counted from the re-aligned reads
  (intron-inclusive, like IBDverse; 18 donors) (2b); dermal fibroblast atlas
  pooled within donor (exon-only; not re-aligned, A12) (Extended Data).
- Highlighted: the 8 interferon programs pre-specified on 2026-11-18 (hallmark
  IFN-α / IFN-γ response, CytoSig IFN1 / IFNG, PROGENy JAK-STAT, CollecTRI IRF1
  / IRF2 / STAT1), not chosen from this plot. Grey labels: other programs >=
  90th in both. Shaded corner: >= 90th in both.
- Two versions (user 2026-11-28, D3): without TF regulons (113 programs scored
  in both) and with them (559 / 561). Numbers in `notes/evidence/fibroblasts.md` and
  `/data/antxr2/fig2/tables/2_fib_scatter.csv`. Recommendation: non-TF in the
  main figure.
- The corner statistic in each panel ("rank by the lower of the two") ranks
  programs by min(x, y), i.e. how high a program sits in *both* datasets.
- Each panel prints both datasets' donor split-half reliability
  (Spearman-Brown; IBDverse 0.35–0.63 by state, GCA postnatal 0.14, dermal
  atlas 0.73), so a weak cloud correlation reads against the noise ceiling.
- Caveats to carry into the legend: programs are redundant (the IFN hits are
  largely one axis; module test in `scripts/fig2_modules.py`), so ranks are not
  independent; the dermal atlas counts exons only. IFN programs wear the interferon
  colour (coral, as in Figure 3); other programs light grey.

## 2c — `scripts/fig2c_heatmap.py` -> `panels/fig2c_heatmap.{svg,png}`, `tables/2c_heatmap_pooled.{csv,json}`

**Title (draft).** One gene at a time: ANTXR2 co-varies with two independent
programs, interferon and coagulation, and not with collagens.

**Caption notes.** Illustration, not a test (user 2026-11-30). Sits right of the
IBDverse × GCA scatter (2b). IBDverse ileum, pooled fibroblasts, the three states together (2,538
cells, 56 donors; donors are disjoint across states and correlations are pooled
within donor x subtype). Noise-corrected correlation between two genes across
cells (memento, the landscape's estimator; raw register, not the matched-gene
excess). Square: 10 IFN-α, 7 collagen and 10 coagulation genes; ANTXR2's program-level
standing by state: hallmark IFN-α response (ρ +0.20 to +0.27, 91st–99th
percentile), NABA collagens (−0.15 to 0.00, 13th–22nd), hallmark coagulation
(+0.22 to +0.24, ≥ 80th). Strip above: ANTXR2's own ρ with each gene
(bordered). Genes per program: the 7 most correlated with the rest of their own
program in these cells (item-rest ρ), above the expression floor, in neither
other program, one per paralog family; ANTXR2 plays no part in the pick.
Diagonal blank; colour clipped at ±0.4.
Medians, ANTXR2 × block: IFN-α +0.11, collagens +0.01, coagulation +0.12.
Within blocks: +0.32, +0.36, +0.28. Between: IFN × coagulation +0.02, IFN ×
collagens −0.02, collagens × coagulation −0.11.
Why these programs (`scripts/fig2c_heatmap_search.py`, program genes only):
coagulation is the positive whose genes are independent of the IFN genes while
forming as tight a block (complement +0.11 and IL-6/JAK/STAT3 +0.10 with the IFN
genes, so they read as one program split in two). A second negative was tried
(`--set four`, cholesterol homeostasis): every candidate negative co-varies with
collagens (EMT +0.28, TGF-β +0.28, ECM regulators +0.24, myogenesis +0.23, UPR
+0.13, cholesterol +0.09), i.e. the programs where ANTXR2 sits low share one
matrix axis in these cells. Gene-level ρ is smaller than ρ with a program score
(0.20–0.45 for IFN), because a score averages out each gene's counting noise.
Healthy donors alone (867 cells) are too noisy at gene level.
Ten genes per program tried (user 2026-11-30; `--n 10`, `--n 10,7,10`): IFN-α
and coagulation stay tight (+0.32, +0.28), but collagens run out after one gene
per type: COL7A1, COL14A1, COL23A1 are sparse or go with coagulation, and the
collagen block drops to +0.14. Chosen: 10 / 7 / 10 (user). With 7 IFN genes
ANTXR2 × IFN-α is +0.14; the three added (CXCL10, PSMB9, WARS1) track it less.

## 2d — `scripts/fig2d_coupling_donors.py` -> `panels/fig2d_coupling.{svg,png}`; values `scripts/donor_ifn_coupling.py` -> `tables/2d_donor_ifn{,_mean}.csv`

**Title (draft).** In gut epithelium, ANTXR2's interferon coupling rises with
inflammation in proliferating-stem, progenitor and villus enterocytes.

**Caption notes.** IBDverse ileum. One point per donor (≥ 30 cells in the
population): ANTXR2's noise-corrected ρ with each active non-TF IFN program
minus the mean of its 200 matched genes' ρ (each estimated within that donor,
cells pooled within subtype), averaged over the programs (4-5). Box + strip;
states healthy / CD uninflamed / CD inflamed on the teal state ramp (light →
dark, as in Figure 3). Donors per
state: LGR5hi 46 / 23 / 15, stem MKI67 32 / 18 / 12, prog crypt OLFM4hi 93 / 31
/ 23, prog/prec OLFM4lo 169 / 42 / 40, top villus 145 / 42 / 33. Medians
healthy → inflamed: prog/prec OLFM4lo +0.05 → +0.14, stem MKI67 −0.01 → +0.15,
top villus +0.04 → +0.14; LGR5hi −0.03 → −0.06; prog crypt OLFM4hi +0.04 →
+0.04. Brackets (spanning the three states, a tick at each) mark a significant
trend across healthy → uninflamed → inflamed (scores 0, 1, 2; precision-weighted
slope as in the three-state test): * q < 0.05, ** q < 0.01, *** q < 0.001. The
tested quantity is the plotted one: the pooled estimate (all donors, cells
pooled within donor × subtype) averaged over the IFN programs within each of
2,000 donor-bootstrap draws (`donor_ifn_coupling.py test` ->
`tables/2d_ifn_mean_test.csv`), BH over the 5 populations. Slope per step: stem
MKI67 +0.11 (q 0.011), prog/prec OLFM4lo +0.065 (q 0.003), top villus +0.041
(q 0.011); LGR5hi −0.02 (q 0.26), prog crypt OLFM4hi −0.01 (q 0.60). Inflamed vs
healthy (D1) agrees: +0.25 (q 0.026), +0.15 (q 0.008), +0.08 (q 0.026); LGR5hi
and OLFM4hi n.s.; uninflamed vs healthy n.s. everywhere (q ≥ 0.26; BH over 5 × 2).
Per program (three-state run, one BH over 603 active non-TF program ×
population tests), IFN programs at q < 0.10: 0 of 4, 2 of 4, 0 of 4, 5 of 5,
4 of 5 (raw register 0, 2, 0, 4, 3). Boxes describe donors (≥ 30 cells); the
tests use the pooled estimate. Fibroblasts are not drawn: 7–10
donors per state have ≥ 30 cells (about 45 each), too few cells for a per-donor
estimate; pooled, their IFN excess is +0.21 to +0.31 in every state (SE 0.10–0.15
in inflamed tissue; no detectable change).

## 2e — `scripts/fig2f_htec.py` -> `panels/fig2e_htec.{svg,png}`, `tables/2f_htec.csv`

**Title (draft).** In airway ciliated cells, type I interferon puts ANTXR2's
IFN coupling at the top of its matched genes; IFN-γ does not (IFN-λ sits high
but is not significant).

**Caption notes.** GSE274751 (2 donors), HTEC ciliated cells, time points pooled
within donor strata. ANTXR2's percentile among its 200 matched genes for every
active non-TF program (grey) and the 5 non-TF IFN programs (box + points in the stimulus colour, as in 3d;
filled = matched-gene excess q < 0.05, BH within condition). IFN programs:
control 61st–84th (n.s.), IFN-α 91st–94th and IFN-β 95th–97th (all q < 0.03),
IFN-γ 61st–86th (n.s.), IFN-λ 82nd–97th (n.s.). Their median rank among all the
cell's programs: 33 (control), 11 (α), 11 (β), 38 (γ), 7 (λ) of 111–114.
Exon-only by decision (within-HTEC comparisons against length-matched genes).

# Extended Data

## Extended Data: fibroblast IFN in every state — `scripts/fig2c_fib_ifn.py` -> `panels/fig2c_fib_ifn.{svg,png}`, `tables/2c_fib_ifn.csv`

**Title (draft).** In gut fibroblasts ANTXR2 couples to interferon in every
state, in both registers.

**Caption notes.** IBDverse ileum, pooled fibroblasts. Left: ANTXR2's ρ with
the 5 non-TF IFN programs (coral) against its 200 matched genes (grey, mean ±
SD, on the ρ scale): ANTXR2 0.20–0.45 vs a median of 0.03–0.04 for the
matched genes (SD 0.10–0.16). Right: ANTXR2's
percentile for every active non-TF program (activity SD ≥ 0.2), IFN programs
coral; their median rank among 113–114 programs is 6.5, 6.5 and 3 (by ρ: 22,
11, 24; best 4–6).

## Extended Data: type I vs IFN-γ association — `scripts/fig2d_epi_mean.py` -> `panels/figED_typeI.{svg,png}`

Across samples (donor × state), log2
ANTXR2 regressed on a type I-biased and an IFN-γ-biased gene-set score together,
state as covariate, donor-clustered SE; coefficient per SD of score, 95% CI. The
two scores correlate 0.6–0.9 across samples: a type I-leaning association, not a
separation. The ISGF3 / type I lean is shown by stimulation (Figure 3, S3).

## Extended Data: number of matched genes — `scripts/anchor_sensitivity.py` -> `panels/figED_anchor_sensitivity.{svg,png}`

**Title (draft).** The matched-gene percentiles do not depend on using 200
genes.

**Caption notes.** ANTXR2's percentile for every active non-TF program × state,
against its 200 matched genes (x; the method) and against 1000 (y), in
fibroblasts of IBDverse (3 states), the Gut Cell Atlas (postnatal, re-aligned)
and the dermal atlas. ρ is identical; only the reference set changes. The
length-matched pool holds 855–1,290 genes per cell type, so 1000 keeps the
length match but loses the expression match (matched genes then span about
4,000-fold in expression); most programs drift upward, which is why 200, the
closest on expression, is the conservative choice. IFN programs coral.
Spearman 0.90 / 0.73 / 0.90 in these panels; 0.73–0.99 over all cells and
datasets (summary.csv). The "all length-matched genes" run gives the same
picture.
