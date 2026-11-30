# Figure 2 caption material (titles are not drawn inside panels)

Same convention as Figure 1 (user, 2026-11-23): panels carry only their letter,
axis labels and legends; titles and method notes live here. Panel order follows
global -> specific (user, 2026-11-24). Letters below use the 2026-11-24 order
(2a dataset, 2b landscape, 2c replicability, 2d-e growth axis, 2f collagen,
2g interferon), superseded by the layout in `story/STORY.md` §3 (2026-11-28).

## 2b — `scripts/fig2b_landscape.py` -> `/data/antxr2/fig2/panels/fig2b_landscape.{svg,png}`

**Title.** Across 118 programs, ANTXR2's coupling in enterocytes and fibroblasts
falls into a few broad patterns: below matched genes for growth and
biosynthesis in the crypt, above them for inflammatory signalling everywhere
except LGR5hi stem cells.

**Caption notes.**
- IBDverse ileum. Rows: every non-TF program (Hallmark 50, CytoSig 43,
  PROGENy 14, NABA matrisome 8, Bracq 2, IEG core 1). TF regulons (CollecTRI,
  482) are left out (user 2026-11-24): they outnumber the rest 4:1 and their
  labels read as single genes. Columns: the five enterocyte populations
  (crypt -> villus, as in 2d) and pooled fibroblasts, by tissue state (18
  cells). Goblet and myeloid populations are in Supplementary S2 (user
  2026-11-24). The ADAMDEC1 fibroblast subtypes are single-state and appear in
  2f. Lymphocytes not analysed.
- Colour = ANTXR2's percentile among 200 genes matched to it on genomic span,
  for that program in that cell (50 = a typical matched gene). PC1 scheme.
  Grey = program inactive in that cell (activity SD < 0.2), so no coupling is
  drawn; this is why the matrisome sets are grey in enterocytes.
- **Raw-rho version** (`/data/antxr2/fig2/panels/fig2b_landscape_rho.{svg,png}`,
  same rows): colour = ANTXR2-program correlation, limit ±0.5 (0.2% of cells
  clipped), drawn on a power curve (|rho|^1.8) so weak and moderate coupling
  stays light and strong red marks strong coupling (user 2026-11-24: the
  linear scale saturated too fast and hid the inflamed > healthy step). The
  colour bar shows the curve; the legend must say "non-linear colour scale".
  Colour map: the palette's blue ramp and a red arm built to the same
  lightness steps (OKLab), neutral grey midpoint. Trade-off: weak negatives
  render paler than on a linear scale (strong negatives stay blue).
  A strip above the heatmap gives the mean over the 5 IFN programs per column
  with values; a gutter marks the rows panels 2d-2g zoom into.
- Rows clustered on these 18 cells (Ward, masked cells as neutral, optimal
  leaf order), cut at k = 8. Clusters named from their members where a theme
  is clear, "mixed" where not. Boundaries are method-dependent (adjusted Rand
  0.32-0.58 against average/complete linkage, row-mean imputation, 75% column
  subsamples). The inflammatory core is the most stable (53-100% of member
  pairs stay together); growth & biosynthesis keeps 33-54% (it tends to split
  its core E2F / MYC / mTORC1 / DNA repair from a few cytokine sets). No result
  rests on cluster membership: 2d-2g test their programs directly.
  Reproduce: `python scripts/fig2b_landscape.py --explore` (and `--splits`).
- Cluster means (percentile − 50; crypt = the four crypt populations):
  growth & biosynthesis −34 crypt, −3 top villus, −4 fibroblasts;
  inflammatory & interferon +23, +40, +37; growth factor & TGF-β +24, +37, +3;
  mitosis & structural ECM −11, +21, −31.
- **"Mitosis & structural ECM" is a shared pattern, not a biological link.**
  The two sets stay in one cluster up to k = 11 because both sit low in
  fibroblasts and lift at top villus (and the ECM sets are masked in
  enterocytes). Say so in the legend.
- **The matrisome splits in two.** Structural ECM sits low in pooled
  fibroblasts (collagens 13th, core matrisome 15th, basement membranes 12th
  percentile, healthy) while glycoproteins, proteoglycans and secreted factors
  sit at the 70th-90th ("morphogen & secreted matrix"). Raw correlation says
  the same: structural ECM −0.15 to −0.24, glycoproteins +0.29, secreted
  factors +0.17, proteoglycans +0.11, against matched-gene means of −0.02 to
  +0.07. The ECM weak positive control passes on raw coupling (ANTXR2 tracks
  ECM glycoproteins); no collagen correlation is expected. The low collagen value
  is the pooled anti-coupling that 2f resolves as subtype mixing (COL6A1
  −0.178 pooled -> −0.087, n.s., within subtype). The legend should point to 2f.
- **LGR5hi stem is the exception for inflammatory coupling:** cluster mean 49
  / 39 / 30 percentile by state, against +23 to +40 above typical in every
  other column (taken up in 2g).
- **Why percentile, not a raw statistic** (`--compare`, `--metric`; renders in
  `/data/antxr2/fig2/panels/compare/`). From the estimator, excess = program
  activity spread x (ANTXR2 rho − mean anchor rho); the percentile ranks the
  second factor only, so it compares ANTXR2 with its matched genes on equal
  terms in every cell. excess_z ranks the same (Spearman 0.99). Excess
  (Spearman 0.94) keeps the patterns but weights each cell by how much its
  programs vary: fibroblasts and inflamed cells dominate, LGR5hi stem washes
  out. Raw rho (0.56) answers a different question -- does ANTXR2 move with
  the program at all -- with no comparison to genes of its length. The two
  registers agree for fibroblast IFN (rho 0.32, matched genes 0.03), the growth
  axis, and fibroblast structural ECM (rho −0.15 collagens, matched +0.07).
  They disagree where every gene moves with a program: in LGR5hi stem the
  matched genes sit at 0.30-0.39 for nearly every positive theme, so ANTXR2's
  IFN rho of 0.26 is below its peers (excess −0.01). A negative excess with a
  positive rho means "tracks the program, less than a typical gene of its
  length", not negative coupling (user 2026-11-24); claims must name their
  register. Re-clustering agrees with the drawn clustering at ARI 0.46 (z),
  0.27 (excess), 0.17 (rho).
- **State effects are not this panel's job.** Pooled-fibroblast IFN coupling
  (5 non-TF IFN programs) rises 0.13 -> 0.18 -> 0.23 in excess but reads
  96 -> 96 -> 99 here, and that is not only the rank's ceiling: the correlation
  contrast is flat (0.24 -> 0.22 -> 0.27) while the IFN programs' activity
  spread rises (0.52 -> 0.68 -> 0.88). In epithelium the contrast itself rises
  (top villus 0.08 -> 0.16, prog/prec crypt OLFM4lo 0.06 -> 0.21, stem MKI67
  0.00 -> 0.25).

## IFN level by column: where the one-sample signal is (2026-11-26)

Rank of the 5 non-TF IFN programs among active non-TF programs in each
column (1 = strongest), median over the 5:
- Pooled fibroblasts: raw rho 0.30-0.33 (matched genes 0.03), median rank by
  rho 11-24 of ~113 (best 4-6), by percentile 3-6.5; the same in all three
  states. This is the robust one-sample IFN result, in both registers.
- Epithelium (stem MKI67, prog/prec crypt OLFM4lo, top villus): IFN
  percentiles 86-99 look high, but 16-52% of *all* programs sit at >= 90th
  percentile in those columns (46-52% in inflamed tissue; 15-19% in
  fibroblasts), so IFN is not distinctive there (median
  percentile rank 12-45, raw-rho rank 46-61 of ~100). LGR5hi stem: below
  peers (percentile 18-33). Prog crypt OLFM4hi: middling.
- So the 2b title's "above matched genes for inflammatory signalling
  everywhere except LGR5hi stem cells" overstates the epithelial part: there,
  ANTXR2 sits above the 90th percentile for a sixth to half of the library.

## 2g — open issue raised by the 2b metric comparison

2g plots excess and says IFN coupling rises with inflammation "in every
population". In fibroblasts that rise is the IFN programs varying more in
inflamed tissue, with ANTXR2 tracking them no more tightly (correlation
contrast 0.24 -> 0.27); in epithelium the contrast itself rises 2-100x. The 2g
legend needs to say which, or 2g should show both factors.

**Without peer genes** (`scripts/fig2g_ifn_registers.py`, 5 non-TF IFN
programs, median raw rho healthy -> CD inflamed; peers' rho in brackets):
stem MKI67 0.08 -> 0.27 (0.08 -> 0.03); prog/prec crypt OLFM4lo 0.10 -> 0.27
(0.05 -> 0.04); top villus 0.13 -> 0.22 (0.05 -> 0.06); fibroblasts 0.32 ->
0.33 (0.03 -> 0.04); stem LGR5hi 0.26 -> 0.16 (0.30 -> 0.25); prog crypt
OLFM4hi 0.20 -> 0.12 (0.15 -> 0.07). The rise holds in raw correlation in the
same three epithelial populations where it holds against peers (4/4, 5/5, 4/5
programs at cell-bootstrap z > 2), because peers stay low and flat there.
Fibroblasts are coupled already in healthy tissue and do not rise in either
correlation register. Caveat: healthy vs inflamed are different donor groups
and the cell bootstrap does not resample donors; the only donor-bootstrap state
test on disk (fibroblasts, CD uninflamed vs inflamed) is null for all five
programs in both registers (p 0.33-0.76). The epithelial rises need the same
donor-level test before the paper claims them.

**Donor-bootstrap tests, CD inflamed − healthy** (memento compare, `--mode
donors`, 2000 draws; `/data/antxr2/fig2/runs/donor_state_tests.sh`; outputs
`test_memento/{pop}@cd_inflamed__vs__{pop}@normal.csv`). memento tests the raw
register as β (= rho x activity spread), not rho.
- stem MKI67 (7,331 cells, 44 donor groups): all five IFN programs rise in
  both registers; raw Δβ +0.07 to +0.11 (p 0.025-0.068), peer-relative Δexcess
  +0.07 to +0.11 (p 0.014-0.058). Consistent direction, nominal evidence; no
  program of 512 survives BH across the whole library (61 / 75 at p < 0.05,
  ~26 expected).
- prog/prec crypt OLFM4lo, top villus: running (lean mode, gated on RAM
  headroom; see below).
- Lean mode (`compare --lean`): one population load, no normalised copy, no
  defensive copy in size_factors, only the genes the estimate reads. Verified
  bit-identical to the full-memory run on stem MKI67 (all 600 programs, every
  column); peak RSS 5.2 -> 4.4 GB.
  Table: `/data/antxr2/fig2/tables/2b_landscape.csv` (drawn order, top -> bottom).

## S2 — goblet and myeloid landscape -> `/data/antxr2/fig2/panels/figS2_landscape_goblet_myeloid.{svg,png}`

**Title.** The program-coupling landscape in goblet and myeloid populations,
in the row order of Figure 2b.

**Caption notes.**
- Same programs, colour and masking as 2b. Columns: four goblet populations
  (MUC2 lo -> hi) and two myeloid populations (monocyte S100A8/9 is inflamed
  tissue only; macrophage CD163hi has no healthy cell), 14 cells.
- Rows, dendrogram and cluster brackets are 2b's, computed on 2b's 18 cells
  only, so the two panels can be read row for row; these columns did not
  influence the clustering. Supplement number is provisional.
  Table: `/data/antxr2/fig2/tables/S2_landscape_goblet_myeloid.csv`.

## State-change panel — `scripts/fig2_state_changes.py` -> `/data/antxr2/fig2/panels/fig2_state_changes_rho_cd_uninflamed.{svg,png}`

**Title (draft).** Which programs' coupling to ANTXR2 changes from uninflamed
to inflamed CD ileum, by cell type.

**Caption notes.**
- Test: memento donor bootstrap (2000 draws), CD inflamed − CD uninflamed, per
  population, on Δrho (the plotted quantity; memento `scale=None`), with the
  peer-relative Δ(rho − anchor rho) alongside. Each run reproduced the
  landscape's scored rho exactly. Rows: programs with BH q < 0.10 within at
  least one population (filled dot on that population's inflamed cell) or
  nominal p < 0.01 only (hollow); bold = q < 0.10 under one BH over all 621
  program x population tests. Colour = raw rho on 2b's scale.
- Counts: 33 tests pass q < 0.10 within population (26 of them in prog/prec
  crypt OLFM4lo); 5 survive the single BH over all tests (OXPHOS ↓ in
  fibroblasts; peroxisome ↓ and fatty-acid metabolism ↓ in prog/prec crypt
  OLFM4lo; WNT (PROGENy) ↓ and ECM-affiliated ↑ in top villus); 5 more at
  p < 0.01 only, ~6 expected by chance.
- In prog/prec crypt OLFM4lo the inflammatory programs rise together
  (TNF, NF-κB, IL-1α, TRAIL, TWEAK, CD40L, IL-17A, inflammatory response;
  within-population q ≈ 0.06) while metabolism and MYC fall.
- **IFN does not pass in any cell type.** Δrho, uninflamed -> inflamed:
  stem MKI67 +0.09 to +0.19 (SE 0.11-0.14, p 0.14-0.46); prog/prec crypt
  OLFM4lo +0.05 to +0.09 (p 0.14-0.26); top villus 0 to +0.03; fibroblasts
  −0.01 to +0.10 (SE 0.12-0.15); LGR5hi −0.02 to −0.08; prog crypt OLFM4hi ~0.
  The point estimates match the earlier tables; the earlier "4/4 programs
  z > 2" came from the cell bootstrap, which treats donors as fixed.
- **No pairing in IBDverse ileum:** in every epithelial population no patient
  contributes both an uninflamed and an inflamed sample (groups = replicates:
  LGR5hi 38, stem MKI67 30, prog crypt OLFM4hi 54, prog/prec 82, top villus 75
  patients); fibroblasts 1 shared of 31. Uninflamed vs inflamed is therefore a
  between-patient contrast, and stem MKI67 rests on 30 patients.
- Healthy vs inflamed on Δβ (5 of 6 populations, `--ref normal --stat beta`)
  passes all five IFN programs in prog/prec crypt OLFM4lo (q 0.001-0.009), but
  β also rises when a program merely varies more; the healthy-vs-inflamed rho
  test has not been run.

## 2b, distinguishing version — `scripts/fig2b_distinct.py` -> `/data/antxr2/fig2/panels/fig2b_distinct.{svg,png}`

User 2026-11-24: shared red blocks that do not separate cell types or states
make a boring figure; filter for significance.
- Rows (57 of 118): programs that distinguish the 18 cells (Cochran's Q on rho
  with donor-bootstrap SEs, BH q < 0.01, AND noise-corrected spread
  tau >= 0.06; significance alone keeps 101 of 118) OR change with disease
  state (ordered trend H -> U -> I, BH q < 0.01 over all program x population
  tests). 30 distinguish, 38 change with state, 11 both; indicator squares
  show which.
- Colour = rho minus the program's precision-weighted mean over the 18 cells
  (shared coupling reads neutral); the mean is the bar beside the labels.
  Dots = trend q < 0.10 within that cell type. Rows clustered on deviations.
- Inflammatory / IFN programs barely vary across cells (only 4 at tau >= 0.05,
  none at 0.06): they enter through the state criterion. IFN rows kept: IFN-γ
  (CytoSig), IFN-α response, IFN-γ response (trend in prog/prec crypt OLFM4lo,
  q 0.001-0.003 over all tests); type I IFN and JAK-STAT miss at q < 0.01.
- Height: 57 rows = 7.1 in at 0.095 in/row. Trend q < 0.001 gives 30 rows but
  drops every IFN program; an effect-size floor on the trend removes nothing
  (passing slopes are already large, median 0.067 rho/step). Open: compress
  rows, or full panel to Extended Data with a shorter main version.

## 2b, simple version — `scripts/fig2b_simple.py` -> `/data/antxr2/fig2/panels/fig2b_simple.{svg,png}`

User 2026-11-24: the distinguishing version got too complicated; keep two ideas.
- Columns: 6 populations (5 enterocyte + pooled fibroblasts) x 3 tissue states
  (healthy, CD uninflamed, CD inflamed) = 18 columns.
- Rows (38 of 118): programs whose ANTXR2 coupling changes with disease state
  in at least one population (ordered trend healthy -> uninflamed -> inflamed,
  donor bootstrap, BH q < 0.01 over all program x population tests).
- Colour: rho minus the program's plain average across the 18 columns; the
  average is the bar beside the label. Dots: populations where the trend is
  significant (q < 0.10 within population), on the inflamed column.
- Not shown: programs that separate populations without changing with state
  (mainly the growth axis, which has its own panel). Height 5.5 in.
- Row order (user 2026-11-26: clustering across all 38 rows scattered the
  themes): rows grouped by 2b's themes in 2b's top-to-bottom order (the two
  "mixed" clusters merged, placed last), Ward + optimal leaf order within each
  group, one bracket per group. Groups: inflammatory & interferon 11, growth
  factor & TGF-β 10, morphogen & secreted matrix 6, energy metabolism 1,
  mitosis & structural ECM 2, growth & biosynthesis 3, mixed 5.
- Row-centred, not column-centred (2026-11-26): over the 38 x 18 matrix, rows
  carry 85% of the variance of rho, columns 3%, program x column 12%; column
  centring would leave the shared-coupling blocks, and row centring keeps every
  within-row state difference intact, so dots and colour agree. Column means of
  rho over all 118 programs do rise with inflammation in stem MKI67 (0.09 ->
  0.15), prog/prec crypt OLFM4lo (0.14 -> 0.19) and top villus (0.14 -> 0.18);
  not drawn (user: no extra numbers on the heatmap).

## 2b (draft 2026-11-28; redrawn 2026-11-29): fibroblast cross-dataset scatter — `scripts/fig2_fib_scatter.py` -> `/data/antxr2/fig2/panels/fig2_fib_scatter_{nontf,all}.{svg,png}`

Since 2026-11-30 this is Figure 2d, the GCA comparison alone
(`fig2_fib_scatter_gca`); the dermal atlas comparison (`fig2_fib_scatter_skin`)
goes to Extended Data, and the gene-gene heatmap is 2b (below).

**Title (draft).** Interferon programs are the extreme ANTXR2 shares across
fibroblast datasets whose profiles otherwise disagree.

**Caption notes.**
- One point per program; ANTXR2's percentile among its 200 span-matched genes
  (PC1 scheme; programs with activity SD >= 0.2). x = IBDverse ileal
  fibroblasts, mean over the states where the program is active (>= 2 of 3).
  y = Gut Cell Atlas postnatal fibroblasts counted from the re-aligned reads
  (intron-inclusive, like IBDverse; 18 donors) (left), dermal fibroblast atlas
  pooled within donor (exon-only; not re-aligned, A12) (right).
- Highlighted: the 8 interferon programs pre-specified on 2026-11-18 (hallmark
  IFN-α / IFN-γ response, CytoSig IFN1 / IFNG, PROGENy JAK-STAT, CollecTRI IRF1
  / IRF2 / STAT1), not chosen from this plot. Grey labels: other programs >=
  90th in both. Shaded corner: >= 90th in both.
- Two versions (user 2026-11-28, D3): without TF regulons (113 programs scored
  in both) and with them (559 / 561). Numbers in `story/STORY.md` §3.1 and
  `/data/antxr2/fig2/tables/2_fib_scatter.csv`. Recommendation: non-TF in the
  main figure.
- The corner statistic in each panel ("rank by the lower of the two") ranks
  programs by min(x, y), i.e. how high a program sits in *both* datasets.
- Each panel prints both datasets' donor split-half reliability
  (Spearman-Brown; IBDverse 0.35–0.63 by state, GCA postnatal 0.14, dermal
  atlas 0.73), so a weak cloud correlation reads against the noise ceiling.
- Caveats to carry into the legend: programs are redundant (the IFN hits are
  largely one axis; module test in `scripts/fig2_modules.py`), so ranks are not
  independent; the dermal atlas counts exons only. Accent colour violet so it
  does not read as either arm of Figure 2's red/blue coupling scale.


## Panels drafted 2026-11-29 (layout of `story/STORY.md` §3)

### 2a — `scripts/fig2a_screen.py` -> `panels/fig2a_screen.{svg,png}`, `tables/2a_example.json`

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
2c, 2d), the same in another dataset (2d), changed with inflammation (2c). The ANTXR2 value is recomputed here and checked against the
landscape table.

### 2b (current, 2026-11-30) — `scripts/fig2b_heatmap.py` -> `panels/fig2b_heatmap.{svg,png}`, `tables/2b_heatmap_pooled.{csv,json}`

**Title (draft).** One gene at a time: ANTXR2 co-varies with two independent
programs, interferon and coagulation, and not with collagens.

**Caption notes.** Illustration, not a test (user 2026-11-30). Sits left of the
per-donor coupling panel (2c); the IBDverse × GCA scatter is 2d (user 2026-11-30: c and d swapped, global before specific). IBDverse ileum, pooled fibroblasts, the three states together (2,538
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
Why these programs (`scripts/fig2b_heatmap_search.py`, program genes only):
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

### Extended Data (was 2c) — `scripts/fig2c_fib_ifn.py` -> `panels/fig2c_fib_ifn.{svg,png}`, `tables/2c_fib_ifn.csv`

**Title (draft).** In gut fibroblasts ANTXR2 couples to interferon in every
state, in both registers.

**Caption notes.** IBDverse ileum, pooled fibroblasts. Left: ANTXR2's ρ with
the 5 non-TF IFN programs (violet) against its 200 matched genes (grey, mean ±
SD, on the ρ scale): ANTXR2 0.20–0.45 vs a median of 0.03–0.04 for the
matched genes (SD 0.10–0.16). Right: ANTXR2's
percentile for every active non-TF program (activity SD ≥ 0.2), IFN programs
violet; their median rank among 113–114 programs is 6.5, 6.5 and 3 (by ρ: 22,
11, 24; best 4–6).

### 2c (current, 2026-11-30; was 2d) — `scripts/fig2c_coupling_donors.py` -> `panels/fig2c_coupling.{svg,png}`; values `scripts/donor_ifn_coupling.py` -> `tables/2d_donor_ifn{,_mean}.csv`

**Title (draft).** In gut epithelium, ANTXR2's interferon coupling rises with
inflammation in proliferating-stem, progenitor and villus enterocytes.

**Caption notes.** IBDverse ileum. One point per donor (≥ 30 cells in the
population): ANTXR2's noise-corrected ρ with each active non-TF IFN program
minus the mean of its 200 matched genes' ρ (each estimated within that donor,
cells pooled within subtype), averaged over the programs (4-5). Box + strip;
states healthy / CD uninflamed / CD inflamed on a one-hue grey ramp. Donors per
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

### 2e (current, 2026-11-30) — `scripts/fig2f_htec.py` -> `panels/fig2e_htec.{svg,png}`, `tables/2f_htec.csv`

**Title (draft).** In airway ciliated cells, type I interferon puts ANTXR2's
IFN coupling at the top of its matched genes; IFN-γ does not (IFN-λ sits high
but is not significant).

**Caption notes.** GSE274751 (2 donors), HTEC ciliated cells, time points pooled
within donor strata. ANTXR2's percentile among its 200 matched genes for every
active non-TF program (grey) and the 5 non-TF IFN programs (violet box + points;
filled = matched-gene excess q < 0.05, BH within condition). IFN programs:
control 61st–84th (n.s.), IFN-α 91st–94th and IFN-β 95th–97th (all q < 0.03),
IFN-γ 61st–86th (n.s.), IFN-λ 82nd–97th (n.s.). Their median rank among all the
cell's programs: 33 (control), 11 (α), 11 (β), 38 (γ), 7 (λ) of 111–114.
Exon-only by decision (within-HTEC comparisons against length-matched genes).

### Superseded drafts (four-figure trial; forest plots)

### 2d — `scripts/fig2d_epi_mean.py` -> `panels/fig2d_epi_mean.{svg,png}`

**Title (draft).** In gut epithelium ANTXR2's level rises with inflammation and
tracks type I interferon across samples.

**Caption notes.** Left: 7 ileal absorptive-lineage populations, crypt →
villus; log2 ratio of donor-mean CP10k vs healthy with 95% donor-bootstrap
interval (10,000 draws); filled = q < 0.05 (BH over 7). Inflamed: up in 5 of 7
(top villus +0.67, prog/prec OLFM4lo +0.44, prog/prec OLFM4hi +0.34, prog
OLFM4int MKI67 +0.25, stem MKI67 +0.24); unchanged LGR5hi stem and prog crypt
OLFM4hi; uninflamed: nothing. Right: across donor × state samples, log2 ANTXR2
on a type I-biased and an IFN-γ-biased score together (state covariate,
donor-clustered SE), coefficient per SD with 95% CI; filled = p < 0.05. The two
scores correlate 0.6–0.9, so this is a type I-leaning association.

### 2e — `scripts/fig2e_inflammation.py` -> `panels/fig2e_inflammation.{svg,png}`, `tables/2e_ifn_coupling_IH.csv`

**Title (draft).** With inflammation, ANTXR2's interferon coupling rises in
progenitor, proliferating-stem and villus enterocytes, and its level rises
within the same patient.

**Caption notes.** Left: change in ρ with each of the 5 IFN programs, CD
inflamed − healthy (memento, donor bootstrap, three-state run); 95% interval
from the two states' SEs; filled = q < 0.10, one BH over all 603 active non-TF
program × population tests (prog/prec OLFM4lo 4 of 5, top villus 3 of 5, stem
MKI67 2 of 4). Right: same patient, inflamed vs neighbouring uninflamed biopsy,
epithelium, one value per patient; ANTXR2 (black) up in 12 of 15 (mean +0.55
log2, Wilcoxon p = 0.002); ISG score (hollow violet) up in 14 of 15. Martin from
re-aligned reads; Kong and Parikh from released counts (within-patient ratio).

### 2f — `scripts/fig2f_htec.py` -> `panels/fig2f_htec.{svg,png}`, `tables/2f_htec.csv`

**Title (draft).** In airway ciliated cells, ANTXR2's interferon coupling rises
to the top of the cell's programs under type I IFN.

**Caption notes.** HTEC (GSE274751, 2 donors), ciliated cells; same layout as
2c (right). IFN programs filled = matched-gene excess q < 0.05: all 5 under
IFN-α (q 0.009–0.029) and IFN-β (q < 0.001); none under control, IFN-γ or
IFN-λ (λ sits high, 82nd–97th, but n.s.). Median rank of the IFN programs: 33
(control), 11 (α), 11 (β), 38 (γ), 7 (λ) of 111–114. Exon-only by decision
(within-HTEC comparisons against length-matched genes).


## Extended Data: type I vs IFN-γ association — `scripts/fig2d_epi_mean.py` -> `panels/figED_typeI.{svg,png}`

Was 3d (user 2026-11-30: Extended Data). Across samples (donor × state), log2
ANTXR2 regressed on a type I-biased and an IFN-γ-biased gene-set score together,
state as covariate, donor-clustered SE; coefficient per SD of score, 95% CI. The
two scores correlate 0.6–0.9 across samples: a type I-leaning association, not a
separation. Type I specificity is shown by stimulation (Figure 3).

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
closest on expression, is the conservative choice. IFN programs violet.
Spearman 0.90 / 0.73 / 0.90 in these panels; 0.73–0.99 over all cells and
datasets (summary.csv). The "all length-matched genes" run gives the same
picture.
