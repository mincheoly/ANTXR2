# Figure 3 captions (stimulation; three-figure plan, D12)

Panel titles live here, not in the panels. Figure 3 is means only: what raises
ANTXR2's level. Colours follow the paper palette (`scripts/palette.py`, one colour
per meaning in every figure; D16): states teal (light → dark), control grey,
type I interferon and the ISG score coral, IFN-γ blue, IFN-λ mustard, ANTXR2
(and the human points in 3f) purple. Layout (`scripts/fig_assemble.py fig3`, 7.0 × 9.0 in): a study-design
illustration; b level by state | c same patient (in vivo); d cultured cells, by
cell type then interferon; e blood cells of one pool | f human-only
(`scripts/fig3_stim.py`; every plotted value in
`/data/antxr2/fig2/tables/3_stim.csv`). Box + strip, one point per donor (or
donor × time); "k/n" above a box = units with ANTXR2 up.

## a — Study design — `scripts/fig3a_setup.py` -> `panels/fig3a_setup.{svg,png}`

**Title (draft).** Two ways to change interferon tone: disease state in vivo and
interferon added in vitro, read out the same way.

**Caption notes.** Illustration (user 2026-12-01: more graphics for disease and
stimulation, no explanatory half; style after published study-design panels:
Martin et al. 2019 Fig. 1A, IBDverse Fig. 1a, Kang et al. 2018, Hagai et al.
2018 Fig. 1a). Top, physiologic state in vivo: ileal biopsies from healthy
donors and Crohn's patients, uninflamed and inflamed (in the paired cohorts both
from the same patient; IBDverse biopsies are unpaired); the inflamed mucosa is
drawn with blunted villi, immune infiltrate and interferon-high cells (coral).
Bottom, exogenous interferon in vitro: cultured cells of one donor (fibroblasts,
airway epithelium, blood cells, keratinocytes; fibroblasts from 10 species),
control vs interferon (bolt: IFN-α or -β, type I; IFN-γ, type II; IFN-λ, type
III). Each lane ends in the panels that show its data (b, c; d–f); the
read-out in every panel is ANTXR2 per donor and cell type (cells pooled),
condition vs reference (healthy, the uninflamed biopsy, or the control dish).
Marks are schematic, not data.

## In vivo opening — `scripts/fig3_means.py`

### b — Level by state — `panels/fig3_mean_by_state.{svg,png}`

**Title (draft).** In inflamed Crohn's ileum, ANTXR2 is higher in progenitor and
villus enterocytes.

**Caption notes.** IBDverse ileum, one point per donor (≥ 20 cells): ANTXR2
pooled CP10k over the donor's cells in each absorptive-lineage population
(`fig1cd_row.donor_values`), healthy / CD uninflamed / CD inflamed; box + strip, log2
axis. Printed: inflamed / healthy ratio of donor means, bold when q < 0.05
(donor bootstrap 10,000 draws, BH over 7 populations; `mean_by_state.py`):
LGR5hi 1.0×, stem MKI67 1.2×, prog MKI67 1.2×, prog crypt OLFM4hi 1.0×,
prog/prec OLFM4hi 1.3×, prog/prec OLFM4lo 1.4×, top villus 1.6×. Healthy vs
uninflamed: nothing (q ≥ 0.39). One donor with no ANTXR2 count is drawn at the
axis floor.

### c — Same patient — `panels/fig3_paired.{svg,png}`

**Title (draft).** Within the same patient, epithelial ANTXR2 is higher in the
inflamed biopsy, which is interferon-high.

**Caption notes.** One point per patient (15: Martin 2019 CD ileum, 4, re-aligned
reads; Kong 2023 CD ileum 6 and colon 2, Parikh 2019 UC colon 3, released counts;
both sides of a pair counted the same way). Value: log2 inflamed / neighbouring
uninflamed biopsy, mean over the patient's epithelial populations (≥ 20 cells
each side). ANTXR2 up in 12 of 15 (mean +0.55, Wilcoxon p = 0.002); ISG score
(MX1, ISG15, IFIT1, IFIT3, IFI6, IFI44L, STAT1, IRF7) up in 14 of 15. Across
patient × population the size of the ANTXR2 rise does not track the ISG rise
(Spearman 0.17), so the panel shows co-occurrence, not dependence.

## Stimulation — `scripts/fig3_stim.py`

### d — Cultured cells, by cell type then interferon — `panels/fig3_byifn.{svg,png}`; values `tables/3d_levels.csv`

**Title (draft).** Type I interferon raises ANTXR2 modestly, in some cell types
and not others; IFN-γ does not, in the epithelial cells tested.

**Caption notes.** Levels, not fold changes (user 2026-12-01): ANTXR2 per donor
under control and interferon, each experiment on its own axis in its own unit;
grey lines join a donor's control to its stimulated value; boxes where n ≥ 4, a
median tick otherwise; "k/n" = units above their own donor's control. Colours:
control grey, type I coral, IFN-γ blue, IFN-λ mustard (legend shared with 3e).
Dermal fibroblasts: Hagai 2018 bulk RNA-seq, IFN-β 8 h, 6
donor pairs, CPM 118 → 159 median (6 of 6; +0.53 log2). Airway ciliated cells,
HTEC (GSE274751): 2 donors (circle, square) × 5 time points (3–48 h) per
interferon against each donor's untreated sample (CP10k 0.089); IFN-α 0.137 (10
of 10), IFN-β 0.122 (10 of 10), IFN-γ 0.091 (6 of 10), IFN-λ 0.094 (7 of 10);
not independent replicates, no test drawn; the IFN-γ arm was active (all cells:
IRF1 +4.1, GBP1 +3.4, CXCL10 +4.0 log2). Airway epithelium, Bejjani 2026, IFN-β
1 nM 6 h, 4 donors, same cultures: ciliated 0.093 → 0.177 (4 of 4), secretory
0.065 → 0.063 (2 of 4). Skin keratinocytes (Swindell 2012, GSE36287, RMA log2,
probe 225524_at, 3 donors): IFN-α 2 of 3 up (mild arm, MX1 ×2.9), IFN-γ 0 of 3.
For scale: MX1 in the same donors, and canonical ISGs under each interferon
type, are in S3. Not drawn: mouse colon organoids + IFN-γ and ileal organoids + astrovirus (mostly
type III); neither raised ANTXR2. Human fibroblasts reappear in 3f.

### e — Blood cells of one pool — `panels/fig3_blood.{svg,png}`; values `tables/3d_levels.csv`

**Title (draft).** In the same stimulated pool, ANTXR2 rises in monocytes and
dendritic cells, not in T or B cells.

**Caption notes.** Same layout and colours as 3d. Blood cells of the same donors,
same pool and same stimulation (Kang 2018 PBMC, IFN-β 6 h; donors with ≥ 20
cells on both sides; pooled CP10k):
CD14+ monocytes 0.23 → 0.31 (8 of 8), dendritic cells 0.44 → 0.94 (5 of 5),
FCGR3A+ monocytes 0.15 → 0.14 (5 of 8), B 0.08 → 0.06 (1 of 8), CD4 T 0.38 → 0.24
(2 of 8), CD8 T 0.18 → 0.17 (2 of 7). Every blood cell type mounts a similar
interferon response (MX1 +4.9 to +5.9 log2; drawn in S3b), so the split is not
stimulus strength. NK cells not shown: 3 ANTXR2 UMIs in 897 control cells, 1
donor evaluable.

### f — Human-only in fibroblasts — `panels/fig3_species.{svg,png}`

**Title (draft).** In fibroblasts the induction is human-only.

**Caption notes.** Left: Hagai 2018 dermal fibroblasts, IFN-β 8 h bulk, per donor
pair: human +0.53 (6 of 6), rhesus −0.10 (0 of 6), mouse −0.25 (0 of 3), rat
+0.13 (2 of 3); every species mounts the ISG response (ISG score +7.2 to +8.2).
Right: Shaw 2017, fibroblasts, type I IFN, one value per species (filled = FDR
< 0.05): human +1.13 (FDR 5e-18), the only species up; cow −0.50 (FDR 0.034);
others within ±0.33, n.s. ANTXR2 is expressed in all 10. The protein is conserved
(dN/dS 0.18–0.26, 86–91% identity): conserved sequence, unconserved regulation.

## S3 (Extended Data) — `scripts/figS3_isg.py` -> `panels/figS3_isg.{svg,png}`; values `tables/S3_isg.csv`

**Title (draft).** Every interferon stimulus was active; canonical ISGs rise
tens- to hundreds-fold where ANTXR2 rises at most 2.4-fold, and equally in
cell types that do and do not raise ANTXR2.

**Caption notes.** Restored MX1 comparison (user 2026-12-02: "should be in
Figure S3 (canonical ISG expression across type 1, 2, 3 IFN)"; D17). log2 fold
change against each donor's control; boxes where n ≥ 4, a median tick
otherwise.
(a) Canonical ISGs by interferon type in the two experiments with more than one
type. Airway ciliated cells (HTEC, GSE274751; 2 donors × 5 time points, 3–48 h;
UMI-pooled CP10k per donor × stimulus × time): ISGF3 targets MX1 10.8× / 9.3×
under IFN-α / -β, 1.5× under IFN-γ, 3.7× under IFN-λ (IFIT1 15.1 / 12.0 / 1.4 /
3.9×); IFN-γ (GAF) targets rise most under IFN-γ (IRF1 5.8×, GBP1 4.8×, CIITA
6.4×); ANTXR2 1.5 / 1.4 / 1.0 / 1.0×. Skin keratinocytes (Swindell 2012,
GSE36287, arrays, 3 donors): MX1 and ISG15 rise equally under IFN-α and IFN-γ
(+1.54 / +1.39 and +1.64 / +1.54 log2, means), GAF targets under IFN-γ only
(IRF1 +6.1); ANTXR2 (probe 225524_at) +0.14 / −0.50. Colours by stimulus as in
3d.
(b) Type I only, MX1 (grey) and ANTXR2 (purple) in the same donors: dermal
fibroblasts (Hagai 2018 bulk, IFN-β 8 h, 6 pairs) MX1 +8.9 vs ANTXR2 +0.53;
blood (Kang 2018, IFN-β 6 h; donors with ≥ 20 cells and ANTXR2 detected on both
sides; one DC and one CD8 T donor lack MX1 in control and are dropped from MX1)
MX1 +4.4 to +5.8 in every cell type, ANTXR2 +0.71 (CD14+ monocytes), +1.26
(DC), +0.04 (FCGR3A+ monocytes), −0.37 (B), −0.43 (CD4 T), −0.12 (CD8 T);
airway (Bejjani 2026, IFN-β 6 h, 4 donors) ciliated MX1 +4.3 vs ANTXR2 +1.10,
secretory +5.9 vs +0.01 (medians). Exon counts throughout, as in Figure 3.
