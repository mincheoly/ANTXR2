# Figure 3 captions (stimulation; three-figure plan, D12)

Panel titles live here, not in the panels. Figure 3 is means only: what raises
ANTXR2's level. Pastel palette (user 2026-12-01; `fig2b_landscape.py` P_*, checked
with `scripts/validate_palette.py`): states teal (light → dark), control grey,
type I interferon and the ISG score coral, IFN-γ blue, IFN-λ mustard, ANTXR2 and
human violet. Layout (`scripts/fig_assemble.py fig3`, 7.0 × 9.05 in): a study-design
illustration; b level by state | c same patient (in vivo); d by cell type, then
interferon; e cell-type-dependent | f human-only (`scripts/fig3_stim.py`; every plotted value in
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
drawn with blunted villi, immune infiltrate and interferon-high cells (violet).
Bottom, exogenous interferon in vitro: cultured cells of one donor (fibroblasts,
airway epithelium, blood cells, keratinocytes; fibroblasts from 10 species),
control vs interferon (bolt: IFN-α or -β, type I; IFN-γ, type II; IFN-λ, type
III). Each lane ends in the panels that show its data (b, c; d–f); the
read-out in every panel is ANTXR2 per donor and cell type (cells pooled),
condition vs reference (healthy, the uninflamed biopsy, or the control dish).
Marks are schematic, not data. (A shared read-out sketch on the right was
dropped, user 2026-12-01.)

## In vivo opening — `scripts/fig3_means.py`

### b — Level by state — `panels/fig3_mean_by_state.{svg,png}`

**Title (draft).** In inflamed Crohn's ileum, ANTXR2 is higher in progenitor and
villus enterocytes.

**Caption notes.** IBDverse ileum, one point per donor (≥ 20 cells): ANTXR2
pooled CP10k over the donor's cells in each absorptive-lineage population
(as in Figure 1d), healthy / CD uninflamed / CD inflamed; box + strip, log2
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

### d — By cell type, then interferon — `panels/fig3_byifn.{svg,png}`; values `tables/3d_levels.csv`

**Title (draft).** Type I interferon raises ANTXR2 modestly in fibroblasts,
monocytes and airway ciliated cells; IFN-γ does not.

**Caption notes.** Levels, not fold changes (user 2026-12-01: "show control
separately"): ANTXR2 per donor under control and interferon, each experiment on
its own axis in its own unit; grey lines join a donor's control to its
stimulated value; boxes where n ≥ 4, a median tick otherwise; "k/n" = units
above their own donor's control. Colours: control grey, type I coral, IFN-γ
blue, IFN-λ mustard. Dermal fibroblasts: Hagai 2018 bulk RNA-seq, IFN-β 8 h, 6
donor pairs, CPM: control 118 → 159 median (6 of 6 up; +0.53 log2). CD14+
monocytes: Kang 2018 PBMC, IFN-β 6 h, 8 donors, pooled CP10k 0.23 → 0.31 (8 of
8; Wilcoxon p = 0.008). Airway ciliated cells, HTEC (GSE274751): 2 donors (circle,
square) × 5 time points (3–48 h) per interferon against each donor's untreated
sample (CP10k 0.089 median); IFN-α 0.137 (10 of 10), IFN-β 0.122 (10 of 10),
IFN-γ 0.091 (6 of 10), IFN-λ 0.094 (7 of 10); not independent replicates, so no
test is drawn; the IFN-γ arm was active (all cells: IRF1 +4.1, GBP1 +3.4, CXCL10
+4.0 log2). Bejjani 2026, IFN-β 1 nM 6 h, 4 donors: CP10k 0.093 → 0.177 (4 of 4).
Skin keratinocytes (Swindell 2012, GSE36287, RMA log2, probe 225524_at, 3
donors): IFN-α 2 of 3 up (mild arm, MX1 ×2.9), IFN-γ 0 of 3. For scale (not
drawn): MX1 rises +4.3 to +8.9 log2 in the same donors. Not drawn: mouse colon
organoids + IFN-γ and ileal organoids + astrovirus (mostly type III); neither
raised ANTXR2. CD14+ monocytes and Bejjani ciliated cells reappear in 3e (as
fold changes); human fibroblasts in 3f.

### e — Cell-type-dependent — `panels/fig3_celltype.{svg,png}`

**Title (draft).** The rise depends on the cell type, even within one stimulated
sample.

**Caption notes.** ANTXR2 log2 fold change, IFN-β 6 h vs control, same donor.
Blood (Kang 2018 PBMC): donors with ANTXR2 counts on both sides; CD14+ monocytes
8 of 8 up (1.57×, Wilcoxon p = 0.008), dendritic cells 5 of 5 (2.0×, t p =
0.036), FCGR3A+ monocytes 4 of 7 (0.92×), B 1 of 5, CD4 T 2 of 8 (0.78×, p =
0.055), CD8 T 1 of 5. Every cell type mounts a similar ISG response (MX1 +4.9 to
+5.9 log2), so the split is not stimulus strength. Airway (Bejjani 2026, 4
donors, 6 h): ciliated 4 of 4 (+1.1), secretory 2 of 4 (0.0). Not drawn: airway
basal cells (up in Bejjani, down in HTEC; not cited either way), suprabasal (8
UMIs per control sample), deuterosomal and ionocytes (rare).

### f — Human-only in fibroblasts — `panels/fig3_species.{svg,png}`

**Title (draft).** In fibroblasts the induction is human-only.

**Caption notes.** Left: Hagai 2018 dermal fibroblasts, IFN-β 8 h bulk, per donor
pair: human +0.53 (6 of 6), rhesus −0.10 (0 of 6), mouse −0.25 (0 of 3), rat
+0.13 (2 of 3); every species mounts the ISG response (ISG score +7.2 to +8.2).
Right: Shaw 2017, fibroblasts, type I IFN, one value per species (filled = FDR
< 0.05): human +1.13 (FDR 5e-18), the only species up; cow −0.50 (FDR 0.034);
others within ±0.33, n.s. ANTXR2 is expressed in all 10. The protein is conserved
(dN/dS 0.18–0.26, 86–91% identity): conserved sequence, unconserved regulation.
