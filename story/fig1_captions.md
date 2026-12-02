# Figure 1 caption material (titles are not drawn inside panels)

User, 2026-11-23: panels carry no in-figure titles or subtitles; titles and
method notes live here and go into the figure captions. Panels keep only their
letter, axis labels and legends.

Figure 1 is 1a and 1b (`scripts/fig1_assemble.py`); S1 is Extended Data. The
old 1c–d captions are in `notes/history/fig1_caption_drafts.md`.

## 1a — `scripts/fig1a_dots.py` -> `panels/fig1a_dots.{svg,png}`

**Title.** ANTXR2 is detected in every tissue and cell group, and its level
varies 5- to 125-fold between tissues.

**Caption notes.**
- Tabula Sapiens 10x 3′ v3, 28 tissues × 6 cell groups; donor-equal weight;
  groups need >= 20 cells per donor; hollow dots = a single donor.
- Dot size = fraction of cells with >= 1 ANTXR2 UMI. Colour (the ANTXR2 ramp,
  lilac → deep purple) = log mean CP10k,
  min-max scaled within each cell group (lowest to highest tissue), so
  comparisons stay within one cell group on one platform and the counting-mode
  effect cancels. Neural: only three tissues.
- Within-group range across tissues: stromal, endothelial, myeloid, lymphoid
  5–12-fold; neural 14-fold; epithelial 125-fold (prostate high, ear low).
- Bold = HFS involvement fixed a priori (skin, intestine). Gingiva, the oral HFS
  site, is not sampled in Tabula Sapiens; it appears in 1b (GCA oral mucosa).
  Tongue is not an HFS site and is not highlighted.
- Body-wide and blood/immune tissues are linked from the bracket under the feet.

## 1b — `scripts/fig1b_collagen.py` -> `panels/fig1b_collagen.{svg,png}`

**Title.** Gingiva and skin fibroblasts carry the most collagen VI per ANTXR2,
consistent with HFS skin and gum pathology.

**Caption notes.**
- One slot per organ = mean over datasets of donor-equal dataset means
  (geometric for the ratio); 95% CI from resampling donors within each dataset
  (2,000 draws); capped bars. Fold labels on COL6/ANTXR2 = organ / median organ
  (median organ 16.4; no median line is drawn).
- COL6/ANTXR2 = (COL6A1+COL6A2+COL6A3) / ANTXR2, per-donor pooled UMI ratio.
- All values on the intron-inclusive scale. GCA small-intestine fibroblasts
  (5 of 7 donors) and one gingiva donor (GSM5005046, 1 of 24) use their own
  re-aligned intron-inclusive counts (STARsolo GeneFull_Ex50pAS). Data not
  re-aligned (the other GCA donors and organs, dermal atlas; raw reads mostly
  public) are converted donor by donor with factors measured on the
  re-aligned reads, matched to chemistry (median over re-aligned fibroblast
  libraries; ANTXR2 +0.61 / +0.73 / +0.26 log2 for 3′ v2 / 3′ v3 / 5′, from
  46 / 3 / 15 libraries; COL6A1–3 −0.04 to −0.50) and shown as hollow source
  dots (an organ's dot is hollow when most of its donors are converted).
- Fold labels: gingiva 3.7×, skin 2.4× the median organ (median 16.4).
- Black (bold label) = HFS involvement fixed a priori (skin, gingiva / oral
  mucosa, small and large intestine); other organs grey. The ratio tracks the
  skin and gum involvement, not the intestinal one; intestines stay black on
  purpose (honest reading).
- Skeletal muscle = Tabula Sapiens muscle "mesenchymal stem cell": the
  muscle's interstitial fibroblasts (fibro-adipogenic progenitors; PDGFRA in
  92% of cells, DCN in 100%), abdominal wall and pelvic diaphragm, 5 donors.
  Tabula Sapiens names no muscle population "fibroblast". Not highlighted:
  contractures are a core HFS feature, but which fibroblasts cause them is
  not known (D15).
- The panel claims consistency with known HFS biology only, not collagen biology
  (user). ANTXR2 alone ranks the HFS tissues low (skin 15/18 in Tabula Sapiens,
  gingiva 6/6 in GCA); COL6/ANTXR2 ranks both first within each atlas.

## S1 (Extended Data) — `scripts/fig1_s1_calibration.py` -> `panels/figS1_calibration.{svg,png}`

**Title.** Counting intronic reads shifts genes by genomic length and cell type;
the measured shifts explain the cross-atlas differences.

**Caption notes.** Rebuilt 2026-11-29 on the full re-alignment (122 GCA
libraries; factors from 103). (a) Same reads counted with STARsolo Gene vs
GeneFull_Ex50pAS: the shift tracks genomic span (fibroblasts, 55 3′ v2
libraries, ρ 0.81). (b) ANTXR2's shift per library: epithelium +1.15 vs
fibroblasts +0.61 (3′ v2 medians), so exon-only data under-represent epithelial
ANTXR2 relative to fibroblast; 5′ chemistries shift less. (c) Chemistry-matched
factors predict TS / GCA 3′ v2 fibroblast ratios (ρ 0.64, slope 1.10).
(d) Correction removes most of the length trend; ANTXR2 keeps a residual of
+0.7 to +1.8 log2 (3′ v2) that the factors do not explain, so absolute levels
stay within-class only. 3′ v3 factors rest on 2 libraries (indicative).
