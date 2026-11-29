# Figure 1 caption material (titles are not drawn inside panels)

User, 2026-11-23: panels carry no in-figure titles or subtitles; titles and
method notes live here and go into the figure captions. Panels keep only their
letter, axis labels and legends.

## 1a — `scripts/fig1a_dots.py` -> `panels/fig1a_dots.{svg,png}`

**Title.** ANTXR2 is detected in every tissue and cell group, and its level
varies 5- to 125-fold between tissues.

**Caption notes.**
- Tabula Sapiens 10x 3′ v3, 28 tissues × 6 cell groups; donor-equal weight;
  groups need >= 20 cells per donor; hollow dots = a single donor.
- Dot size = fraction of cells with >= 1 ANTXR2 UMI. Colour = log mean CP10k,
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
  (median organ 16.3; no median line is drawn).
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
- Fold labels: gingiva 3.7×, skin 2.4× the median organ (median 16.3).
- Red = HFS involvement fixed a priori (skin, gingiva / oral mucosa, small and
  large intestine). The ratio tracks the skin and gum involvement, not the
  intestinal one; intestines stay red on purpose (honest reading).
- The panel claims consistency with known HFS biology only, not collagen biology
  (user). ANTXR2 alone ranks the HFS tissues low (skin 15/17 in Tabula Sapiens,
  gingiva 6/6 in GCA); COL6/ANTXR2 ranks both first within each atlas.

## 1c — `scripts/fig1cd_row.py` -> `panels/fig1cd.{svg,png}` (left half; 1c and 1d share a row)

**Title.** The gut dataset used for co-expression: IBDverse, 1.85 M cells from
ileum, rectum and blood of 422 donors.

**Caption notes.**
- Published IBDverse UMAP, coloured by the authors' cell categories. In-scope
  groups (stem, enterocyte, colonocyte, secretory, mesenchymal, myeloid) in
  colour; T/ILC, B and plasma cells in grey (lymphocytes are not analysed).
- Counts: stem 110k, enterocyte 181k, colonocyte 244k, secretory 227k,
  mesenchymal 15k, myeloid 202k; T, B and plasma 875k.
- Mesenchymal cells are only ~0.8% of the atlas, which is why the fibroblast
  arm is replicated where fibroblasts are plentiful (dermal atlas; and the GCA
  re-alignment).

## 1d — `scripts/fig1cd_row.py` -> `panels/fig1cd.{svg,png}` (right half, two sub-panels)

**Title.** ANTXR2 is lowest in the most proliferative crypt populations and
highest in differentiated absorptive cells, in both intestines.

**Caption notes.**
- Two sub-panels on one y-axis: small intestine (IBDverse ileum) and large
  intestine (IBDverse rectum). No pooling and no connecting line (user
  2026-11-23): each author population of the absorptive / colonocyte lineage
  with >= 4,000 cells is its own box under its own author label. Labels drop the
  "Enterocyte " / "Colonocyte " prefix. Rectum is healthy donors only, hence one box
  per population there.
- Ordering rule (stated so it is not a judgement call): stem first (highest
  LGR5), then proliferative populations by MKI67+ fraction descending, then
  post-mitotic ones by maturation marker — FABP6 then APOA4 in ileum, KRT20 /
  CEACAM5 in rectum. BEST4 cells are excluded from both: a separate lineage,
  not a step on this axis.
- Box = IQR over donors, line = median, whiskers = 5th–95th centile, no
  outlier dots. Tissue states (Healthy / CD uninflamed / CD inflamed; "healthy" rather than the atlas's "normal", user 2026-11-23) are an ordinal grey ramp, keyed inside the ileum
  sub-panel (user 2026-11-23: legend inside the plot, not below it). One donor value = pooled CP10k over that donor's cells in the
  population (>= 20 cells). 16–264 donors per box.
  Table: `/data/antxr2/fig1/tables/1d_crypt_villus.csv`.
- Ileum, healthy medians: stem OLFM4lo LGR5hi 0.52; stem MKI67 0.29; prog
  OLFM4int MKI67 0.42; prog crypt OLFM4hi 0.33; prog/prec crypt OLFM4hi 0.90;
  prog/prec crypt OLFM4lo 0.83; top villus 0.84. The low boxes are the two most
  proliferative populations (97% and 45% MKI67+); the level is a property of
  the population, not of division — within each one, cycling and non-cycling
  cells match (LGR5hi 0.53 vs 0.52; prog crypt OLFM4hi non-cycling 0.36).
- Rectum, healthy medians: stem LGR5lo 0.47; prog OLFM4hi MKI67hi 0.45; prog
  OLFM4lo MKI67lo 0.81; prog OLFM4lo 0.42; RBFOX1 0.94; CEACAM7lo KRT20lo 1.41;
  CEACAM7hi KRT20hi 1.88. The rise with differentiation replicates and is larger
  (~4x crypt to mature, against ~1.6x in ileum). The small-intestinal dip below
  the stem level does not replicate: colonic stem and its most proliferative
  population are equal (0.47 vs 0.45).
- Inflammation (ileum) raises the differentiated end and widens the donor
  spread (top villus: inflamed median 1.14, IQR 0.89–1.73, against healthy 0.84,
  IQR 0.73–0.95); the crypt boxes are unchanged across states.
- Two populations break a clean monotone reading and are shown rather than
  hidden. (i) Ileal "prog/prec crypt OLFM4hi" is high (0.90) despite LGR5 3.32
  and only 23% cycling. (ii) Colonic "prog OLFM4lo MKI67lo" is high (0.81)
  although 81% of its cells are MKI67+, i.e. its name and markers disagree.
- Colonocyte RBFOX1 (93k cells, median 0.94) is the largest rectal population
  and sits between precursor and surface colonocytes on every marker (OLFM4
  0.54 but KRT20 0.04, CEACAM5 0.98), in all 268 donors at ~21% of rectal
  epithelium, cleanly epithelial (EPCAM 11.6, PTPRC 0) with normal depth and
  mitochondrial fraction. Caveat: RBFOX1 is a ~1.7 Mb gene and IBDverse counts
  introns, so a cluster named for it may be partly defined by intronic signal;
  the gene is not in the 62-gene panel, so this is unverified here.
- No LGR5hi colonic stem population exists in IBDverse (crypt base is
  "Colonocyte stem LGR5lo", LGR5 1.97 CP10k / 60% detected against ileal 6.03 /
  89%). Splitting it on LGR5 detection within UMI quartiles does not change
  ANTXR2 (LGR5+/LGR5- ratio 0.93 colon, 1.11 ileal stem, 0.87 ileal TA):
  ANTXR2 tracks population, not LGR5 status.
- Raw ANTXR2 means here; the matched-gene version (excess over span-matched
  genes, −0.80 to −0.96 log2 in the proliferative populations, +0.63 to +1.53
  in differentiated enterocytes) and the within-population maturation test are
  the 2a material (`landscape/differentiation/{ladder,within}.csv`).

## S1 — `scripts/fig1_s1_calibration.py` -> `panels/figS1_calibration.{svg,png}`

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

## Open
- 1a body-wide label placement and the old `fig1_panels.py` assembled Figure 1
  (panels a–e from 2026-11-22) still carry in-panel titles; they predate the
  redesign and will be replaced as panels are rebuilt.
