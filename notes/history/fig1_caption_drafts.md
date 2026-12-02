# Figure 1c–d captions, folded into other figures

Figure 1c–d of the 2026-11-23 layout (`scripts/fig1cd_row.py` -> `panels/fig1cd`), moved out
of `story/fig1_captions.md` on 2026-12-02. On 2026-11-23 the user moved 1c–d to Figure 2 and
the matched-gene gradient to Extended Data; in the three-figure plan (D12) they are:
- 1c, the IBDverse UMAP: step 1 of the 2a screen diagram.
- 1d, ileum: Figure 3b, the same populations and donor values, by state.
- 1d, rectum, and the matched-gene ladder: growth-axis material, an Extended Data candidate
  (`notes/evidence/growth_axis_bracq.md`).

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
