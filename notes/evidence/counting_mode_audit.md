# Counting-mode audit (2026-11-29)

Rule (user, 2026-11-29; memory `realigned-data-only`): every analysis uses
intron-inclusive counts where they exist. Released exon-only counts are allowed
only where no raw reads are public, with a data-source note.

Classes: **a** compliant · **b** re-aligned reads exist but released counts were
used (rerun) · **c** raw reads public, not yet re-aligned (new alignment) · **d**
no public reads (exon-only allowed). **a\*** exon-only accepted by decision
(within-experiment or within-patient ratio, or within-dataset comparisons
against length-matched genes; reasons in `story/DECISIONS.md` D6 and
`stimulation.md`; exceptions approved by the user 2026-11-29).

Section numbers and panel letters below are those of the story on 2026-11-29: §3.1 is now
`fibroblasts.md`, §3.2-3.3 `epithelium.md`, §3.4 `growth_axis_bracq.md`, §4
`stimulation.md` and `mechanism.md`; old 2f (HTEC coupling) is now 2e.

## 1. What was re-aligned

Scope of the queue (`gca_realign_manifest.py`, list built in session 01e7b3bf):
`libraries_inscope.csv` = Gut Cell Atlas Extended+ libraries with
`organ_groups == "Small_intestine"`, donors used by the GCA landscape, cells
`level_1_annot == Epithelial` or `level_2_annot == Fibroblast`, minus Kong 2023
and the two unpublished sets. **Small intestine only**, postnatal and fetal.

| Study | Libraries in scope | Re-aligned (npz) | Healthy-reference cells counted (Fig 1 table) | Not re-aligned, why |
|---|---|---|---|---|
| Elmentaite 2021 | 79 | 79 | 31 libs / 33.0k postnatal; 41 / 79.3k fetal | — |
| Martin 2019 | 22 | 20 | 10 / 8.5k (healthy ref.); all 20 used for A1b | 2 × 10x 3′ v1 (one patient), chemistry not handled |
| Holloway 2021 | 12 | 9 | 9 / 17.2k fetal | HT-243 (archive holds a different library, `libs_excluded/README.md`); 2 fetal libs, no reads found |
| Dominguez 2022 | 6 | 6 | 6 / 5.1k | — |
| Yu 2021 | 5 | 5 | 2 / 4.2k postnatal; 3 / 6.6k fetal | — |
| Wang 2020 | 2 | 2 | 2 / 8.1k | — |
| He 2020 | 1 | 1 | 1 / 3.3k | — |
| Fitzpatrick 2023 | 8 | 0 | — | 10x 5′ v1 duodenum, 2.3k cells; no public reads found |
| Jaeger 2021, Li 2019 | 6 | 0 | — | 43 cells in total; dropped |
| **Total** | 141 | **122** | 165k (105 libraries with healthy-reference cells; 172k / 106 with the gingiva library) | |

Outside the queue: one gingiva library, GSM5005046 (Williams 2021, 3′ v3,
donor D71, 6.9k cells), re-aligned as a pre-queue test (`realign/out/`). It
fed the 3′ v3 factor; since this audit it also replaces its released counts in
1b (`fig1_realigned_cells.py` PRE_QUEUE).

Nothing else was re-aligned: no other GCA organ, and none of the dermal atlas,
HTEC, Kang, Bejjani, Hagai, Shaw, keratinocyte, organoid or Triana data.

## 2. Analyses

| Analysis | Script | Data | Counting | Class | Action |
|---|---|---|---|---|---|
| 1a TS dot plot, 140 / 153 cell types | `fig1a_dots.py`, `fig1_tables.fig1a` | Tabula Sapiens | intron | a | — |
| (1a printout: TS vs GCA rank agreement) | `fig1_tables.fig1a` | released GCA, all organs | exon | not cited | none unless cited |
| 1b fibroblasts by organ: TS, IBDverse | `fig1b_collagen.py` | TS, IBDverse | intron | a | — |
| 1b: GCA small intestine (5 of 7 donors) | same | re-aligned npz | intron | a | — |
| 1b: GCA gingiva donor D71 | same | re-aligned Solo.out | intron | was **b** | **fixed**: now re-aligned (gingiva 60.2 → 60.9) |
| 1b: other GCA organs / donors | same | released + chemistry factors | exon, converted | **c** | A12 (~121 libs, ~5 TB) |
| 1b: dermal atlas | same | released + factors | exon, converted | **c** | A12 |
| D4 within-atlas ranks (GCA) | `fig1b_collagen.py --within` | as 1b | intron scale | was **b** (all released) | **fixed**: gingiva 2.6×, SI 1.00× (4 of 6) |
| D4 (TS) | same | TS | intron | a | reproduces 2.5× / 0.94× / 0.58× |
| S1 calibration | `fig1_s1_calibration.py` | re-aligned GCA, both modes | method | a | — |
| 1d gut MRC2 table | `fig1_tables.fig1d` | released GCA SI / LI + IBDverse | mixed | not cited (MRC2 dropped) | none unless revived |
| §3.4 mean level, colon ladder, 2a UMAP | `fig1cd_row.py` | IBDverse | intron | a | — |
| 2b scatter, IBDverse × GCA | `fig2_fib_scatter.py` | `landscape_ref`, `landscape_gca_re_ref` | intron | a | — |
| 2b scatter, skin panel; §3.1 skin bullet | same, `landscape_skin_ref` | dermal atlas | exon | **c** | A12 |
| Module test | `fig2_modules.py` | IBDverse, GCA re, skin | intron (skin exon) | a (skin arm c) | — |
| Reliability 0.14 / 0.47 | `program_landscape_ref_donor_split.py` | `landscape_gca_re_ref` | intron | a | — |
| Within-cell rank (GCA 96th) | `shared_axis.py rank` | IBDverse, GCA re, skin | intron (skin exon) | a; table also listed GCA released | **fixed**: released rows removed |
| Composition-axis strata, peer-relative | `shared_axis.py strat / peer` | IBDverse | intron | a | — |
| ECM-role control genes | `program_landscape_ref_controls.py` | IBDverse, skin | intron / exon | a (skin arm c) | — |
| Immune-contamination controls | PC § | IBDverse | intron | a | — |
| 2c IFN level, three states | landscape tables | IBDverse | intron | a | — |
| 2d type I vs γ across samples | `program_ifn_type_split.py` | IBDverse | intron | a | — |
| 2d mean by state | `mean_by_state.py` | IBDverse | intron | a | — |
| 2e coupling by state, trend | memento `anova`, `fig2_state_changes.py`, `fig2b_simple.py` | IBDverse | intron | a | — |
| A1b: Martin | `a1b_paired.py` | re-aligned npz | intron | a; outputs also held released and exon re-count rows | **fixed**: those rows removed; numbers unchanged |
| A1b: Kong 2023 | same | released | exon | d | — |
| A1b: Parikh 2019 | same | released | exon | a\* exception (reads public, GSE116222, ~61 GB; within-patient ratio) | STORY corrected; not re-aligned (user) |
| A8 growth tertiles / partial | `bracq_tests.py growth` | IBDverse | intron | a | — |
| A9 Bracq tests 1–5, 7 | `bracq_tests.py`, memento | IBDverse | intron | a | — |
| A9b fetal | `bracq_tests.py fetal*` | re-aligned npz | intron | a | — |
| Growth ladder | `program_landscape_differentiation.py` | IBDverse; `landscape_gca_re` | intron | a | — |
| Growth tilt, GCA TA | `program_landscape_cycling.py` | IBDverse; `landscape_gca_re_ref` | intron | a | — |
| 2f / §3.3 HTEC coupling | `htec_epithelium.py`, `program_htec_ifn.py couple` | GSE274751 counts | exon | a\* exception (reads public, ~640 GB; claims within HTEC vs length-matched genes) | not re-aligned (user) |
| §3.3 keratinocytes | `keratinocyte_ifn.py` | GSE36287 arrays | arrays | d (no reads) | — |
| 3a/3b/3e Hagai bulk, dsRNA; Shaw | `program_ifn_type_split.py` | E-MTAB-5919 / 5988-9 / 7051 counts; Shaw tables | exon | a\* | — |
| 3c/3d Kang PBMC | `kang_pbmc_ifnb.py` | GSE96583 (43 GB raw) | exon | a\* | — |
| 3a/3c HTEC means | `program_htec_ifn.py mean` | GSE274751 | exon | a\* | — |
| 3a/3d Bejjani airway | `hae_ifn.py` | GSE330155 pseudobulk (170 GB raw) | exon | a\* | — |
| 3c mouse organoids IFN-γ; Triana | `program_organoid_ifng.py`, `triana_organoids.py` | GSE255366, GSE171620 | exon | a\* | — |
| Mechanism (ED): TF mRNA across cell types | `mechanism_tf.py`, `mechanism_nonstat_tf.py` | Kang, HTEC, Bejjani | exon | a\* with caveat: compares a gene across cell types, where the intron factor differs by cell type (S1); negative ED result | — |
| Mechanism (ED): ATAC, ChIP, motifs | `mechanism_*.py` | chromatin data | n/a | n/a | — |

## 3. Owed re-alignment (A12; nothing started, user decision first)

Parikh 2019 (9 runs, ~61 GB) and HTEC (84 runs, ~640 GB) were sized and then
dropped (user, 2026-11-29: "I wouldn't chase this"); both are exceptions above.

| Target | Feeds | Libraries / runs | Raw size (est.) | Time on the existing queue |
|---|---|---|---|---|
| GCA adult fibroblast-holding libraries in large intestine, stomach, oesophagus, oral mucosa, salivary gland (donors with ≥ 20 fibroblasts) | 1b, D4 | ~121 public (13 studies; 62 × 3′ v2, 38 × 5′ v2, 18 × 3′ v3, 3 × 5′ He 2020) | ~5 TB (3′ v2 ~37 GB, 3′ v3 ~87, 5′ ~22 per library, from the first queue's medians) | ~6–8 days (the first queue: 121 libraries, 4.0 TB, 6 days). Some studies may turn out to be controlled access (e.g. Lee 2020, Madissoon 2019); a manifest pass settles that before any download. /data has 208 GB free, so files must stream through as before |
| Dermal fibroblast atlas | 1b skin, 2b, §3.1 | 21 studies, ~190 samples; 10x 3′ v1–v3, 5′, MARS-seq, Seq-Well | several TB | weeks: per-chemistry pipelines; several studies' access unverified. Alternative: Tabula Sapiens fibroblasts (intron-inclusive already) as the second non-gut dataset |
