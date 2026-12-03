# Scripts used by the current story

Every script here feeds `story/STORY.md`. Analyses outside the story are in
`archive/scripts/`. Scripts import each other by module name, so run them from
this folder (or with `PYTHONPATH=scripts`). Outputs go to `/data/antxr2/`, not
the repo.

Interpreters: the Figure 1 rebuild and the re-alignment use
`/home/ubuntu/my_python/bin/python`. The program pipeline and Figures 2–3 use
`/data/antxr2/venv/bin/python`. Memento-backed tests also need
`PYTHONPATH=/home/ubuntu/Github/memento-program-correlation`.

## Figure 1 (`/data/antxr2/fig1/`)

| Script | Makes |
|---|---|
| `fig1_extract.py` | per-cell counts for a gene panel, streamed from each atlas h5ad -> `cells/` |
| `fig1_realigned_cells.py` | the same per-cell table from the re-aligned GCA reads (intron-inclusive `gca_realigned`, exon-only `gca_realigned_exon`); queue npz plus the pre-queue gingiva library GSM5005046 |
| `fig1_aggregate.py` | donor × cell-type units -> `donor_units.parquet` |
| `fig1_tables.py` | tables (platform test, 1a, 1b/c, gut MRC2) and the chemistry-matched intron-counting factors (`factor_table`); also a library |
| `fig1_panels.py` | shared style, `save()` (SVG + PNG), panel letters. Its own `main()` is the superseded a–e layout |
| `fig1a_dots.py` | 1a: body pictogram + tissue × cell-group dot plot |
| `fig1b_collagen.py` | 1b: fibroblast ANTXR2 and COL6/ANTXR2 by organ; `--within` gives the D4 within-atlas ranks (`tables/1b_within_atlas.csv`) |
| `fig1cd_row.py` | the old 1c–d row (IBDverse UMAP + crypt-to-surface boxes), now not in Figure 1; its `donor_values()` feeds 3b, the rectum boxes are an Extended Data candidate |
| `fig1_s1_calibration.py` | S1: counting-mode calibration |
| `fig1_assemble.py` | stacks panel SVGs into `panels/fig1.{svg,png}` (rows 1a, 1b; `FIG1_ROWS` to change) |

Which counts each analysis reads, and what is still exon-only: `notes/evidence/counting_mode_audit.md`.

Captions and method notes: `story/fig1_captions.md`; build history:
`notes/history/fig1_rebuild.md`.

## GCA re-alignment: intron-inclusive counts (`/data/antxr2/realign/`)

`gca_realign_manifest.py` (library list) -> `gca_realign_queue.py` (download +
STARsolo; was running on 2026-11-28, don't move or edit it while it runs) with
`fetch_parallel.py` (chunked download, MD5) and the `gca_realign.sh` recipe.
Then `gca_realign_check.py`, `gca_realign_validate.py` (exon-only re-count vs
released counts) and `gca_realign_factors.py` (per-gene intron factors used by
Figure 1).

## Program co-expression pipeline (Figure 2 inputs; `/data/antxr2/program_coexpr/`)

How to run it on a new host: `notes/history/planning_summaries/program_coexpression.md`,
section "Running it".

| Script | Role |
|---|---|
| `program_config.py` | settings (`ANTXR2_ROOT`, `ANTXR2_LANDSCAPE`, `ANTXR2_LANDSCAPE_RUN`) |
| `program_genesets.py` | builds `genesets/programs_long.csv` |
| `program_extract.py`, `fib_cell_extract.py` | per-source cell extracts |
| `program_extract_realigned.py` | GCA landscape cells from the re-aligned reads (`ANTXR2_LANDSCAPE=gca_re` -> `landscape_gca_re_ref`) |
| `gene_span.py` | genomic spans (anchors are span-matched) |
| `program_scores.py` | the coupling estimator |
| `program_landscape.py`, `program_landscape_ref.py` | landscape -> `output/landscape_ref*/coupling.csv` (IBDverse, GCA, skin) |
| `program_landscape_ref_memento.py` | memento adapter: `estimate`, `compare`, `anova`, `genes` -> `<run>/test_memento/` |
| `program_landscape_ref_controls.py` | ECM-role control genes against their own anchors |
| `program_landscape_ref_donor_split.py` | donor split-half reliability |
| `program_landscape_ref_scatter.py` | cross-dataset scatter (starting point for story A2) |
| `anchor_sensitivity.py` | the landscape scoring rerun with 1000 and all length-matched genes in isolated directories, percentiles compared with the 200-gene method; Extended Data panel |

## Figure 2 (`/data/antxr2/fig2/`)

| Script | Makes |
|---|---|
| `fig2b_landscape.py` | 118-program percentile landscape + goblet/myeloid supplement (Extended Data candidates); also holds the shared style for Figures 2–3 (rcParams, box(), strip()), the population list and the 2c diverging map; role colours come from `palette.py` |
| `fig2b_simple.py` | state-trend panel: programs with a healthy -> uninflamed -> inflamed trend, row-centred ρ, grouped by theme (superseded draft; caption in `notes/history/fig2_caption_drafts.md`) |
| `fig2b_distinct.py` | the "distinguishing" variant; its `load()` supplies ρ and the trend tests to `fig2b_simple.py` |
| `fig2_state_changes.py` | uninflamed vs inflamed tests and panel; also `display_name()` and `bh()` |
| `fig2_anova_summary.py` | power of omnibus / trend / pairwise state tests |
| `fig2g_ifn_registers.py` | IFN coupling by state in raw and matched-gene registers |
| `fig2_fib_scatter.py` | fibroblast cross-dataset scatter (IBDverse vs GCA re-aligned, skin), with and without TF regulons, reliability on each panel; single panels `_gca` (Figure 2b) and `_skin` (Extended Data) |
| `fig2a_screen.py` | Figure 2a: diagram of one program test drawn on a real case (recomputed and checked against the landscape) |
| `fig2c_heatmap.py` | Figure 2c (illustration): gene-gene noise-corrected ρ, 10 IFN-α response / 7 collagen / 10 coagulation genes (default; `--set four` adds cholesterol, `--n` changes counts), item-rest pick, ANTXR2's row as a strip above; IBDverse fibroblasts, three states pooled |
| `fig2c_heatmap_search.py` | which programs give separate heatmap blocks: between-block medians for every candidate set, program genes only |
| `fig2c_fib_ifn.py` | fibroblast IFN coupling in every IBDverse state, ρ vs matched genes and rank among programs (Extended Data since 2026-11-30) |
| `donor_ifn_coupling.py` | per-donor IFN coupling (ρ and matched-gene excess, each donor its own memento condition), for display -> `fig2/tables/2d_donor_ifn{,_mean}.csv` |
| `fig2d_coupling_donors.py` | Figure 2d: gut epithelial IFN coupling per donor by state, box + strip, trend-test brackets |
| `fig2f_htec.py` | Figure 2e: airway HTEC ciliated cells, ANTXR2 percentile by stimulus, box + strip |
| `fig3a_setup.py` | Figure 3a: study-design illustration (donors, biopsies, cultured cells, control vs interferon dish; lanes end in their panels) |
| `fig3_means.py` | Figure 3b-c, in vivo: ANTXR2 per donor by state; same-patient inflamed vs uninflamed (box + strip) |
| `figS3_isg.py` | Figure S3 (Extended Data, D17): canonical ISGs by interferon type (HTEC ciliated cells, keratinocytes) and MX1 vs ANTXR2 in the same donors by cell type; `table` builds the HTEC gene table from the h5ad |
| `cytosig_ifn.py` | A14, reviewer response (not a figure): ANTXR2 in the CytoSig bulk compendium (per-profile log2FC, unit = study × cell condition × interferon class); tables to `/data/antxr2/cytosig/out/`, note `notes/evidence/cytosig_bulk.md`; run with `python -I` |
| `mechanism_gas_isre.py` | A15: GAF (GAS) vs ISGF3 (ISRE) elements in the locus from the ChIP-Atlas, ENCODE and scATAC tables already in `/data/antxr2/mechanism/`, with the GSE43036 macrophage treatments; motif classes per element; -> `mechanism/gas_isre.csv` |
| `fig3_stim.py` | Figure 3d cultured cells (`fig3_byifn`), 3e blood cells (`fig3_blood`), levels per donor (`3d_levels.csv`); 3f human-only (Hagai, Shaw); box + strip -> `fig2/tables/3_stim.csv` |
| `palette.py` | the paper's colours by role (D16): ANTXR2, interferon types, disease state, control, background, HFS; sequential ramps; validation notes in the docstring. Panel scripts import roles, never hex |
| `validate_palette.py` | colour checks for figure palettes (Python port of the dataviz skill's validator: lightness band, chroma, colour-blind separation, contrast; `--ordinal` for ramps) |
| `fig2d_epi_mean.py`, `fig2e_inflammation.py` | superseded forest-plot drafts; still write `figED_typeI` and `2e_ifn_coupling_IH.csv` |
| `fig_assemble.py` | stacks panels with letters into `fig2` and `fig3` (SVG master, PNG preview) |
| `mean_by_state.py` | 3b: ANTXR2 mean by state in IBDverse ileal epithelium, donor-level tests -> `fig2/tables/2d_mean_by_state.csv` |
| `a1b_paired.py` | A1b, 3c: ANTXR2 and ISG mean, inflamed vs neighbouring uninflamed biopsy within patient (GCA Martin re-aligned, Kong, Parikh) -> `/data/antxr2/a1b/` |

Captions and method notes: `story/fig2_captions.md`, `story/fig3_captions.md`.

## Bracq / growth-axis tests (`/data/antxr2/bracq/`)

| Script | Makes |
|---|---|
| `bracq_tests.py` | tests 5-7 of the A8 / A9 plan (`git show acc0062:story/STORY.md`) (`robust`, `growth`, `fetal_extract`, `fetal`), plus `genes` (every gene vs the Wnt sets) and `null` (random genes x random programs) |
| `bracq_genes_plot.py`, `bracq_null_plot.py` | the two diagnostic figures -> `bracq/panels/` |

Tests 1-3 use `program_landscape_ref_memento.py estimate / compare`.

| Script | Makes |
|---|---|
| `program_landscape_differentiation.py` | growth axis, matched-gene ladder (stem vs other populations; within-population maturation quartiles); `ANTXR2_LANDSCAPE=gca_re` for the re-aligned GCA |
| `program_landscape_cycling.py` | growth axis, cycle / growth quartiles vs matched genes; `--all-pops` with `ANTXR2_LANDSCAPE=gca_re ANTXR2_LANDSCAPE_RUN=ref` gives the GCA TA replication |

## Robustness checks, airway and blood stimulation, mechanism (run 2026-11-29)

| Script | Covers |
|---|---|
| `fig2_modules.py` | A2: programs -> modules (score co-movement in IBDverse fibroblasts), pre-specified module bar -> `fig2/tables/2_module*.csv` |
| `shared_axis.py` | composition-axis stratification (`strat`), peer-relative state change (`peer`, A1), within-cell rank (`rank`) -> `/data/antxr2/shared_axis/` |
| `htec_epithelium.py` | 2e: airway epithelium (HTEC) stimulated vs control contrasts and within-condition rank |
| `kang_pbmc_ifnb.py` | Figure 3: PBMC cell types, IFN-beta vs control (Kang 2018, GSE96583), means -> `/data/antxr2/kang/` |
| `keratinocyte_ifn.py` | A7: keratinocytes IFN-alpha vs IFN-gamma (GSE36287) -> `/data/antxr2/keratinocyte_ifn/` |
| `triana_organoids.py` | A5: ileal organoids + astrovirus (GSE171620) -> `/data/antxr2/triana/` |
| `mechanism_tf.py` | regulon activity, responder vs non-responder cell types at baseline (Kang, HTEC) -> `/data/antxr2/mechanism/` |
| `mechanism_enhancers.py` | candidate IFN elements (ChIP-Atlas STAT/IRF x ENCODE DNase), JASPAR motif scan, overlap with regulon markers |
| `mechanism_scatac.py` | single-cell ATAC at the candidate elements per blood cell type (10x PBMC multiome) -> `/data/antxr2/mechanism/scatac_pbmc.csv` |
| `mechanism_locus_scan.py` | every airway snATAC peak in the ANTXR2 locus vs the responder pattern in airway (Bejjani) and blood (PBMC multiome), pre-set criteria -> `/data/antxr2/mechanism/locus_scan.csv` |
| `mechanism_nonstat_tf.py` | non-STAT interferon factors (Hallmark IFN DNA-binding factors + IRF / NF-kB families): responder mRNA in blood (Kang) and airway (Bejjani), ChIP-Atlas binding at elements open in both, pre-set criteria; `--followup` for donor robustness and NF-kB activity; `--trend` for accessibility direction only at factor-bound elements -> `/data/antxr2/mechanism/nonstat_tf*.csv`, `nonstat_trend.csv` |
| `mechanism_r9_species.py` | the +56 kb STAT element across mammals: identity and STAT motif sites vs induction -> `/data/antxr2/mechanism/r9_*.csv` |
| `hae_ifn.py` | second airway IFN-beta experiment (Bejjani 2026, GSE330155-7 pseudobulk): ANTXR2 means by cell type, r9 / r26 / promoter accessibility -> `/data/antxr2/hae_ifn/` |
| `hawash_primates.py` | whole blood, human / chimp / rhesus / baboon, gardiquimod and LPS (GSE155918): ANTXR2 per species -> `/data/antxr2/hawash/` |
| `isre_species.py` | A4: +72 ISRE across species (Ensembl EPO alignment, promoter scan) -> `/data/antxr2/isre/` |

## Figure 3 (`/data/antxr2/program_coexpr/output/`)

| Script | Covers |
|---|---|
| `program_htec_ifn.py` | HTEC α/β/γ/λ (GSE274751): ANTXR2 means and coupling -> `htec_ifn/` |
| `program_ifn_type_split.py` | type I vs γ sets, between-sample regressions, Hagai bulk (4 species), Hagai fibroblast IFN-β and dsRNA, Shaw 2017 lookup, contamination controls -> `ifn_type_split/` |
| `program_organoid_ifng.py` | mouse colon organoids + IFN-γ (GSE255366) -> `organoid_ifng/` |
