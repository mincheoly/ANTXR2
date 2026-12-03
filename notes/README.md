# Notes: the record behind the story

Nothing here is the current story; that is `story/`. These files hold the
detail behind it, what changed and when, and everything that came before.

## `LOG.md`

The activity log, newest first. Add a dated entry whenever the story, a figure
or a decision changes.

## `evidence/`: detail behind the current claims

Still valid; `story/STORY.md` summarises each and points here.

| File | Holds |
|---|---|
| `analyses.md` | Index of the numbered analyses A1–A15: outcome and where the detail is |
| `fibroblasts.md` | Figure 2b–c: cross-dataset IFN hits, the scatter table (with and without TF regulons), selection-aware checks (module test, reliability, within-cell rank, composition axis), number of matched genes |
| `epithelium.md` | Figure 2d–e and 3b–c: the gut epithelial evidence table, paired biopsies (A1b), what the IFN rise is not (peer-relative, composition, growth), airway HTEC and skin keratinocytes |
| `growth_axis_bracq.md` | Extended Data: the growth axis in three readouts, Bracq's stem-cell theory and the A9 tests, what each Wnt gene set measures here |
| `stimulation.md` | Figure 3: why it stays on exon-only counts, the cell-type tally across stimulation datasets |
| `mechanism.md` | Extended Data: the +72 ISRE, the enhancer search, r9 in blood and airway single-cell ATAC, r9 across species, the locus-wide scan, non-STAT interferon factors, GAF vs ISGF3 elements (A15, reviewer reserve) |
| `cytosig_bulk.md` | Reviewer reserve (A14, D19): ANTXR2 in the CytoSig bulk cytokine compendium, by interferon type and cell type; other cytokines (TNF, TGF-β1) |
| `counting_mode_audit.md` | Which analyses use intron-inclusive vs exon-only counts, what was re-aligned, what is owed (A12) |
| `realign_results.md` | GCA re-alignment: library set, validation, the intron-counting factors, the residual excess |

## `history/`: superseded, kept for provenance

| File | Holds |
|---|---|
| `superseded_plans.md` | Figure plans replaced by the three-figure plan (D12): the Figure 2 layout proposal, the old Figure 3 panel list, the arc before D12 |
| `fig2_caption_drafts.md` | Caption drafts of Figure 2 panels no longer in the figure: the 118-program landscape and S2 (still Extended Data candidates), IFN level by column, 2g, the state-change panels, the four-figure trial |
| `fig1_rebuild.md` | How Figure 1 was rebuilt (2026-11-22) and the intron/exon comparability problem that led to the re-alignment |
| `planning_summaries/program_coexpression.md` | The lab notebook of the program co-expression work, cited as "PC §". Its "Running it" section is still the guide to reproducing the pipeline in `scripts/` |
| `planning_summaries/paper_story_2026-11-23.md` | The story before the 2026-11-28 rewrite (three acts, growth axis in Figure 2) |
| `planning_summaries/planning.md` | The early handoff: framing, the three sub-hypotheses, the memento tie-in, methods decisions |
| `planning_summaries/coexpression.md`, `dataset_subsetting.md`, `tissue_partitioning.md` | Earlier plans: the first co-expression test run (macrophage / enterocyte / fibroblast), the subset h5ad with capture-rate columns, the ECM-clearance heatmap with HFS / GAPO tissue annotation |
| `ANALYSIS_SUMMARY.md` | The project summary from the October phase: the central question, what each kind of evidence can establish, the standing statistical corrections, and a session-by-session log |
| `HFS_ATLAS_NOTES.md` | The HFS cross-tissue atlas arm (CELLxGENE pseudobulk, `hfs_*.py`): methods, findings, corrections; the stromal framing later dropped |
| `IBD_WNT_NOTES.md` | ANTXR2 × Wnt co-expression across healthy and inflamed colon: exploratory, negative |
| `prompts/` | The prompts that started earlier phases (initial discussion, cell-type means, partner availability, skin means) |

Retired code is in `archive/` (scripts and a notebook), not here.
