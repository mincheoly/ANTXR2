# Archive (not maintained): retired code

Moved here on 2026-11-28 when the story was rewritten. Nothing in this folder
is current. Since 2026-12-02 it holds code only; the documents that were in
`archive/docs/` are in `notes/history/` (see `notes/README.md`), and the
current story is `story/STORY.md`.

- `scripts/`: analyses outside the current story. Some import modules that
  stayed in `scripts/`; run them from the repo root with
  `PYTHONPATH=scripts python archive/scripts/<name>.py`. Paths inside them
  were not updated.
  - Growth axis (a possible Extended Data item, D2):
    `program_landscape_cycle_conditioned.py`. (`program_landscape_cycling.py`
    and `program_landscape_differentiation.py` were moved back to `scripts/`.)
  - Superseded test prototypes: `program_landscape_ref_test.py` (first donor
    bootstrap), `program_landscape_ref_mixed.py` (mixed model).
  - Superseded Figure 1 drafts: `fig1a_body.py`, `paper_figures_draft.py`;
    `fig1b_skin_umap.py` (integrated skin UMAP, not used by any panel).
  - Possibly reusable for A3 (more inflamed epithelium):
    `build_scp259_h5ad.py` (Smillie 2019 UC colon), `build_ibd_colon_h5ad.py`,
    `download_ibd_colon_data.py`.
  - Everything driven by `config.py` / `hfs_config.py` is the October pipeline
    (memento cell-type means, partner availability, HFS pseudobulk).

## Every file moved on 2026-11-28 (old path -> new path)

Tracked files were moved with `git mv`; "untracked" files had never been
committed. To restore one, move it back to its old path. The new paths of the
documents are given as they are since 2026-12-02 (`archive/docs/` became
`notes/history/`; `story/fig1_rebuild.md` became `notes/history/fig1_rebuild.md`).

| Old path | New path | |
|---|---|---|
| `planning_summaries/fig1_captions.md` | `story/fig1_captions.md` | untracked |
| `planning_summaries/fig2_captions.md` | `story/fig2_captions.md` | untracked |
| `planning_summaries/fig1_rebuild.md` | `notes/history/fig1_rebuild.md` | tracked |
| `planning_summaries/paper_story.md` | `notes/history/planning_summaries/paper_story_2026-11-23.md` | tracked |
| `planning_summaries/coexpression.md` | `notes/history/planning_summaries/coexpression.md` | tracked |
| `planning_summaries/dataset_subsetting.md` | `notes/history/planning_summaries/dataset_subsetting.md` | tracked |
| `planning_summaries/planning.md` | `notes/history/planning_summaries/planning.md` | tracked |
| `planning_summaries/program_coexpression.md` | `notes/history/planning_summaries/program_coexpression.md` | tracked |
| `planning_summaries/tissue_partitioning.md` | `notes/history/planning_summaries/tissue_partitioning.md` | tracked |
| `ANALYSIS_SUMMARY.md` | `notes/history/ANALYSIS_SUMMARY.md` | tracked |
| `HFS_ATLAS_NOTES.md` | `notes/history/HFS_ATLAS_NOTES.md` | tracked |
| `IBD_WNT_NOTES.md` | `notes/history/IBD_WNT_NOTES.md` | tracked |
| `prompts/celltype_means.md` | `notes/history/prompts/celltype_means.md` | tracked |
| `prompts/initial_discussion.md` | `notes/history/prompts/initial_discussion.md` | tracked |
| `prompts/partner_availability.md` | `notes/history/prompts/partner_availability.md` | tracked |
| `prompts/skin_means.md` | `notes/history/prompts/skin_means.md` | tracked |
| `notebooks/scratch.ipynb` | `archive/notebooks/scratch.ipynb` | tracked |
| `scripts/anchor_gene_control.py` | `archive/scripts/anchor_gene_control.py` | tracked |
| `scripts/antxr2_coexpr.py` | `archive/scripts/antxr2_coexpr.py` | tracked |
| `scripts/antxr2_coexpr_driver.py` | `archive/scripts/antxr2_coexpr_driver.py` | tracked |
| `scripts/antxr2_insert_run.py` | `archive/scripts/antxr2_insert_run.py` | tracked |
| `scripts/binary_tests.py` | `archive/scripts/binary_tests.py` | tracked |
| `scripts/build_ibd_colon_h5ad.py` | `archive/scripts/build_ibd_colon_h5ad.py` | tracked |
| `scripts/build_scp259_h5ad.py` | `archive/scripts/build_scp259_h5ad.py` | tracked |
| `scripts/capture_rate.py` | `archive/scripts/capture_rate.py` | tracked |
| `scripts/cell_type_curation.py` | `archive/scripts/cell_type_curation.py` | tracked |
| `scripts/coexpression_discovery_replication.py` | `archive/scripts/coexpression_discovery_replication.py` | tracked |
| `scripts/coexpression_enrichment.py` | `archive/scripts/coexpression_enrichment.py` | tracked |
| `scripts/coexpression_full_ht.py` | `archive/scripts/coexpression_full_ht.py` | tracked |
| `scripts/coexpression_full_ht_downstream.py` | `archive/scripts/coexpression_full_ht_downstream.py` | tracked |
| `scripts/coexpression_gsea.py` | `archive/scripts/coexpression_gsea.py` | tracked |
| `scripts/coexpression_pipeline.py` | `archive/scripts/coexpression_pipeline.py` | tracked |
| `scripts/coexpression_replication_qc.py` | `archive/scripts/coexpression_replication_qc.py` | tracked |
| `scripts/comp_cell_extract.py` | `archive/scripts/comp_cell_extract.py` | tracked |
| `scripts/compartment_map.py` | `archive/scripts/compartment_map.py` | tracked |
| `scripts/compartment_similarity.py` | `archive/scripts/compartment_similarity.py` | tracked |
| `scripts/compute_ibd_colon_means.py` | `archive/scripts/compute_ibd_colon_means.py` | tracked |
| `scripts/compute_means.py` | `archive/scripts/compute_means.py` | tracked |
| `scripts/compute_skin_means.py` | `archive/scripts/compute_skin_means.py` | tracked |
| `scripts/config.py` | `archive/scripts/config.py` | tracked |
| `scripts/download_data.py` | `archive/scripts/download_data.py` | tracked |
| `scripts/download_ibd_colon_data.py` | `archive/scripts/download_ibd_colon_data.py` | tracked |
| `scripts/download_pbmc_reference.py` | `archive/scripts/download_pbmc_reference.py` | tracked |
| `scripts/download_skin_data.py` | `archive/scripts/download_skin_data.py` | tracked |
| `scripts/export_ibd_colon_rds.R` | `archive/scripts/export_ibd_colon_rds.R` | tracked |
| `scripts/fig1a_body.py` | `archive/scripts/fig1a_body.py` | untracked |
| `scripts/fig1b_skin_umap.py` | `archive/scripts/fig1b_skin_umap.py` | untracked |
| `scripts/gene_panel_query.py` | `archive/scripts/gene_panel_query.py` | tracked |
| `scripts/hfs_build_pseudobulk.py` | `archive/scripts/hfs_build_pseudobulk.py` | tracked |
| `scripts/hfs_config.py` | `archive/scripts/hfs_config.py` | tracked |
| `scripts/hfs_download_atlases.py` | `archive/scripts/hfs_download_atlases.py` | tracked |
| `scripts/hfs_gut_anomaly.py` | `archive/scripts/hfs_gut_anomaly.py` | tracked |
| `scripts/hfs_pseudobulk.py` | `archive/scripts/hfs_pseudobulk.py` | tracked |
| `scripts/hfs_suspension_bias.py` | `archive/scripts/hfs_suspension_bias.py` | tracked |
| `scripts/hfs_tissue_specificity.py` | `archive/scripts/hfs_tissue_specificity.py` | tracked |
| `scripts/ibd_colon_feasibility.py` | `archive/scripts/ibd_colon_feasibility.py` | tracked |
| `scripts/kong2023_feasibility.py` | `archive/scripts/kong2023_feasibility.py` | tracked |
| `scripts/paired_state_run.py` | `archive/scripts/paired_state_run.py` | tracked |
| `scripts/paper_figures_draft.py` | `archive/scripts/paper_figures_draft.py` | tracked |
| `scripts/paralog_readout.py` | `archive/scripts/paralog_readout.py` | tracked |
| `scripts/plot_ecm_clearance_heatmap.py` | `archive/scripts/plot_ecm_clearance_heatmap.py` | tracked |
| `scripts/program_landscape_cycle_conditioned.py` | `archive/scripts/program_landscape_cycle_conditioned.py` | tracked |
| `scripts/program_landscape_cycling.py` | `archive/scripts/program_landscape_cycling.py` | tracked |
| `scripts/program_landscape_differentiation.py` | `archive/scripts/program_landscape_differentiation.py` | tracked |
| `scripts/program_landscape_fib_subtype.py` | `archive/scripts/program_landscape_fib_subtype.py` | tracked |
| `scripts/program_landscape_ref_mixed.py` | `archive/scripts/program_landscape_ref_mixed.py` | tracked |
| `scripts/program_landscape_ref_test.py` | `archive/scripts/program_landscape_ref_test.py` | tracked |
| `scripts/program_landscape_replicate.py` | `archive/scripts/program_landscape_replicate.py` | tracked |
| `scripts/program_landscape_replicate_fib.py` | `archive/scripts/program_landscape_replicate_fib.py` | tracked |
| `scripts/program_landscape_report.py` | `archive/scripts/program_landscape_report.py` | tracked |
| `scripts/program_replicate.py` | `archive/scripts/program_replicate.py` | tracked |
| `scripts/program_report.py` | `archive/scripts/program_report.py` | tracked |
| `scripts/program_state.py` | `archive/scripts/program_state.py` | tracked |
| `scripts/query_antxr2_table.py` | `archive/scripts/query_antxr2_table.py` | tracked |
| `scripts/rebuild_combined.py` | `archive/scripts/rebuild_combined.py` | tracked |
| `scripts/similarity.py` | `archive/scripts/similarity.py` | tracked |
| `scripts/stream_panel_extract.py` | `archive/scripts/stream_panel_extract.py` | tracked |
| `scripts/subset_coexpression_data.py` | `archive/scripts/subset_coexpression_data.py` | tracked |
| `scripts/ts_compartment_download.py` | `archive/scripts/ts_compartment_download.py` | tracked |
| `scripts/two_arm_panel_query.py` | `archive/scripts/two_arm_panel_query.py` | tracked |
| `scripts/wnt_pathway_output.py` | `archive/scripts/wnt_pathway_output.py` | tracked |
| `scripts/wnt_state_coexpression.py` | `archive/scripts/wnt_state_coexpression.py` | tracked |
