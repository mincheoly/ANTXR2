# Superseded figure plans

Plans and panel lists replaced by the three-figure plan (D12, 2026-11-30). Moved out of `story/STORY.md` on 2026-12-02. Kept for the panel history; nothing here is current.

## Figure 2 layout, proposal of 2026-11-29

Superseded by D11 (four figures; Figure 2 as of 2026-11-30 = 2a diagram, 2b
IBDverse × GCA scatter, 2c gene-gene heatmap, 2d gut epithelial coupling per
donor, 2e airway HTEC; D12). Kept for the panel history.

| Panel | Content | Status |
|---|---|---|
| 2a | Gut dataset (IBDverse UMAP; was 1c) + screen schematic: programs, 200 span-matched genes, two registers | [have] UMAP; schematic [to do] |
| 2b | Fibroblast cross-dataset scatter, IFN top-right (non-TF version), reliability on each panel | [have] draft |
| 2c | Fibroblast IFN level: ρ vs matched genes, rank among programs, three states | [have] numbers; panel [to do] |
| 2d | Gut epithelium: ANTXR2 mean vs type I score across samples; mean by state, donor-level test | [have] numbers; panel [to do] |
| 2e | Gut epithelium: IFN coupling healthy → inflamed by population (donor bootstrap; `fig2b_simple` or an IFN-only cut of it); paired uninflamed → inflamed ANTXR2 mean, one line per patient (A1b) | [have] both; paired panel [to do] |
| 2f | Airway epithelium (HTEC ciliated): IFN coupling by stimulus | [have] numbers; panel [to do] |

Extended Data candidates: the 118-program landscape and its goblet/myeloid
supplement (S2); contamination controls; the ECM-role control genes;
per-dataset reliability; the growth axis (crypt growth tilt, GCA TA
replication, A8 independence from IFN); the Bracq tests as a negative result.

## Figure 2 draft panels, 2026-11-28 (gut epithelium)

**Current draft panels** (scripts in `scripts/fig2*.py`, notes in
`story/fig2_captions.md`):
- `fig2b_simple`: 38 programs with a significant healthy → uninflamed →
  inflamed trend. Colour is ρ minus the program's mean (row-centred), rows
  grouped by theme. This is the state panel for 3.2.
- `fig2b_landscape`: the 118-program percentile landscape. Its draft title
  overstates the epithelial IFN level (see above); retitle it or move it to
  Extended Data.

## Figure 3 panel list, 2026-11-29 (before D12)

| Panel | Content | Status |
|---|---|---|
| 3a | **ISG, weak.** Hagai dermal fibroblasts, paired bulk, IFN-β 8 h: human +0.53 log2, 6 of 6 donors. Airway ciliated cells in two experiments (HTEC α 1.2–2.2×, β 1.25–1.5×; Bejjani β +0.31 / +0.97 log2) | [have] |
| 3b | **Scale.** ANTXR2 against MX1 / IFIT1 / RSAD2 in the same experiments (Shaw: +1.13 vs MX1 +9.89; Hagai: +0.53 vs ISGs 5–9) | [have] |
| 3c | **Type I-specific.** HTEC: α and β raise ANTXR2 in ciliated cells, γ and λ ≈ 1 (basal cells go down under γ). Mouse colon organoids + IFN-γ: no rise. Keratinocytes: IFN-γ lowers ANTXR2 (−0.5 to −0.6 log2), IFN-α does not raise it (mild arm). Ileal organoids + astrovirus (mostly type III; GSE171620): no bulk rise | [have]; "γ does not raise it" rests on 3 systems |
| 3d | **Cell-type-dependent.** The tally above; within-experiment splits in Kang (myeloid vs lymphoid; CD14+ vs FCGR3A+) and airway (ciliated vs secretory) | [have] |
| 3e | **Human-only in fibroblasts.** Shaw 2017, 10 species, type I IFN: human +1.13 (FDR 5e-18), no other species up; ANTXR2 present and expressed in all 10. Hagai bulk: rhesus −0.11, mouse −0.19, rat +0.08. Protein conserved (dN/dS 0.18–0.26, 86–91% identity): conserved sequence, unconserved regulation | [have] |
| ED (was 3f) | **Mechanism, negative.** r9 accessibility matches responders in blood, fails in airway; the locus-wide scan and the non-STAT factor test find nothing that fits both | **Extended Data** (user, 2026-11-29, D10) |

## The arc, as of 2026-11-29 (before D12)

1. **Figure 1: where ANTXR2 is.** Ubiquitous at varying levels. Fibroblasts
   get the close look because they make the collagen HFS was attributed to.
   Their COL6/ANTXR2 ratio singles out gingiva and skin, but not the gut,
   although the gut is HFS-involved.
2. **Figure 2: what ANTXR2 travels with.** A program screen in fibroblasts
   finds interferon as the hit shared across datasets. It then extends to
   epithelium: in gut, ANTXR2 tracks type I interferon tone and rises with
   inflammation; airway epithelium in vitro shows the coupling under type I
   IFN.
3. **Figure 3: why.** Stimulation data make it causal and set its scope:
   weak, type I, cell-type-dependent, human-only in fibroblasts. A candidate
   element explains the blood pattern but not the airway one.
