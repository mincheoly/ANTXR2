# ANTXR2

Single-cell and stimulation analyses of ANTXR2 (CMG2), the gene lost in
hyaline fibromatosis syndrome: where it is expressed, which gene programs it
co-varies with, and its regulation by type I interferon.

## Current

- **`story/STORY.md`**: the paper story, figure plan, analyses still owed and
  open decisions. Start here.
- `story/fig1_captions.md`, `story/fig2_captions.md`: panel titles, captions
  and method notes. Panels carry no in-panel titles.
- `story/fig1_rebuild.md`: how Figure 1 was rebuilt, and the counting-mode
  (intron vs exon) problem.
- `scripts/`: only the scripts the current story uses. `scripts/README.md`
  maps each one to its figure and outputs.
- `genesets/`: the program library (`programs_long.csv`) and its CytoSig input.

Data and figure outputs live in `/data/antxr2/` (`fig1/`, `fig2/`,
`program_coexpr/`, `realign/`, `raw/`), not in the repo.

## Archive

- `archive/`: earlier plans, notes and scripts that are outside the current
  story. Not maintained. `archive/README.md` says what is there and lists
  every file moved on 2026-11-28 with its old path.
