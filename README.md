# ANTXR2

Single-cell and stimulation analyses of ANTXR2 (CMG2), the gene lost in
hyaline fibromatosis syndrome: where it is expressed, which gene programs it
co-varies with, and its regulation by type I interferon.

## The current state: `story/`

- **`story/STORY.md`**: the paper story as it stands. The claim, what each
  figure and panel shows, Extended Data, wording rules. Start here.
- `story/OPEN.md`: what is still owed or undecided.
- `story/DECISIONS.md`: decisions in force, with dates and reasons.
- `story/fig1_captions.md`, `fig2_captions.md`, `fig3_captions.md`: panel
  titles, captions and method notes for the current panels. Panels carry no
  in-panel titles.

## Code and data

- `scripts/`: the scripts the current story uses. `scripts/README.md` maps
  each one to its figure and outputs.
- `genesets/`: the program library (`programs_long.csv`) and its CytoSig input.
- Data and figure outputs live in `/data/antxr2/` (`fig1/`, `fig2/`,
  `program_coexpr/`, `realign/`, `raw/`, `mechanism/`, `cytosig/`), not in the
  repo.

## The record: `notes/`

- `notes/LOG.md`: what changed and when, newest first.
- `notes/evidence/`: the detail behind the current claims (robustness checks,
  the counting-mode audit, re-alignment results, the A1–A15 index).
- `notes/history/`: superseded plans and caption drafts, the lab notebook, and
  earlier phases. `notes/README.md` lists every file.
- `archive/`: retired scripts and a notebook. Not maintained.

## Where new things go

| When | Edit |
|---|---|
| The story or a panel changes | `story/STORY.md` (in place, no dates) and the figure's captions file |
| A decision is made | `story/DECISIONS.md`, next number |
| Something is owed, or settled | `story/OPEN.md` |
| Anything of the above happens | a dated entry in `notes/LOG.md` |
| A check or analysis is too detailed for the story | `notes/evidence/` |
| A plan or draft is replaced | move it to `notes/history/` |
