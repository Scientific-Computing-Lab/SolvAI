# Current Communications Chemistry manuscript

**Learning hydration free energies of fluorinated solutes from limited experimental data** — Gal Oren, Boris Fain and Michael Levitt. Editorial source revision: `22df6e869632beb0338270977f283525711c33b6`.

| Build root | Output | Purpose |
|---|---|---|
| `main.tex` | [main.pdf](main.pdf), 14 pages | Illustrated reading copy; all five figures have full adjacent captions. |
| `supplementary_information.tex` | [supplementary_information.pdf](supplementary_information.pdf), 12 pages | Six tables and two supplementary figures, with complete captions. |
| `figure_proofs.tex` | [figure_proofs.pdf](figure_proofs.pdf), 5 pages | One main figure with its full caption per page. |
| `manuscript_submission.tex` | [manuscript_submission.pdf](manuscript_submission.pdf), 12 pages | Journal-order text; all five legends follow references; plates are uploaded separately. |
| `letters/cover_letter.tex` | [Cover letter](letters/cover_letter.pdf), 1 page | Draft for author approval. |
| `letters/reviewer_response.tex` | [Response](letters/reviewer_response.pdf), 3 pages | Response to the previous journal's reports; updated SI references. |

Run `make commschem-paper` from the repository root. Fresh PDFs are written to `build/communications_chemistry/`, preserving the deposited PDFs and their verified hashes. The reading and journal-order sources carry the same scientific content and full legends. Figure PDF plates and editable SVG masters are in `figures/`. The bibliography and molecule table are local inputs.

The [complete release packages](../../release/communications_chemistry_20261128/README.md) provide both hybrid and deterministic artwork variants, numerical data and supplementary software. The ordinary reading copy retains the requested hybrid illustrations; atoms, bonds, molecular depictions, labels and numerical plots are built with scientific/local software. The article ends with one general AI-assistance statement; detailed illustration provenance is retained with the reproduction assets. The model is not called to rebuild figures from deposited assets.

Status and the two retained original numerical-presentation issues are recorded in the release notes. This directory supersedes the older combined manuscript at `paper/main.tex` for the Communications Chemistry submission.
