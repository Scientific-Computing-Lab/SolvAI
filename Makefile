.PHONY: setup test verify metrics tables figures paper journal-paper commschem-paper commschem-verify clean

setup:
	uv sync --extra dev

test:
	uv run pytest -q

metrics:
	uv run python scripts/reproduce_metrics.py

verify: metrics
	uv run python scripts/audit_leakage.py
	uv run python scripts/verify_artifact.py
	uv run python scripts/build_release_manifest.py
	uv run python scripts/verify_release_manifest.py

tables: metrics
	uv run python scripts/make_tables.py

figures: tables
	uv run python scripts/make_figures.py

paper: figures
	SOURCE_DATE_EPOCH=1787788800 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -cd paper/main.tex

clean:
	latexmk -C -cd paper/main.tex

# Earlier combined manuscript: main text, references and Supplementary Information.
# Compile from verified frozen figures and tables, without retraining.
journal-paper:
	latexmk -pdf -interaction=nonstopmode -halt-on-error -cd paper/main.tex

# Current Communications Chemistry reading and submission sources.
commschem-paper:
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=$(CURDIR)/build/communications_chemistry -cd paper/communications_chemistry_revision/main.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=$(CURDIR)/build/communications_chemistry -cd paper/communications_chemistry_revision/supplementary_information.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=$(CURDIR)/build/communications_chemistry -cd paper/communications_chemistry_revision/figure_proofs.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=$(CURDIR)/build/communications_chemistry -cd paper/communications_chemistry_revision/manuscript_submission.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=$(CURDIR)/build/communications_chemistry -cd paper/communications_chemistry_revision/letters/cover_letter.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=$(CURDIR)/build/communications_chemistry -cd paper/communications_chemistry_revision/letters/reviewer_response.tex

commschem-verify:
	python3 scripts/verify_commschem_release.py
	python3 repro/communications_chemistry_20261128/reproduction/recompute_submission.py --upload repro/communications_chemistry_20261128/upload
