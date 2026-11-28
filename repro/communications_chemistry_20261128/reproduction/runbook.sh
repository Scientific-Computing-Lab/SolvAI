#!/usr/bin/env bash
# Reproduction command templates for the authorized Clark project allocation.
# Execute only after lawful acquisition of the cited source inputs and installation
# of the frozen SolvAI and pinned Jazzy environments. The 2026-11-28 jobs have
# already completed; run_manifest.json records their PIDs, exits and hashes.
set -euo pipefail
RUN_ROOT="${SOLVAI_RUN_ROOT:?Set SOLVAI_RUN_ROOT to an authorized Clark run directory}"
REPO="$RUN_ROOT/source"
WORKSPACE="$REPO"
SCRIPTS="$RUN_ROOT"
CANDIDATES="$RUN_ROOT/locked_candidate_structures.csv"
"$REPO/.venv/bin/python" "$SCRIPTS/predict_locked_flexisol.py" --repo "$REPO" --workspace "$WORKSPACE" --candidates "$CANDIDATES" --out "$RUN_ROOT/predictions"
"$RUN_ROOT/.venv-jazzy/bin/python" "$SCRIPTS/predict_jazzy.py" --candidates "$CANDIDATES" --out "$RUN_ROOT/jazzy_predictions"
"$REPO/.venv/bin/python" "$SCRIPTS/run_external_controls.py" --repo "$REPO" --workspace "$WORKSPACE" --candidates "$CANDIDATES" --locked "$RUN_ROOT/predictions/locked_predictions_no_labels.csv" --out "$RUN_ROOT/control_predictions"
"$REPO/.venv/bin/python" "$SCRIPTS/run_size_controls.py" --repo "$REPO" --workspace "$WORKSPACE" --out "$RUN_ROOT/size_controls_transformed"
"$REPO/.venv/bin/python" "$SCRIPTS/run_learning_curve.py" --repo "$REPO" --workspace "$WORKSPACE" --candidates "$CANDIDATES" --locked "$RUN_ROOT/predictions/locked_predictions_no_labels.csv" --out "$RUN_ROOT/learning_curve"
