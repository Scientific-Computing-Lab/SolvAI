"""Scientific claims and correction provenance in the active submission."""
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPRO = ROOT / "repro/communications_chemistry_20261128"
PAPER = ROOT / "paper/communications_chemistry_revision"


def rows(name):
    with (REPRO / "upload/supplementary_data" / name).open() as handle:
        return list(csv.DictReader(handle))


def test_primary_claims_and_published_comparators_use_identical_molecules():
    data = rows("Supplementary_Data_1_new_water_measurements.csv")
    primary = [r for r in data if r["cohort"] == "primary_direct_pfas_pure_water"]
    published = rows("Supplementary_Data_6_Endo_matched_comparators.csv")
    assert [r["flexisol_row"] for r in primary] == [r["flexisol_row"] for r in published]
    assert [r["smiles"] for r in primary] == [r["source_smiles"] for r in published]
    assert [r["experimental_kcal_mol"] for r in primary] == [r["experimental_kcal_mol"] for r in published]
    text = (PAPER / "main.tex").read_text()
    for column, expected in [("structure_only_prediction", 3.300), ("solvai_prediction", 1.436), ("cosmotherm_prediction", 0.584)]:
        value = np.mean([abs(float(r[column])-float(r["experimental_kcal_mol"])) for r in published])
        assert round(value, 3) == expected
        assert f"{expected:.3f}" in text
    for r in published:
        assert abs(float(r["cosmotherm_prediction"])-float(r["cosmotherm_log10_kaw"])*float(r["conversion_rt_ln10"])) < 1e-12
    assert sum(bool(r["henrywin_group_prediction"]) for r in published) == 7


def test_input_corrections_preserve_labels_and_are_disclosed():
    current = rows("Supplementary_Data_1_new_water_measurements.csv")
    with (REPRO / "reproduction/input_correction_20261201/original_supplementary_data_1.csv").open() as handle:
        old = list(csv.DictReader(handle))
    changed = []
    for a, b in zip(current, old, strict=True):
        assert a["flexisol_row"] == b["flexisol_row"]
        assert a["experimental_kcal_mol"] == b["experimental_kcal_mol"]
        if a["smiles"] != b["smiles"]:
            changed.append(int(a["flexisol_row"]))
        else:
            for col in b:
                if col.endswith("_prediction"):
                    assert abs(float(a[col])-float(b[col])) < 1e-7
    assert changed == [139, 145]
    si = (PAPER / "supplementary_information.tex").read_text()
    assert "after the earlier outcomes were known" in si
    assert "seven originally correct PFAS inputs" in si
    assert "published" in si and "four independent groups" in si


def test_lambda_redesign_keeps_every_frozen_value():
    from unittest.mock import patch

    from scripts import make_figures
    metrics = json.loads((ROOT / "results/paper_metrics.json").read_text())
    expected = list(metrics["multilambda"]["method_mae_kcal_mol"].values())
    with patch.object(make_figures, "save") as saved:
        make_figures.supp_fig4_lambda(metrics)
        fig = saved.call_args.args[0]
        assert len(fig.axes) == 3
        np.testing.assert_allclose(fig.axes[1].collections[1].get_offsets()[:, 0], expected[:4], rtol=0, atol=0)
        assert float(fig.axes[2].collections[0].get_offsets()[0, 1]) == expected[4]
        assert len(fig.axes[0].lines) == 3
        make_figures.plt.close(fig)
