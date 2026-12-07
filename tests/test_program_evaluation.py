import numpy as np
import pandas as pd

from scope.evaluation.programs import evaluate


def test_evaluate_matches_cells_and_weights_patients_equally(tmp_path):
    data = pd.DataFrame(
        {
            "cell_id": list("abcdefgh"),
            "patient": list("AAAAABBC"),
            "call": ["both", "wt", "wt", "none", "mut", "mut", "wt", "mut"],
            "program": [1, 0, 0, 5, 1, 0, 1, 3],
            "baseline": [0, 1, 1, 0, np.nan, 0, 1, 2],
        }
    )
    path = tmp_path / "input.csv"
    data.to_csv(path, index=False)
    evaluate(path, ["program", "baseline"], tmp_path)
    summary = pd.read_csv(tmp_path / "summary.csv").set_index("method")
    assert summary.loc["program", "patients"] == 2
    assert summary.loc["program", "macro_AUROC"] == 0.5
    assert summary.loc["baseline", "delta_AUROC"] == -0.5
    patients = pd.read_csv(tmp_path / "patients.csv")
    assert patients.loc[patients.patient.eq("A"), "n_mut"].tolist() == [1, 1]
    assert patients.loc[patients.patient.eq("C"), "AUROC"].isna().all()


def test_bulk_predictions_exclude_entire_held_out_group(tmp_path):
    from scope.evaluation.phenotypes import benchmark

    rng = np.random.default_rng(42)
    x = pd.DataFrame(rng.normal(size=(24, 8)), columns=list("abcdefgh"))
    meta = pd.DataFrame({"response": x.a + x.b, "center": ["a", "b", "c"] * 8})
    benchmark(x, meta, "response", "continuous", tmp_path, "center")
    result = pd.read_csv(tmp_path / "predictions.csv", index_col=0)
    for center, rows in result.groupby("held_out_group"):
        assert rows.fold.nunique() == 1
        np.testing.assert_allclose(
            rows.training_mean, meta.loc[meta.center != center, "response"].mean()
        )
    before = result.loc[meta.center.eq("a"), "svd30"].to_numpy()
    meta.loc[meta.center.eq("a"), "response"] += 1000
    benchmark(x, meta, "response", "continuous", tmp_path, "center")
    after = pd.read_csv(tmp_path / "predictions.csv", index_col=0)
    np.testing.assert_allclose(before, after.loc[meta.center.eq("a"), "svd30"])
