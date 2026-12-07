"""Evaluate driver scores on identical genotype-informative cells within each patient."""

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from sklearn.metrics import average_precision_score, roc_auc_score


def evaluate(path, methods, out):
    frame = pd.read_csv(path, dtype={"cell_id": str, "patient": str, "call": str})
    methods = list(dict.fromkeys(methods))
    calls = {"mut": 1, "both": 1, "wt": 0, "none": np.nan}
    if (
        frame[["cell_id", "patient", "call"]].isna().any().any()
        or frame.cell_id.duplicated().any()
    ):
        raise ValueError(
            "Expect one identified cell per row, a patient ID and an explicit call"
        )
    call = frame.call.str.strip().str.lower()
    if not call.isin(calls).all():
        raise ValueError("Use mut, both, wt or none for call")
    frame["label"] = call.map(calls)
    complete = np.isfinite(frame[methods].apply(pd.to_numeric, errors="raise")).all(
        axis=1
    )
    valid = frame.label.notna() & complete
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"call": call, "used": valid}).value_counts().rename("cells").to_csv(
        out / "label_audit.csv"
    )
    rows = []
    for patient, group in frame[valid].groupby("patient"):
        for method in methods:
            y = group.label
            both = y.nunique() == 2
            rows.append(
                {
                    "patient": patient,
                    "method": method,
                    "n_mut": int(y.sum()),
                    "n_wt": int(len(y) - y.sum()),
                    "prevalence": y.mean(),
                    "AUROC": roc_auc_score(y, group[method]) if both else np.nan,
                    "AUPRC": (
                        average_precision_score(y, group[method]) if both else np.nan
                    ),
                }
            )
    patient = pd.DataFrame(
        rows,
        columns=["patient", "method", "n_mut", "n_wt", "prevalence", "AUROC", "AUPRC"],
    )
    patient.to_csv(out / "patients.csv", index=False)
    scores = (
        patient.dropna()
        .pivot(index="patient", columns="method", values="AUROC")
        .reindex(columns=methods)
    )
    if scores.empty:
        raise ValueError(
            "No patients have both labels on the shared scored cells. See label_audit.csv and patients.csv."
        )
    rng = np.random.default_rng(42)
    summary = []
    influence = []
    for method in methods:
        delta = (scores[method] - scores[methods[0]]).to_numpy()
        ci = (np.nan, np.nan)
        auc_bounds = (np.nan, np.nan)
        auc = scores[method].to_numpy()
        if len(delta) >= 2:
            for donor, value in zip(scores.index, delta):
                remaining = (delta.sum() - value) / (len(delta) - 1)
                influence.append(
                    {
                        "method": method,
                        "reference": methods[0],
                        "omitted_patient": donor,
                        "delta_all": delta.mean(),
                        "delta_after_omission": remaining,
                        "AUROC_after_omission": (auc.sum() - scores.loc[donor, method])
                        / (len(auc) - 1),
                    }
                )
            boot = [rng.choice(delta, len(delta)).mean() for _ in range(2000)]
            ci = np.quantile(boot, [0.025, 0.975])
            auc_bounds = np.quantile(
                [rng.choice(auc, len(auc)).mean() for _ in range(2000)], [0.025, 0.975]
            )
        summary.append(
            {
                "method": method,
                "patients": len(delta),
                "macro_AUROC": scores[method].mean(),
                "AUROC_CI_low": auc_bounds[0],
                "AUROC_CI_high": auc_bounds[1],
                "macro_AUPRC": patient.loc[patient.method.eq(method), "AUPRC"].mean(),
                "reference": methods[0],
                "delta_AUROC": delta.mean(),
                "CI_low": ci[0],
                "CI_high": ci[1],
            }
        )
    pd.DataFrame(
        influence,
        columns=[
            "method",
            "reference",
            "omitted_patient",
            "delta_all",
            "delta_after_omission",
            "AUROC_after_omission",
        ],
    ).to_csv(out / "patient_influence.csv", index=False)
    pd.DataFrame(summary).to_csv(out / "summary.csv", index=False)
    fig, ax = plt.subplots(figsize=(max(5, len(methods)), 4))
    ax.plot(range(len(methods)), scores.T, "o-", color="#547990", alpha=0.4)
    ax.plot(
        range(len(methods)), scores.mean(), "D", color="#a54725", label="Patient mean"
    )
    ax.axhline(0.5, color="gray", linestyle=":")
    ax.set(
        xticks=range(len(methods)),
        xticklabels=methods,
        ylim=(-0.02, 1.02),
        ylabel="Within-patient AUROC",
    )
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "paired_patients.svg")
    plt.close(fig)
