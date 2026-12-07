"""Exploratory held-out bulk expression benchmarks for measured phenotypes."""

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import (
    average_precision_score,
    mean_absolute_error,
    r2_score,
    roc_auc_score,
)
from sklearn.model_selection import KFold, LeaveOneGroupOut, StratifiedKFold
from sklearn.preprocessing import StandardScaler


def fit_predict(train_x, train_y, test_x, binary):
    imp = SimpleImputer(strategy="median")
    train = imp.fit_transform(train_x)
    target = imp.transform(test_x)
    scale = StandardScaler().fit(train)
    train, target = scale.transform(train), scale.transform(target)
    pcs = PCA(
        n_components=min(30, len(train) - 1, train.shape[1]),
        svd_solver="randomized",
        random_state=42,
    )
    result = {"training_mean": np.repeat(train_y.mean(), len(target))}
    for name, a, b in (
        ("expression", train, target),
        ("svd30", pcs.fit_transform(train), pcs.transform(target)),
    ):
        model = (
            LogisticRegression(C=1, max_iter=2000)
            if binary
            else Ridge(alpha=1.0, solver="lsqr")
        )
        model.fit(a, train_y)
        result[name] = model.predict_proba(b)[:, 1] if binary else model.predict(b)
    return result


def benchmark(expression, metadata, endpoint, task, out, group=None, new_bulk=None):
    if not expression.index.is_unique or not metadata.index.is_unique:
        raise ValueError(
            "Supply one expression row and one label row per independent patient or cell line."
        )
    if not metadata.index.isin(expression.index).all():
        raise ValueError("Some metadata IDs do not occur in the expression matrix.")
    y = pd.to_numeric(metadata[endpoint], errors="raise").dropna()
    x = expression.loc[y.index].to_numpy(float)
    if np.isinf(x).any() or not np.isfinite(y).all() or y.nunique() < 2 or len(y) < 5:
        raise ValueError(
            "Need finite, varying labels for at least five independent units; expression may contain NaN."
        )
    binary = task == "binary"
    if binary and (set(y.unique()) != {0, 1} or y.value_counts().min() < 5):
        raise ValueError(
            "Binary outcomes require at least five positive and five negative units."
        )
    if group:
        groups = metadata.loc[y.index, group]
        if groups.isna().any() or groups.nunique() < 2:
            raise ValueError(
                "Specify complete holdout-group labels with at least two groups."
            )
        splits = LeaveOneGroupOut().split(x, y, groups)
    elif binary:
        splits = StratifiedKFold(5, shuffle=True, random_state=42).split(x, y)
    else:
        splits = KFold(5, shuffle=True, random_state=42).split(x)
    pred = pd.DataFrame({"observed": y})
    if group:
        pred["held_out_group"] = groups
    for fold, (train, test) in enumerate(splits, 1):
        if len(train) < 3 or y.iloc[train].nunique() < 2:
            raise ValueError(
                f"Training fold {fold} has insufficient outcome variation."
            )
        ids = y.index[test]
        pred.loc[ids, "fold"] = fold
        for name, values in fit_predict(
            x[train], y.iloc[train], x[test], binary
        ).items():
            pred.loc[ids, name] = values
    rows = []
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.6), sharey=True)
    for ax, name in zip(axes, ["training_mean", "expression", "svd30"]):
        values = pred[name]
        row = {"endpoint": endpoint, "task": task, "method": name, "n": len(y)}
        if binary:
            row.update(
                AUROC=roc_auc_score(y, values),
                AUPRC=average_precision_score(y, values),
                prevalence=y.mean(),
            )
            ax.boxplot([values[y.eq(0)], values[y.eq(1)]])
            ax.set(
                xticks=[1, 2],
                xticklabels=["Absent", "Present"],
                xlabel="Observed label",
            )
        else:
            row.update(
                MAE=mean_absolute_error(y, values),
                R2=r2_score(y, values),
                Spearman=(
                    spearmanr(y, values).statistic if values.nunique() > 1 else np.nan
                ),
            )
            ax.scatter(y, values, s=12, alpha=0.7)
            ax.set_xlabel("Measured assay value")
        ax.set_title(name)
        rows.append(row)
    axes[0].set_ylabel("Held-out prediction")
    fig.suptitle(endpoint)
    fig.tight_layout()
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "held_out.svg")
    plt.close(fig)
    pred.to_csv(out / "predictions.csv", index_label="unit_id")
    pd.DataFrame(rows).to_csv(out / "metrics.csv", index=False)
    if new_bulk is not None:
        if not new_bulk.index.is_unique or len(
            expression.columns.difference(new_bulk.columns)
        ):
            raise ValueError(
                "New samples need unique IDs and the same measured genes as training."
            )
        if len(new_bulk.index.intersection(y.index)):
            raise ValueError("New-sample IDs overlap training IDs.")
        estimates = fit_predict(
            x, y, new_bulk[expression.columns].to_numpy(float), binary
        )
        pd.DataFrame(estimates, index=new_bulk.index).to_csv(
            out / "new_predictions.csv", index_label="unit_id"
        )


def drug_demo(path, compound, out):
    import rdata

    data = rdata.read_rda(path)["multidrug"]
    x = data["ABC.trans"].to_pandas()
    response = data["compound"].to_pandas()
    if not x.index.equals(response.index):
        raise ValueError(
            "Cell-line IDs do not match across expression and compound assays."
        )
    out.mkdir(parents=True, exist_ok=True)
    catalog = pd.DataFrame(
        {
            "compound_id": response.columns,
            "name": data["comp.name"],
            "measured_lines": response.count().to_numpy(),
        }
    )
    catalog.to_csv(out / "compound_catalog.csv", index=False)
    if compound not in response:
        raise ValueError("Unknown compound ID; see compound_catalog.csv")
    x.index = data["cell.line"]["Sample"]
    meta = pd.DataFrame(
        {compound: response[compound].to_numpy(), "tissue": data["cell.line"]["Class"]},
        index=x.index,
    )
    benchmark(x, meta, compound, "continuous", out, "tissue")
    catalog[catalog.compound_id == compound].to_csv(
        out / "selected_compound.csv", index=False
    )
