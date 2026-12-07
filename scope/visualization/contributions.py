"""Additive explanations of the archived moment-matched reference score."""

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt


def bars(values, path, xlabel):
    values = values.sort_values()
    fig, ax = plt.subplots(figsize=(7, max(3, 0.27 * len(values) + 1.5)))
    ax.barh(values.index, values, color=np.where(values < 0, "#387594", "#ad5434"))
    ax.axvline(0, color="black", linewidth=0.6)
    ax.set_xlabel(xlabel)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def published_genes(workbook, driver, recipe, out):
    frame = pd.read_excel(workbook, sheet_name="S6c_top_genes")
    frame = frame[frame.recipe == recipe]
    if driver.upper() == "ALL":
        out.mkdir(parents=True, exist_ok=True)
        frame.to_csv(out / "published_weights.csv", index=False)
        for program, selected in frame.groupby("program"):
            folder = out / program
            folder.mkdir(exist_ok=True)
            both = selected.sort_values("rank").groupby("direction").head(10)
            bars(
                both.set_index("gene").weight,
                folder / "published_weights.svg",
                f"{recipe} {program} published gene weight",
            )
        return
    selected = frame[frame.program == driver]
    if selected.empty:
        raise ValueError(f"No deposited genes for {driver} in {recipe}")
    out.mkdir(parents=True, exist_ok=True)
    selected.to_csv(out / "published_weights.csv", index=False)
    both = selected.sort_values("rank").groupby("direction").head(10)
    bars(
        both.set_index("gene").weight,
        out / "published_weights.svg",
        f"{recipe} {driver} published gene weight",
    )


def explain(cache, base, head, scores, out, cell=None):
    """Use the paper's full-library normalization, target moments and bulk clip bounds."""
    index = base.genes
    pos = cache.genes.get_indexer(index)
    present = pos >= 0
    norm = cache.norm("cp10k_ln")
    mu, sd = cache.moments("cp10k_ln", "all")
    selected = scores.index.get_loc(cell) if cell is not None else None
    absolute = np.zeros(len(index))
    single = None
    for start in range(0, len(scores), 256):
        stop = min(start + 256, len(scores))
        z = np.zeros((stop - start, len(index)))
        cols = pos[present]
        z[:, present] = (norm[start:stop, cols].toarray() - mu[cols]) / sd[cols]
        np.clip(z, base.zlo, base.zhi, out=z)
        terms = z * head.w_z
        np.testing.assert_allclose(
            terms.sum(1) + head.c, scores.iloc[start:stop], atol=1e-8, rtol=1e-7
        )
        absolute += np.abs(terms).sum(0)
        if selected is not None and start <= selected < stop:
            single = terms[selected - start].copy()
    table = pd.DataFrame(
        {
            "measured": present,
            "standardized_weight": head.w_z,
            "mean_abs_contribution": absolute / len(scores),
        },
        index=index,
    )
    out.mkdir(parents=True, exist_ok=True)
    if single is not None:
        table["cell_contribution"] = single
        strongest = table.cell_contribution.abs().nlargest(20).index
        bars(
            table.loc[strongest, "cell_contribution"],
            out / "cell.svg",
            f"Contribution to logit for {cell} (intercept {head.c:.4g})",
        )
    table = table.sort_values("mean_abs_contribution", ascending=False)
    table.to_csv(out / "all_genes.csv", index_label="gene")
    bars(
        table.mean_abs_contribution.head(20),
        out / "target_genes.svg",
        "Mean absolute contribution to the target cell logit",
    )
    ranked = table.standardized_weight.abs().nlargest(20).index
    bars(
        table.loc[ranked, "standardized_weight"],
        out / "model_weights.svg",
        "Signed model weight per standardized expression unit",
    )
