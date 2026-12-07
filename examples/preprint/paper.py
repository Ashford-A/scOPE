"""Download versioned scOPE inputs, plot reported results, or score a new cohort."""

import argparse
import csv
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import sys
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

RECORD = "https://zenodo.org/records/24805405/files/"
SUITE = "scOPE_Unified_Suite_v2.1.2.zip"
TABLES = "AdditionalFile2_SupplementaryTables.xlsx"
HASHES = {
    SUITE: "6fe940935fd3c27f99cfa49b86098b7d2af9450b182190323629bab514c81e9d",
    TABLES: "469f79121d87c1af2872f8d2a7229f9594b8beace4d841c917512ff444c465ca",
}
DATASETS = ["nam2022_dnmt3a", "gotsplice2023", "jakobsen2024_ch"]


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def fetch(url, dest, expected=None):
    for attempt in range(3):
        try:
            return fetch_once(url, dest, expected)
        except (HTTPError, URLError, TimeoutError) as error:
            if attempt == 2 or (
                isinstance(error, HTTPError)
                and error.code not in (429, 500, 502, 503, 504)
            ):
                raise
            time.sleep(2**attempt)


def fetch_once(url, dest, expected=None):
    if dest.is_file() and (expected is None or digest(dest) == expected):
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as tmp:
        path = Path(tmp.name)
    try:
        print(f"Downloading {dest.name}", flush=True)
        with urlopen(url, timeout=180) as response, path.open("wb") as stream:
            shutil.copyfileobj(response, stream)
            length = response.headers.get("Content-Length")
        if length and path.stat().st_size != int(length):
            raise IOError(f"Incomplete download: {dest.name}")
        if expected and digest(path) != expected:
            raise ValueError(f"SHA-256 mismatch: {dest.name}")
        if dest.suffix == ".gz":
            with gzip.open(path, "rb") as stream:
                while stream.read(1024 * 1024):
                    pass
        os.replace(path, dest)
    finally:
        path.unlink(missing_ok=True)
    return dest


def artifact(root, name):
    return fetch(RECORD + name, root / name, HASHES[name])


def use_suite(root):
    # zipimport loads the checksum-verified, versioned implementation directly.
    path = artifact(root, SUITE).resolve()
    sys.path.insert(0, str(path) + "/scOPE_Unified_Suite")


def prepare(root, name):
    use_suite(root)
    from scope_unified import external_data

    final = root / "prepared" / name
    outputs = ["counts.h5ad", "obs.csv", "cell_genotypes.csv", "provenance.json"]
    if final.exists():
        if all((final / f).is_file() for f in outputs):
            print(final)
            return
        raise ValueError(f"Incomplete prepared directory: {final}")
    source = external_data.SOURCES[name]
    raw = root / "raw" / name
    for gsm, files in source.get("files", {}).items():
        for item in files:
            filename = f"{gsm}_{item}"
            url = external_data.GEO.format(p=gsm[:-3] + "nnn", gsm=gsm, f=filename)
            fetch(url, raw / filename)
    for filename, fid in source.get("figshare", {}).items():
        fetch(f"https://ndownloader.figshare.com/files/{fid}", raw / filename)
    final.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=final.parent) as tmp:
        staged = Path(tmp) / name
        external_data.PREPARE[name](raw, staged)
        staged.rename(final)
    print(final)


def figure(root, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    frame = pd.read_excel(
        artifact(root, TABLES), sheet_name="S14b_GSE185991_per_patient"
    )
    data = frame.loc[frame.setting == "moments=all; cells=malignant"].copy()
    if not data.patient.is_unique or len(data) != 13:
        raise ValueError("Unexpected S14b patient rows")
    data = data.sort_values("NPM1")
    groups = data.NPM1_status.eq("wild type")
    with plt.rc_context(
        {"svg.fonttype": "none", "svg.hashsalt": "scope-v4", "font.size": 10}
    ):
        fig, ax = plt.subplots(figsize=(8, 3.8), layout="constrained")
        for mask, color, label in [
            (groups, "#416788", "WT, monosomy 7 (3)"),
            (~groups, "#ad4b26", "NPM1 mutant (10)"),
        ]:
            ax.scatter(data.patient[mask], data.NPM1[mask], color=color, label=label)
        ax.set(
            title="NPM1 program in diagnosis samples from GSE185991",
            xlabel="Patient",
            ylabel="Median malignant-cell program score",
        )
        ax.legend(frameon=False)
        ax.spines[["right", "top"]].set_visible(False)
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, metadata={"Date": None} if output.suffix == ".svg" else {})
        plt.close(fig)
    print(output)


def score(args):
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy import sparse

    use_suite(args.cache)
    from scope_unified.arms import reference
    from scope_unified.model import Base, ScopeProgram
    from scope_unified.singlecell import TargetCache, project

    for path in (args.bulk, args.labels):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            names = next(csv.reader(stream))[1:]
        if (
            not names
            or any(not name.strip() for name in names)
            or len(set(names)) != len(names)
        ):
            raise ValueError(f"Expected unique, nonempty column names in {path}")

    bulk = pd.read_csv(args.bulk, index_col=0)
    labels = pd.read_csv(args.labels, index_col=0)
    if not bulk.index.is_unique or not labels.index.is_unique:
        raise ValueError("Use one unique sample ID per patient")
    if bulk.shape[1] < 2:
        raise ValueError("Need at least two bulk genes for SVD")
    if not np.isfinite(bulk.to_numpy(dtype=float)).all():
        raise ValueError("Supply finite, log-scale bulk expression")
    if not bulk.index.equals(labels.index):
        if set(bulk.index) != set(labels.index):
            raise ValueError("Bulk and label sample IDs must match")
        labels = labels.reindex(bulk.index)
    y = labels[args.driver].dropna()
    if not y.isin([0, 1]).all() or min((y == 0).sum(), (y == 1).sum()) < 10:
        raise ValueError("Need binary labels and at least ten patients per class")
    a = ad.read_h5ad(args.cells)
    if not a.var_names.is_unique or not a.obs_names.is_unique or a.n_obs < 2:
        raise ValueError(
            "Supply unique gene symbols and cell IDs for at least two cells"
        )
    if not len(bulk.columns.intersection(a.var_names)):
        raise ValueError("No shared genes. Check gene identifiers and orientation.")
    values = a.X.data if sparse.issparse(a.X) else np.asarray(a.X)
    if (
        not np.isfinite(values).all()
        or (values < 0).any()
        or (np.floor(values) != values).any()
    ):
        raise ValueError("Expected raw nonnegative integer counts in X")
    # The reference recipe uses all target cells to estimate moments. These
    # placeholder masks are unused in that mode and are never exported.
    obs = pd.DataFrame(
        {"cell_id": a.obs_names, "healthy_donor": False, "is_malignant": False}
    )
    cache = TargetCache(a, obs, bulk.columns)
    base = Base(n_genes=0, k=30, seed=42).fit({"source": bulk}, bulk.columns)
    head = ScopeProgram(base, grid=[0.01, 0.1, 1.0, 10.0], seed=42).fit(y.index, y)
    latent, _, _ = project(cache, base, reference())
    scores = pd.Series(head.from_latent(latent), index=a.obs_names, name=args.driver)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    scores.to_csv(args.out, index_label="cell_id")
    print(
        f"{len(scores)} scores; {len(cache.genes)}/{len(base.genes)} source genes measured; "
        f"k={base.k_fit}; C={head.C}; output={args.out}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("data/preprint-v4"))
    cmds = parser.add_subparsers(dest="action", required=True)
    cmds.add_parser("fetch")
    prep = cmds.add_parser("prepare")
    prep.add_argument("dataset", choices=DATASETS)
    fig = cmds.add_parser("figure")
    fig.add_argument("--out", type=Path, default=Path("figures/npm1-patients.svg"))
    sc = cmds.add_parser("score")
    for name in ("bulk", "labels", "cells", "out"):
        sc.add_argument("--" + name, type=Path, required=True)
    sc.add_argument("--driver", required=True)
    args = parser.parse_args()
    if args.action == "fetch":
        for name in HASHES:
            print(artifact(args.cache, name))
    elif args.action == "prepare":
        prepare(args.cache, args.dataset)
    elif args.action == "figure":
        figure(args.cache, args.out)
    else:
        score(args)


if __name__ == "__main__":
    main()
