# Work with the scOPE v4 preprint

The paper uses bulk tumors with mutation labels to learn signed gene weights. A target cell's score measures expression of that program. Genotype evidence comes from a separate assay. The Python distribution is called scope-bio. The paper's independently versioned analysis suite is v2.1.2. This guide runs that archived model directly.

## Start from the published result

Run these commands from the repository root in a Python 3.11 or 3.12 environment. The same commands work in PowerShell and a POSIX shell.

```sh
python -m pip install -r examples/preprint/requirements.txt -e ".[paper]"
python examples/preprint/paper.py figure
```

The second command downloads Additional File 2, verifies the SHA-256 digest and redraws the patient scores from sheet S14b into `figures/npm1-patients.svg`. This plots reported patient medians. Recomputing those medians from counts requires the clinical metadata, trained model and independent-cohort analysis. In the workbook, S7 contains cell and patient endpoints, S8 the matched method comparisons, S9 the supervised references and dropout analyses, and S14 the independent cohort and alignment checks.

## Prepare public expression and genotypes

Each command downloads its cohort on demand and runs the paper's adapter. Start with one. Raw matrices can require substantial disk space and memory, especially GoT-Splice. Point the cache at a drive with room. Running the same command again reuses completed files.

```sh
python examples/preprint/paper.py --cache ./data/preprint-v4 prepare nam2022_dnmt3a
python examples/preprint/paper.py --cache ./data/preprint-v4 prepare gotsplice2023
python examples/preprint/paper.py --cache ./data/preprint-v4 prepare jakobsen2024_ch
```

| Dataset | Public source | Genotype evidence |
|---|---|---|
| Nam et al., DNMT3A clonal hematopoiesis | GEO GSE158067 | Targeted transcript UMIs |
| GoT-Splice | GEO GSE204845 | Targeted transcript UMIs |
| Jakobsen et al., TARGET-seq+ | Oxford figshare records 23576379, 23576262, 23576421 | Author consensus, DNA and transcript amplicons |

Under `prepared/<dataset>/` you get raw counts in `counts.h5ad`, cell and patient annotations in `obs.csv`, measured calls in `cell_genotypes.csv`, and a provenance record. A GoT cell with any mutant UMI, including both alleles, gets label 1. WT-only gets 0. Cells with neither are excluded from labeled comparisons. WT-only transcript evidence is susceptible to allelic dropout. The TARGET-seq+ adapter uses the deposited consensus calls and excludes ambiguous calls under its published rules.

## Apply the reference recipe to a new cancer cohort

Supply log-scale bulk expression in a CSV with one unique patient/sample ID per row and unique gene symbols as columns. Supply a second CSV with identical IDs in its first column and one driver per column (1, 0 or blank for unknown). Use one diagnosis sample per patient. Select these samples and establish which negatives were assayed before exporting labels. Target counts belong in the X matrix of an H5AD file with unique cell IDs and gene symbols in the same namespace as bulk. Supply all measured target genes so library-size normalization uses the full library.

```sh
python examples/preprint/paper.py score --bulk bulk_log_expression.csv --labels bulk_labels.csv --cells tumor_counts.h5ad --driver TP53 --out figures/TP53_cell_scores.csv
```

Use bulk and single-cell material from the same cancer for an in-disease transfer experiment. The script fits the base on the source cohort, tunes the classifier on known labels, normalizes target cells to 10,000 counts and log-transforms, aligns using pooled target moments, clips to training quantiles, and exports one signed logit per cell. It reports the measured gene overlap. Absolute scores depend on target composition. Assess independent patients or cohorts before interpreting performance. The general package API also supports other preprocessing and classifier choices.

## Reproduce the complete paper

```sh
python examples/preprint/paper.py fetch
python -m zipfile -e data/preprint-v4/scOPE_Unified_Suite_v2.1.2.zip data/preprint-v4/analysis
```

Use the extracted suite's README and config.json for stage order, R comparator dependencies, supplementary scripts, and expected inputs. The canonical six bulk matrices, frozen historical 651-sample input, patient labels and certain original per-cell scores are separate inputs. Replace the workstation paths in config.json with your prepared data paths and run the suite from its extracted directory. Set the van Galen clinical Table S1 override when reproducing patient-level validation. Read the cohort access conditions before using controlled data. The main comparison uses the 443-patient BeatAML reference recipe. The original-model TP53 and Petti analyses have their own provenance. The independent GSE185991 and longitudinal analyses use the corresponding scripts under scripts/. A successful run on a new cohort is an application of the method and does not establish replication of a manuscript panel.

Use the versioned archive cited by the current preprint for all downloads in this guide. [Zenodo record 24805405](https://doi.org/10.5281/zenodo.24805405) · [bioRxiv v4](https://www.biorxiv.org/content/10.64898/2026.07.24.740598v4)
