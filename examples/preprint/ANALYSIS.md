# Paper figures and program evaluation

Install the candidate or the checkout in Python 3.11 or 3.12. In the repository use `python -m pip install -r examples/preprint/requirements.txt -e ".[paper]"`. Commands use the checksum-verified workbook and published analysis suite from Zenodo record 24805405. The first invocation needs internet access. Use `scope-paper --cache E:\data\scope-paper gallery` to choose the cache location.

| Command | Output |
|---|---|
| `scope-paper gallery` | Figures 2, 3, 4, 9, S3, S4, S5, S7, S8, S9, S10 and S12 as PDF, SVG and PNG |
| `scope-paper gallery --figures 4 S5 --out selected` | Program anatomy and the matched-method comparison |
| `scope-paper genes --driver TP53 --recipe M2 --out tp53` | All deposited S6c rows for this recipe and driver plus the ten highest-ranked genes in each direction |
| `scope-paper evaluate-paper` | Worked NPM1 diagnosis example from S13b with cell calls, per-patient results and paired patient plot |

Use `scope-paper genes --driver ALL --recipe M2 --out all-drivers` to export the full deposited M2 ranking table and a signed-weight plot for each included program.

The figure command runs the archived plotting functions on their corresponding worksheets. These are redraws from the reported values. Font and layout can vary by system. Several other figures require per-cell embeddings or intermediate scores beyond the workbook. See README.md here for the raw-data workflow.

## Which genes drive my scores?

```sh
scope-paper score --bulk bulk_log_expression.csv --labels bulk_labels.csv --cells tumor_counts.h5ad --driver NPM1 --out scores.csv --explain explanation
```

Add `--cell CELL_ID` for one named cell. The scorer exports every fitted gene, whether the target measured it, its signed standardized model weight and its mean absolute contribution across target cells. A contribution multiplies the weight by the cell's aligned and clipped expression. The command verifies for every cell that these terms plus the intercept reproduce its score. The three views show signed model weights, average contribution magnitude, and optionally signed contributions to one cell. Target composition affects the averages. These are explanations of the fitted model, not causal effects.

## Compare held-out predictions

```sh
scope-paper evaluate --input predictions.csv --methods scOPE expression_logistic --out comparison
```

Use one target cohort, one driver and one unique cell per row. Required columns are cell_id, patient, call, and one numeric score column per method. Higher scores must mean stronger mutant-associated expression. Supply scores from frozen models or out-of-patient predictions. For transcript genotype evidence use mut for mutant-only, both for both alleles, wt for WT-only and none for neither. The command counts mut and both as positive, wt as negative, and excludes none. RNA WT-only evidence can include allelic dropout.

All methods are compared on cells with finite scores for every listed method. The label audit counts used and excluded calls. Per-patient CSV rows include class counts, prevalence, AUROC and average precision (AUPRC). Single-class patients have undefined performance. Each informative patient gets equal weight in the macro summary. Differences are method minus the first listed method. Intervals are descriptive percentile bootstraps with 2,000 patient resamples; small patient counts limit precision. Patient influence omits one patient at a time from evaluation without retraining. The paired plot connects methods evaluated in the same patient.

The S13b example uses every diagnosis cell in that worksheet and its deposited allele call. Compare its results only with analyses using the same compartment, patients and eligibility rules.

## Experimental bulk phenotype models

Use `scope-paper drug-demo --out drug-demo` for a public worked example. It downloads the pinned mixOmics multidrug dataset and predicts thioguanine activity (NSC 752) from 48 ABC transporter expression measurements across the NCI-60 cell lines. Each tissue class is held out in turn. The recorded response scale is preserved. See compound_catalog.csv for compound identifiers, names and measured line counts. Choose another with `--compound ID`. These experiments describe cell-line assay response. Clinical benefit requires separate patient outcome data. Treat comparisons selected after screening many compounds as exploratory and validate independently.

For a measured ex vivo endpoint, supply one pre-treatment expression profile and one measured response per patient for a single drug, dose convention and assay. Keep untested responses blank. Specify whether larger values mean sensitivity or resistance. Combine technical replicates using a prespecified rule before exporting. Include cohort or center in the metadata to hold it out.

```sh
scope-paper phenotype --bulk log_expression.csv --labels drug_assays.csv --endpoint venetoclax_AUC --task continuous --holdout-group center --out venetoclax
scope-paper phenotype --bulk log_expression.csv --labels cytogenetics.csv --karyotype gse6891 --endpoint trisomy8 --task binary --out trisomy8
scope-paper phenotype --bulk log_expression.csv --labels pathology.csv --endpoint independently_measured_subtype --task binary --predict new_tumors.csv --out subtype
```

The first CSV column is the same independent-unit ID in both files. Bulk genes are columns, on a common log-expression scale. One column in the labels file holds the outcome (0/1 for binary, numeric for continuous). For GSE6891, AMLCG and Lund the optional archived karyotype adapters read karyotype, cytogenetics and Karyotype, respectively. They derive eligible positives and normal-karyotype controls for the specified aberration. Use the adapter matching the cohort's coding. For other cohorts supply reviewed binary calls. Suitable additional endpoints include fusion status confirmed by an independent assay or pathology-defined subtype. Expression-derived labels measure agreement with the labeling algorithm.

The experimental benchmark fits imputation, scaling and up to 30 principal components within each training fold. It compares the latent logistic/ridge model against full-expression logistic/ridge and the training mean. Hyperparameters are fixed. Without a holdout group, it uses five patient folds, stratified for binary outcomes. Inspect held-out predictions and their fold assignments before pooling across tissues or cohorts. For cytogenetics, the manuscript's full, trans-only and dosage comparisons are in Figure 9 and the archived suite. The new generic benchmark uses the genes in your supplied matrix. A second run after removing affected-chromosome genes can test the contribution of cis dosage.

Optional new-sample predictions use all labeled training samples after evaluation. Supply bulk expression in the training gene namespace and measurement scale. These predictions and CV results are experimental outputs separate from the reported preprint analyses.

Source for the public drug example: [mixOmics multidrug](https://github.com/mixOmicsTeam/mixOmics/blob/6e148b5912fe8f4da73e8cc0413c0c3e9638589f/data/multidrug.rda).
