"""Recreate table-backed figures with the archived manuscript plotting functions."""

from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

# Each pair identifies a deposited worksheet and its filename in the analysis suite.
FIGURES = {
    "2": [("S1", "Supplementary_Table_S1_bulk_model_audit")],
    "3": [
        ("S2", "bulk_within_cohort_cv"),
        ("S3a", "bulk_leave_one_cohort_out"),
        ("S4", "bulk_nuisance"),
        ("S5a", "comutation_conditional"),
    ],
    "4": [
        ("S6a", "anatomy_set_enrichment"),
        ("S6b", "anatomy_malignancy_axis"),
        ("S6c", "anatomy_top_genes"),
    ],
    "9": [
        ("S12b", "cyto_bulk_cv"),
        ("S12d", "cyto_inferred_cnv"),
        ("S12e", "cyto_sc_per_person"),
    ],
    "S3": [("S10a", "resolution_pseudobulk"), ("S10b", "resolution_metacells")],
    "S4": [("S10d", "resolution_decile_lift")],
    "S5": [("S10e", "resolution_comparators")],
    "S7": [("S9d", "resolution_label_noise")],
    "S8": [("S5b", "comutation_offtarget")],
    "S9": [("S12e", "cyto_sc_per_person")],
    "S10": [("S12h", "sweep_summary"), ("S12g", "power")],
    "S12": [
        ("S14b", "gse185991/gse185991_patient_medians"),
        ("S14a", "gse185991/gse185991_patient_level"),
        ("S14c", "robustness_alignment"),
    ],
}


def render(workbook, out, figures):
    from scope_unified import paper, paper_supp

    out.mkdir(parents=True, exist_ok=True)
    with pd.ExcelFile(workbook) as book, TemporaryDirectory() as stage:
        tables = Path(stage)
        for figure in dict.fromkeys(figures):
            for prefix, filename in FIGURES[figure]:
                sheet = next(s for s in book.sheet_names if s.split("_")[0] == prefix)
                dest = tables / (filename + ".csv")
                dest.parent.mkdir(parents=True, exist_ok=True)
                book.parse(sheet).to_csv(dest, index=False)
            if figure.startswith("S"):
                getattr(paper_supp, figure.lower())(tables, out)
            elif figure == "2":
                paper.figure2(tables, out, tables)
            else:
                getattr(paper, "figure" + figure)(tables, out)
