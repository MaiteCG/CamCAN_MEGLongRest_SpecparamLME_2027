"""Export covariate age-effect statistics for Supplementary Table S05.

Read meglong_covariates_LME_age_results.tsv saved by
scripts/06_statistical_analyses/covariates/meglong_covariates_LME_age_updated.py.
Retain all original columns, numerical strings and correction methods in
data/tables_source_data/supplementary/table_s05_source_data.tsv.
Export three age effects for head position (x, y, z) and head movement,
and only A0 for time-invariant total intracranial volume (TIV).
No models or corrections are recomputed. Existing exports are replaced.

Run from the repository root:
    python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s05_source_data.py
Use --source-file to override the external summary path.
"""

import argparse
import csv
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
SOURCE_FILE = Path(
    "/imaging/camcan/sandbox/mc06/data/meglong_covariates_LME_age_results.tsv"
)
OUTPUT_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s05_source_data.tsv"
)
COVARIATES = ("headposx", "headposy", "headposz", "headmov", "tiv")
AGE_EFFECTS = ("A0", "dA", "A0:dA")


def main():
    """Validate the 13 expected covariate/effect pairs before exporting unchanged."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-file", type=Path, default=SOURCE_FILE)
    args = parser.parse_args()
    with args.source_file.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        required = {
            "Covariate", "Effect", "Model", "Estimate", "SE", "DF", "T-stat",
            "p-val", "p-val_Bonferroni", "N_tests", "N_subjects", "N_observations",
        }
        missing = required.difference(columns)
        if missing:
            raise ValueError(f"{args.source_file}: missing columns {sorted(missing)}")
        grouped = {}
        for row in reader:
            covariate, effect = row["Covariate"], row["Effect"]
            expected_effects = ("A0",) if covariate == "tiv" else AGE_EFFECTS
            if covariate not in COVARIATES or effect not in expected_effects:
                raise ValueError(f"{args.source_file}: unexpected {covariate}/{effect}")
            key = (covariate, effect)
            if key in grouped:
                raise ValueError(f"{args.source_file}: duplicate {covariate}/{effect}")
            if row["Model"] != ("OLS" if covariate == "tiv" else "LME"):
                raise ValueError(f"{args.source_file}: unexpected model for {covariate}")
            if int(row["N_tests"]) != (5 if effect == "A0" else 4):
                raise ValueError(f"{args.source_file}: unexpected correction family size")
            grouped[key] = row
    output_rows = []
    for covariate in COVARIATES:
        for effect in (("A0",) if covariate == "tiv" else AGE_EFFECTS):
            if (covariate, effect) not in grouped:
                raise ValueError(f"{args.source_file}: missing {covariate}/{effect}")
            output_rows.append(grouped[covariate, effect])
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_FILE.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Saved {len(output_rows)} rows to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
