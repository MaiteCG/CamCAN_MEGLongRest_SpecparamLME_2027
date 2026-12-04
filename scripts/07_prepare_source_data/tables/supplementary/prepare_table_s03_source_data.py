"""Export ECG parameter statistics for Supplementary Table S03.

Read the combined corrected_stats.tsv and select ECG age effects.
Save all parameters as rows in one source file, preserving statistical values.

Run from the repository root:
    python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s03_source_data.py

Save data/tables_source_data/supplementary/table_s03_source_data.tsv. Add a canonical
parameter column for the table formatter, keeping the original Variable column
and the saved corrected-p column. Existing exports are replaced. No statistics
are computed, rounded or corrected.
"""

import csv
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
SOURCE_FILE = Path(
    "/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/"
    "aperiodic_filt0.1-145Hz_fs300Hz/stats/new/"
    "lme_maxT_finley_2betas_ECGlikemeg_10000rand_resid/corrected_stats.tsv"
)
OUTPUT_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s03_source_data.tsv"
)
MEGTYPE = "ECG"
AGE_EFFECTS = ("A0", "dA", "A0:dA")
PARAMETERS = ("exponent", "theta_peak_frequency", "theta_band_power")


def main():
    """Validate all parameter subsets, then save them without numerical conversion."""
    with SOURCE_FILE.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        required = {
            "Variable", "Effect", "Estimate", "SE", "DF", "T-stat", "P-val",
            "Corrected_p",
        }
        missing = required.difference(columns)
        if missing:
            raise ValueError(f"{SOURCE_FILE}: missing columns {sorted(missing)}")
        source_rows = list(reader)
    output_rows = []
    for parameter in PARAMETERS:
        # Sensor outputs use peak_freq; the shared table formatter uses peak_frequency.
        original_parameter = parameter.replace("_peak_frequency", "_peak_freq")
        variable = f"{original_parameter}_{MEGTYPE}"
        rows = [
            dict(row, parameter=parameter) for row in source_rows
            if row["Variable"] == variable and row["Effect"] in AGE_EFFECTS
        ]
        if not rows:
            raise ValueError(f"{SOURCE_FILE}: no rows for {variable}")
        effects = [row["Effect"] for row in rows]
        if len(effects) != len(set(effects)):
            raise ValueError(f"{SOURCE_FILE}: duplicate effects for {variable}")
        if not set(AGE_EFFECTS).issubset(effects):
            raise ValueError(f"{SOURCE_FILE}: missing age effects for {variable}")
        by_effect = {row["Effect"]: row for row in rows}
        output_rows.extend(by_effect[effect] for effect in AGE_EFFECTS)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_FILE.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["parameter", *columns], delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Saved {len(output_rows)} rows to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
