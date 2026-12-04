"""Format high-beta (20–30 Hz) power/frequency age effects as Table S14.

Read data/tables_source_data/supplementary/table_s14_source_data.tsv and save
results/tables/supplementary/Table_S14.tsv and Table_S14.png. Use the two-parameter,
four-model layout and numerical formatting of Tables 03 and 04. Display saved
Corrected_p values, bolding those below 0.05. No fitting, residualisation or
p-value correction is recomputed. Rendering requires Matplotlib.

Run from the repository root:
    python scripts/09_tables/supplementary/table_s14.py
"""

import csv
import math
from pathlib import Path
import sys


TABLES_DIR = Path(__file__).resolve().parents[1]
if str(TABLES_DIR) not in sys.path:
    sys.path.insert(0, str(TABLES_DIR))

from table_02 import AGE_EFFECTS
from table_03 import MODELS, format_effect
from table_style import save_table_png


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s14_source_data.tsv"
)
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/supplementary/Table_S14.tsv"
PARAMETERS = ("high_beta_band_power", "high_beta_peak_frequency")
EFFECTS = AGE_EFFECTS


def read_source_data():
    """Validate and group the 24 saved model/parameter/age-effect rows."""
    numeric_columns = ("Estimate", "SE", "T-stat", "DF", "P-val", "Corrected_p")
    required = {"model", "parameter", "Variable", "Effect", *numeric_columns}
    grouped = {model: {parameter: {} for parameter in PARAMETERS}
               for model in MODELS.values()}
    with SOURCE_FILE.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{SOURCE_FILE}: missing columns {sorted(missing)}")
        for row in reader:
            model, parameter, effect = row["model"], row["parameter"], row["Effect"]
            if model not in grouped or effect not in EFFECTS:
                raise ValueError(f"{SOURCE_FILE}: unexpected {model}/{effect}")
            if parameter not in PARAMETERS or row["Variable"] != "parcel_average":
                raise ValueError(f"{SOURCE_FILE}: unexpected parameter or Variable")
            if effect in grouped[model][parameter]:
                raise ValueError(f"{SOURCE_FILE}: duplicate {model}/{effect}")
            try:
                values = {name: float(row[name]) for name in numeric_columns}
            except (TypeError, ValueError) as error:
                raise ValueError(f"{SOURCE_FILE}: nonnumeric {model}/{effect}") from error
            if not all(math.isfinite(value) for value in values.values()):
                raise ValueError(f"{SOURCE_FILE}: nonfinite {model}/{effect}")
            if values["SE"] < 0 or values["DF"] <= 0:
                raise ValueError(f"{SOURCE_FILE}: invalid SE or df for {model}/{effect}")
            if not all(0 <= values[name] <= 1 for name in ("P-val", "Corrected_p")):
                raise ValueError(f"{SOURCE_FILE}: invalid p-value for {model}/{effect}")
            grouped[model][parameter][effect] = values
    for model, parameters in grouped.items():
        for parameter, effects in parameters.items():
            missing = set(EFFECTS).difference(effects)
            if missing:
                raise ValueError(f"{SOURCE_FILE}: {model}/{parameter} missing effects {sorted(missing)}")
    return grouped


def create_table():
    """Return seven columns with high-beta power/frequency and four model blocks."""
    source_data = read_source_data()
    rows = [
        ["", "High Beta Power", "", "", "High Beta Frequency", "", ""],
        ["", "Parameter Estimate, a.u. p.a. (SE)", "T-statistic (df)",
         "P-value uncorrected (corrected)", "Parameter Estimate, Hz p.a. (SE)",
         "T-statistic (df)", "P-value uncorrected (corrected)"],
        ["Model / Age Effect", "", "", "", "", "", ""],
    ]
    for label, model in MODELS.items():
        rows.append([label, "", "", "", "", "", ""])
        for effect in EFFECTS:
            rows.append([
                effect,
                *format_effect(source_data[model]["high_beta_band_power"][effect]),
                *format_effect(source_data[model]["high_beta_peak_frequency"][effect]),
            ])
    return rows


def main():
    """Validate the source data and write the publication TSV and PNG."""
    rows = create_table()
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    save_table_png(rows, OUTPUT_FILE.with_suffix(".png"), header_rows=(0, 1, 2),
                   column_widths=[0.14, 0.17, 0.12, 0.14, 0.17, 0.12, 0.14],
                   figure_width=21)
    with OUTPUT_FILE.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows(rows)
    print(f"Saved {OUTPUT_FILE}")
    print(f"Saved {OUTPUT_FILE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
