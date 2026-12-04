"""Format parcel-average age effects as Supplementary Table S08 (TSV and PNG).

Data are parcel-averaged MEG parameters from the basic model, excluding
the five participants identified as having fallen asleep or showing marked
sleepiness. Exclusions were applied in the saved analysis; these scripts
do not select participants.

Read data/tables_source_data/supplementary/table_s08_source_data.tsv and save
results/tables/supplementary/Table_S08.tsv and Table_S08.png. Display the saved
Corrected_p values, with significant corrected p-values (< 0.05) in bold.
No fitting or p-value correction is performed. Rendering requires Matplotlib.

Run from the repository root:
    python scripts/09_tables/supplementary/table_s08.py
"""

import csv
import math
from pathlib import Path
import sys


TABLES_DIR = Path(__file__).resolve().parents[1]
if str(TABLES_DIR) not in sys.path:
    sys.path.insert(0, str(TABLES_DIR))

from table_02 import AGE_EFFECTS, format_number
from table_style import save_table_png


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s08_source_data.tsv"
)
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/supplementary/Table_S08.tsv"
PNG_FILE = OUTPUT_FILE.with_suffix(".png")
CORRECTED_P_COLUMN = "Corrected_p"
PARAMETERS = {
    "exponent": "Exponent",
    "alpha_peak_frequency": "Alpha Peak Frequency",
    "alpha_band_power": "Alpha Band Power",
    "beta_peak_frequency": "Beta Peak Frequency",
    "beta_band_power": "Beta Band Power",
    "low_alpha_peak_frequency": "Low Alpha Peak Frequency",
    "low_alpha_band_power": "Low Alpha Band Power",
    "low_beta_band_power": "Low Beta Band Power",
    "high_beta_peak_frequency": "High Beta Peak Frequency",
    "high_beta_band_power": "High Beta Band Power",
}


def read_source_data():
    """Validate and group the combined parcel-average age-effect statistics."""
    numeric_columns = ("Estimate", "SE", "T-stat", "DF", "P-val", CORRECTED_P_COLUMN)
    required = {"parameter", "Variable", "Effect", *numeric_columns}
    grouped = {parameter: {} for parameter in PARAMETERS}
    with SOURCE_FILE.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{SOURCE_FILE}: missing columns {sorted(missing)}")
        for row in reader:
            parameter, effect = row["parameter"], row["Effect"]
            if parameter not in grouped or effect not in AGE_EFFECTS:
                raise ValueError(f"{SOURCE_FILE}: unexpected parameter/effect {parameter}/{effect}")
            variable = "parcel_average"
            if row["Variable"] != variable:
                raise ValueError(f"{SOURCE_FILE}: expected parcel-average variable {variable}")
            if effect in grouped[parameter]:
                raise ValueError(f"{SOURCE_FILE}: duplicate {parameter}/{effect}")
            try:
                values = {name: float(row[name]) for name in numeric_columns}
            except (TypeError, ValueError) as error:
                raise ValueError(f"{SOURCE_FILE}: nonnumeric values for {parameter}/{effect}") from error
            if not all(math.isfinite(value) for value in values.values()):
                raise ValueError(f"{SOURCE_FILE}: nonfinite values for {parameter}/{effect}")
            if values["SE"] < 0 or values["DF"] <= 0:
                raise ValueError(f"{SOURCE_FILE}: invalid SE or df for {parameter}/{effect}")
            if not all(0 <= values[name] <= 1 for name in ("P-val", CORRECTED_P_COLUMN)):
                raise ValueError(f"{SOURCE_FILE}: invalid p-value for {parameter}/{effect}")
            grouped[parameter][effect] = values
    for parameter, effects in grouped.items():
        missing = set(AGE_EFFECTS).difference(effects)
        if missing:
            raise ValueError(f"{SOURCE_FILE}: {parameter} missing age effects {sorted(missing)}")
    return grouped


def create_table():
    """Return four columns with a parameter heading and three age-effect rows."""
    source_data = read_source_data()
    rows = [
        ["Parameter / Age effect", "Parameter Estimate, a.u./Hz p.a. (SE)",
         "T-statistic (df)", "P-value uncorrected (corrected)"],
    ]
    for parameter, label in PARAMETERS.items():
        effects = source_data[parameter]
        rows.append([label, "", "", ""])
        for effect in AGE_EFFECTS:
            values = effects[effect]
            corrected = f"({format_number(values['Corrected_p'])})"
            if values["Corrected_p"] < 0.05:
                corrected = f"**{corrected}**"
            rows.append([
                effect,
                f"{format_number(values['Estimate'])} ({format_number(values['SE'])})",
                f"{values['T-stat']:.2f} ({values['DF']:.1f})",
                f"{format_number(values['P-val'])} {corrected}",
            ])
    return rows


def main():
    """Validate the source data and save the formatted supplementary TSV and PNG."""
    rows = create_table()
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    save_table_png(rows, PNG_FILE, column_widths=[0.24, 0.30, 0.20, 0.26])
    with OUTPUT_FILE.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows(rows)
    print(f"Saved {OUTPUT_FILE}")
    print(f"Saved {PNG_FILE}")


if __name__ == "__main__":
    main()
