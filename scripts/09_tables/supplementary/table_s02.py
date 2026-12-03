"""Format empty-room parameter age effects as Supplementary Table S02.

Read data/tables_source_data/supplementary/table_s02_source_data.tsv and save
results/tables/supplementary/Table_S02.tsv. Use the same numerical precision
as Table 2, with one section per parameter and plain-text p-values.
Display Corrected_p_megtype, the saved channel-type-specific correction,
to match the supplied gradiometer table. No correction is recomputed.
Statistics are read as saved; no fitting or p-value correction is performed.

Run from the repository root:
    python scripts/09_tables/supplementary/table_s02.py
"""

import csv
import math
from pathlib import Path
import sys


TABLES_DIR = Path(__file__).resolve().parents[1]
if str(TABLES_DIR) not in sys.path:
    sys.path.insert(0, str(TABLES_DIR))

from table_02 import AGE_EFFECTS, format_number


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s02_source_data.tsv"
)
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/supplementary/Table_S02.tsv"
CORRECTED_P_COLUMN = "Corrected_p_megtype"
BANDS = ("theta", "alpha", "beta", "low_alpha", "high_alpha",
         "low_beta", "high_beta", "gamma")
PARAMETERS = {
    "exponent": "Exponent",
}
for band in BANDS:
    label = band.replace("_", " ").title()
    PARAMETERS[f"{band}_peak_frequency"] = f"{label} Peak Frequency"
    PARAMETERS[f"{band}_band_power"] = f"{label} Band Power"


def read_source_data():
    """Validate and group the combined gradiometer age-effect statistics."""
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
            variable = parameter.replace("_peak_frequency", "_peak_freq") + "_grad"
            if row["Variable"] != variable:
                raise ValueError(f"{SOURCE_FILE}: expected gradiometer variable {variable}")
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
            values["Corrected_p"] = values.pop(CORRECTED_P_COLUMN)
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
            rows.append([
                effect,
                f"{format_number(values['Estimate'])} ({format_number(values['SE'])})",
                f"{values['T-stat']:.2f} ({values['DF']:.1f})",
                f"{format_number(values['P-val'])} ({format_number(values['Corrected_p'])})",
            ])
    return rows


def main():
    """Validate every source table, then save the formatted supplementary TSV."""
    rows = create_table()
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_FILE.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows(rows)
    print(f"Saved {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
