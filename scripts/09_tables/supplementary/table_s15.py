"""Format sex effects on parcel-averaged high-beta (20–30 Hz) power as Table S15.

Read data/tables_source_data/supplementary/table_s15_source_data.tsv.
Display sex1 and the residualised sex-by-age terms SexByA0_r, SexBydA_r and
SexByA0dA_r for Basic, Empty-room, Cardiac and 6-covariate LME models.
Save results/tables/supplementary/Table_S15.tsv and Table_S15.png using the
shared table style. Display each model's saved Corrected_p values and bold
those below 0.05. Reuse Table 03 numerical formatting. No fitting,
residualisation, contrast coding or correction is recomputed.

Run from the repository root:
    python scripts/09_tables/supplementary/table_s15.py
"""

import csv
import math
from pathlib import Path
import sys


TABLES_DIR = Path(__file__).resolve().parents[1]
if str(TABLES_DIR) not in sys.path:
    sys.path.insert(0, str(TABLES_DIR))

from table_03 import MODELS, format_effect
from table_style import save_table_png


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s15_source_data.tsv"
)
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/supplementary/Table_S15.tsv"
PARAMETER = "high_beta_band_power"
EFFECTS = ("sex1", "SexByA0_r", "SexBydA_r", "SexByA0dA_r")


def read_source_data():
    """Validate and group the 16 saved model/effect coefficient rows."""
    numeric_columns = ("Estimate", "SE", "T-stat", "DF", "P-val", "Corrected_p")
    required = {"model", "parameter", "Variable", "Effect", *numeric_columns}
    grouped = {model: {} for model in MODELS.values()}
    with SOURCE_FILE.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{SOURCE_FILE}: missing columns {sorted(missing)}")
        for row in reader:
            model, effect = row["model"], row["Effect"]
            if model not in grouped or effect not in EFFECTS:
                raise ValueError(f"{SOURCE_FILE}: unexpected {model}/{effect}")
            if row["parameter"] != PARAMETER or row["Variable"] != "parcel_average":
                raise ValueError(f"{SOURCE_FILE}: unexpected parameter or Variable")
            if effect in grouped[model]:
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
            grouped[model][effect] = values
    for model, effects in grouped.items():
        missing = set(EFFECTS).difference(effects)
        if missing:
            raise ValueError(f"{SOURCE_FILE}: {model} missing effects {sorted(missing)}")
    return grouped


def create_table():
    """Return the high-beta-power title, column headings and four model blocks."""
    source_data = read_source_data()
    rows = [["High Beta Power", "", "", ""],
            ["Model / Age Effect", "Parameter Estimate a.u. p.a. (SE)",
             "T-statistic (df)", "P-value uncorrected (corrected)"]]
    for label, model in MODELS.items():
        rows.append([label, "", "", ""])
        for effect in EFFECTS:
            rows.append([effect, *format_effect(source_data[model][effect])])
    return rows


def main():
    """Validate the source data and write the publication TSV and PNG."""
    rows = create_table()
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    save_table_png(rows, OUTPUT_FILE.with_suffix(".png"), header_rows=(1,),
                   column_widths=[0.24, 0.30, 0.20, 0.26])
    with OUTPUT_FILE.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows(rows)
    print(f"Saved {OUTPUT_FILE}")
    print(f"Saved {OUTPUT_FILE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
