"""Format covariate age effects as Supplementary Table S05 (TSV and PNG).

Read data/tables_source_data/supplementary/table_s05_source_data.tsv and save
results/tables/supplementary/Table_S05.tsv and Table_S05.png.
Head position and movement use LMEs; time-invariant TIV uses participant-level OLS.
Display saved p-val_Bonferroni: five covariates for A0, four for dA and A0:dA.
Bold corrected p-values below 0.05. No fitting or correction is performed.
Match the reference's precision, including integer TIV estimates/SE and three
significant digits for corrected p-values in scientific notation.
PNG rendering requires Matplotlib and uses the shared manuscript table style.

Run from the repository root:
    python scripts/09_tables/supplementary/table_s05.py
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
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s05_source_data.tsv"
)
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/supplementary/Table_S05.tsv"
CORRECTED_P_COLUMN = "p-val_Bonferroni"
COVARIATES = {
    "headposx": "Head position (x)",
    "headposy": "Head position (y)",
    "headposz": "Head position (z)",
    "headmov": "Head movement",
    "tiv": "Total intracranial volume",
}
CORRECTION_NOTE = (
    "* Bonferroni correction across covariates separately for each age effect: "
    "5 tests for A0; 4 each for dA and A0:dA."
)


def read_source_data():
    """Validate all expected covariate effects and saved Bonferroni p-values."""
    numeric_columns = ("Estimate", "SE", "T-stat", "DF", "p-val", CORRECTED_P_COLUMN)
    required = {"Covariate", "Effect", "Model", "N_tests", *numeric_columns}
    grouped = {covariate: {} for covariate in COVARIATES}
    with SOURCE_FILE.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{SOURCE_FILE}: missing columns {sorted(missing)}")
        for row in reader:
            covariate, effect = row["Covariate"], row["Effect"]
            expected_effects = ("A0",) if covariate == "tiv" else AGE_EFFECTS
            if covariate not in grouped or effect not in expected_effects:
                raise ValueError(f"{SOURCE_FILE}: unexpected {covariate}/{effect}")
            if effect in grouped[covariate]:
                raise ValueError(f"{SOURCE_FILE}: duplicate {covariate}/{effect}")
            if row["Model"] != ("OLS" if covariate == "tiv" else "LME"):
                raise ValueError(f"{SOURCE_FILE}: unexpected model for {covariate}")
            if int(row["N_tests"]) != (5 if effect == "A0" else 4):
                raise ValueError(f"{SOURCE_FILE}: unexpected correction family size")
            try:
                values = {name: float(row[name]) for name in numeric_columns}
            except (TypeError, ValueError) as error:
                raise ValueError(f"{SOURCE_FILE}: nonnumeric {covariate}/{effect}") from error
            if not all(math.isfinite(value) for value in values.values()):
                raise ValueError(f"{SOURCE_FILE}: nonfinite {covariate}/{effect}")
            if values["SE"] < 0 or values["DF"] <= 0:
                raise ValueError(f"{SOURCE_FILE}: invalid SE or df for {covariate}/{effect}")
            if not all(0 <= values[name] <= 1 for name in ("p-val", CORRECTED_P_COLUMN)):
                raise ValueError(f"{SOURCE_FILE}: invalid p-value for {covariate}/{effect}")
            grouped[covariate][effect] = values
    for covariate, effects in grouped.items():
        expected_effects = ("A0",) if covariate == "tiv" else AGE_EFFECTS
        if set(effects) != set(expected_effects):
            raise ValueError(f"{SOURCE_FILE}: missing effects for {covariate}")
    return grouped


def format_corrected_p(value):
    """Use three significant digits for scientific corrected p-values."""
    if 0 < value < 0.0001:
        mantissa, exponent = f"{value:.2e}".split("e")
        return f"{mantissa.rstrip('0').rstrip('.')} x 10^{int(exponent)}"
    return format_number(value)


def create_table():
    """Return formatted covariate sections and the Bonferroni footnote."""
    source_data = read_source_data()
    rows = [["Covariate / Age Effect", "Parameter Estimate mm/mm3 p.a. (SE)",
             "T-statistic (df)", "P-value uncorrected (corrected*)"]]
    for covariate, label in COVARIATES.items():
        rows.append([label, "", "", ""])
        for effect in (("A0",) if covariate == "tiv" else AGE_EFFECTS):
            values = source_data[covariate][effect]
            estimate = (f"{values['Estimate']:.0f}" if covariate == "tiv"
                        else format_number(values["Estimate"]))
            se = (f"{values['SE']:.0f}" if covariate == "tiv"
                  else format_number(values["SE"]))
            t_stat = f"{values['T-stat']:.2f}".rstrip("0").rstrip(".")
            corrected = f"({format_corrected_p(values[CORRECTED_P_COLUMN])})"
            if values[CORRECTED_P_COLUMN] < 0.05:
                corrected = f"**{corrected}**"
            rows.append([effect, f"{estimate} ({se})",
                         f"{t_stat} ({values['DF']:.1f})",
                         f"{format_number(values['p-val'])} {corrected}"])
    return rows


def main():
    """Validate and save the formatted covariate TSV and publication PNG."""
    rows = create_table()
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    save_table_png(rows, OUTPUT_FILE.with_suffix(".png"),
                   column_widths=[0.24, 0.30, 0.18, 0.28], footnote=CORRECTION_NOTE)
    with OUTPUT_FILE.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerows(rows)
        writer.writerow([CORRECTION_NOTE, "", "", ""])
    print(f"Saved {OUTPUT_FILE}")
    print(f"Saved {OUTPUT_FILE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
