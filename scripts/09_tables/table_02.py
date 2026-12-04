"""Create the four-model aperiodic-exponent table from saved source statistics.

Run from the repository root:
    python scripts/09_tables/table_02.py

Read data/tables_source_data/table_02_exponent_{model}.tsv and save
results/tables/Table_02.tsv and Table_02.png. Corrected p-values below 0.05 have Markdown bold
markers; TSV does not support native font styling. No models or corrections
are recomputed, and source data remain unchanged.
"""

import csv
from decimal import Decimal
import math
from pathlib import Path

from table_style import save_table_png


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
SOURCE_DIR = REPOSITORY_ROOT / "data/tables_source_data"
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/Table_02.tsv"
MODEL_FILES = {
    "Basic Model": SOURCE_DIR / "table_02_exponent_basic.tsv",
    "Empty-room Model": SOURCE_DIR / "table_02_exponent_emptyroom.tsv",
    "Cardiac Model": SOURCE_DIR / "table_02_exponent_cardiac.tsv",
    "6-covariate Model": SOURCE_DIR / "table_02_exponent_sixcovariate.tsv",
}
AGE_EFFECTS = ("A0", "dA", "A0:dA")
COLUMNS = (
    "Model / Age Effect", "Parameter Estimate a.u. p.a. (SE)",
    "T-statistic (df)", "P-value uncorrected (corrected)",
)


def format_number(value):
    """Use two significant digits and scientific notation below 0.0001.

    Remove trailing decimal zeros to match the supplied publication layout.
    Scientific notation is plain text, e.g. '4.7 x 10^-5'.
    """
    rounded = Decimal(f"{value:.2g}")
    if rounded and abs(rounded) < Decimal("0.0001"):
        exponent = rounded.copy_abs().adjusted()
        mantissa = format(rounded.scaleb(-exponent), "f")
        if "." in mantissa:
            mantissa = mantissa.rstrip("0").rstrip(".")
        return f"{mantissa} x 10^{exponent}"
    result = format(rounded, "f")
    if "." in result:
        result = result.rstrip("0").rstrip(".")
    return "0" if rounded == 0 else result


def read_age_effects(path, parameter="exponent", corrected_p_column="Corrected_p"):
    """Validate three age effects, selecting an explicitly named saved correction.

    Return the selected p-values under Corrected_p for the formatters. The
    default preserves the correction column used by Tables 2, 3 and 4.
    """
    numeric_columns = ("Estimate", "SE", "T-stat", "DF", "P-val", corrected_p_column)
    required = {"Effect", "parameter", *numeric_columns}
    effects = {}
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in reader:
            if row["parameter"] != parameter:
                raise ValueError(f"{path}: expected {parameter} results only")
            effect = row["Effect"]
            if effect not in AGE_EFFECTS:
                continue
            if effect in effects:
                raise ValueError(f"{path}: duplicate effect {effect}")
            try:
                values = {name: float(row[name]) for name in numeric_columns}
            except (TypeError, ValueError) as error:
                raise ValueError(f"{path}: missing or nonnumeric values for {effect}") from error
            if not all(math.isfinite(value) for value in values.values()):
                raise ValueError(f"{path}: nonfinite values for {effect}")
            if corrected_p_column != "Corrected_p":
                values["Corrected_p"] = values.pop(corrected_p_column)
            if values["SE"] < 0 or values["DF"] <= 0:
                raise ValueError(f"{path}: invalid SE or df for {effect}")
            if not all(0 <= values[name] <= 1 for name in ("P-val", "Corrected_p")):
                raise ValueError(f"{path}: invalid p-value for {effect}")
            effects[effect] = values
    missing = set(AGE_EFFECTS).difference(effects)
    if missing:
        raise ValueError(f"{path}: missing age effects {sorted(missing)}")
    return effects


def create_table():
    """Return the title, four column headings, model headings and age-effect rows."""
    rows = [["Aperiodic Exponent", "", "", ""], list(COLUMNS)]
    for model, path in MODEL_FILES.items():
        effects = read_age_effects(path)
        rows.append([model, "", "", ""])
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
    """Validate all four sources before writing the publication-formatted TSV."""
    rows = create_table()
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    save_table_png(rows, OUTPUT_FILE.with_suffix(".png"),
                   header_rows=(1,), column_widths=[0.24, 0.30, 0.20, 0.26])
    with OUTPUT_FILE.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows(rows)
    print(f"Saved {OUTPUT_FILE}")
    print(f"Saved {OUTPUT_FILE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
