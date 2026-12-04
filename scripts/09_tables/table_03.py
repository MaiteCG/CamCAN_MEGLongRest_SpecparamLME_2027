"""Create the four-model alpha power/frequency table from saved statistics.

Run from the repository root:
    python scripts/09_tables/table_03.py

Read the eight table_03_alpha_{power,frequency}_{model}.tsv source files and
save results/tables/Table_03.tsv and Table_03.png. Use Table 2's numerical formatting and source
validation. Corrected p-values below 0.05 have Markdown bold markers; TSV
cannot store native font styling. No models or corrections are recomputed.
"""

import csv
from pathlib import Path

from table_style import save_table_png

from table_02 import AGE_EFFECTS, format_number, read_age_effects


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
SOURCE_DIR = REPOSITORY_ROOT / "data/tables_source_data"
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/Table_03.tsv"
MODELS = {
    "Basic Model": "basic",
    "Empty-room Model": "emptyroom",
    "Cardiac Model": "cardiac",
    "6-covariate Model": "sixcovariate",
}
COMPONENTS = {
    "power": "alpha_band_power",
    "frequency": "alpha_peak_frequency",
}


def format_effect(values):
    """Return estimate (SE), T (df) and p (corrected p) for one age effect."""
    corrected = f"({format_number(values['Corrected_p'])})"
    if values["Corrected_p"] < 0.05:
        corrected = f"**{corrected}**"
    return [
        f"{format_number(values['Estimate'])} ({format_number(values['SE'])})",
        f"{values['T-stat']:.2f} ({values['DF']:.1f})",
        f"{format_number(values['P-val'])} {corrected}",
    ]


def create_table():
    """Return the seven-column table with grouped headings and four model blocks."""
    rows = [
        ["", "Alpha Power", "", "", "Alpha Frequency", "", ""],
        ["", "Parameter Estimate, a.u. p.a. (SE)", "T-statistic (df)",
         "P-value uncorrected (corrected)", "Parameter Estimate, Hz p.a. (SE)",
         "T-statistic (df)", "P-value uncorrected (corrected)"],
        ["Model / Age Effect", "", "", "", "", "", ""],
    ]
    for model, suffix in MODELS.items():
        effects = {
            component: read_age_effects(
                SOURCE_DIR / f"table_03_alpha_{component}_{suffix}.tsv",
                parameter=parameter,
            )
            for component, parameter in COMPONENTS.items()
        }
        rows.append([model, "", "", "", "", "", ""])
        for effect in AGE_EFFECTS:
            rows.append([
                effect,
                *format_effect(effects["power"][effect]),
                *format_effect(effects["frequency"][effect]),
            ])
    return rows


def main():
    """Validate all eight sources, then write Table 3 TSV and PNG without altering inputs."""
    rows = create_table()
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    save_table_png(rows, OUTPUT_FILE.with_suffix(".png"),
                   header_rows=(0, 1, 2),
                   column_widths=[0.14, 0.17, 0.12, 0.14, 0.17, 0.12, 0.14],
                   figure_width=21)
    with OUTPUT_FILE.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows(rows)
    print(f"Saved {OUTPUT_FILE}")
    print(f"Saved {OUTPUT_FILE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
