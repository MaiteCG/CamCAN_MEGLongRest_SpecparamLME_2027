"""Create the four-model beta power/frequency table from saved statistics.

Run from the repository root:
    python scripts/09_tables/table_04.py

Read the eight table_04_beta_{power,frequency}_{model}.tsv source files and
save results/tables/Table_04.tsv and Table_04.png. Use the same model order, validation and
formatting as Tables 2 and 3. Corrected p-values below 0.05 have Markdown
bold markers; TSV cannot store native font styling. No statistics are recomputed.
"""

import csv
from pathlib import Path

from table_style import save_table_png

from table_02 import AGE_EFFECTS, read_age_effects
from table_03 import MODELS, format_effect


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
SOURCE_DIR = REPOSITORY_ROOT / "data/tables_source_data"
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/Table_04.tsv"
COMPONENTS = {
    "power": "beta_band_power",
    "frequency": "beta_peak_frequency",
}


def create_table():
    """Return the seven-column table with grouped beta headings and model blocks."""
    rows = [
        ["", "Beta Power", "", "", "Beta Frequency", "", ""],
        ["", "Parameter Estimate, a.u. p.a. (SE)", "T-statistic (df)",
         "P-value uncorrected (corrected)", "Parameter Estimate, Hz p.a. (SE)",
         "T-statistic (df)", "P-value uncorrected (corrected)"],
        ["Model / Age Effect", "", "", "", "", "", ""],
    ]
    for model, suffix in MODELS.items():
        effects = {
            component: read_age_effects(
                SOURCE_DIR / f"table_04_beta_{component}_{suffix}.tsv",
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
    """Validate all eight beta sources, then write Table 4 TSV and PNG without altering inputs."""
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
