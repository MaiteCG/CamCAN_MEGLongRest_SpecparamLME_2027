"""Create Table 1 from the prepared participant demographics.

Run from the repository root:
    python scripts/09_tables/table_01.py

Read data/analysis_ready/demographics.tsv and save results/tables/Table_01.tsv and Table_01.png.
Calculations and formatting follow table01_source_data_and_script.py.
"""

from pathlib import Path

import pandas as pd

from table_style import save_table_png


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
DEMOGRAPHICS_FILE = REPOSITORY_ROOT / "data/analysis_ready/demographics.tsv"
OUTPUT_FILE = REPOSITORY_ROOT / "results/tables/Table_01.tsv"


def create_table(merged_df):
    """Return the original phase-specific demographic summary and formatting.

    Ages and education are in years. Use pandas' sample standard deviation
    and skip missing values as in the original summary. Age bins include the
    lower bound and exclude the upper bound; sex, handedness and education
    summaries use the full participant list in both phase columns.
    """
    table_df = pd.DataFrame({
        "Demographic_Variable": [
            "Total Sample Size (N)",
            "Age (range [mean +/- SD])",
            "Sex (Male/Female/Other)",
            "Age and Sex Distribution",
            "20-40 yrs (n/Female)",
            "40-60 yrs (n/Female)",
            "60-80 yrs (n/Female)",
            "80-100 yrs (n [Female])",
            "Handedness (Right/Left/Ambi or Mixed)",
            "Years of Education (mean +/- SD)",
        ]
    })
    sex = merged_df["sex"]
    handedness = merged_df["handedness"]
    education = merged_df["years_of_education"]

    for phase in (2, 5):
        age = merged_df[f"age_p{phase}"]
        age_sex_counts = []
        for lower, upper in ((20, 40), (40, 60), (60, 80), (80, 100)):
            in_age_bin = (age >= lower) & (age < upper)
            age_sex_counts.append(
                f"{age[in_age_bin].count()} "
                f"({(sex[in_age_bin] == 'Female').sum()})"
            )
        table_df[f"Phase_{phase}"] = [
            merged_df["subject"].nunique(),
            f"{int(age.min())} - {int(age.max())} "
            f"({age.mean():.1f} +/- {age.std():.1f})",
            f"{(sex == 'Male').sum()}/{(sex == 'Female').sum()}/"
            f"{(sex == 'Other').sum()}",
            "",
            *age_sex_counts,
            f"{(handedness == 'Right').sum()}/"
            f"{(handedness == 'Left').sum()}/"
            f"{(handedness == 'Ambi/Mixed').sum()}",
            f"{education.mean():.1f} +/- {education.std():.1f}",
        ]
    return table_df


def main():
    """Read prepared demographics and write only the publication summary."""
    merged_df = pd.read_csv(DEMOGRAPHICS_FILE, sep="\t")
    table_df = create_table(merged_df)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    rows = [list(table_df.columns), *table_df.astype(str).values.tolist()]
    save_table_png(rows, OUTPUT_FILE.with_suffix(".png"),
                   column_widths=[0.50, 0.25, 0.25])
    table_df.to_csv(OUTPUT_FILE, sep="\t", index=False)
    print(f"Saved Table 1 to {OUTPUT_FILE}")
    print(f"Saved {OUTPUT_FILE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
