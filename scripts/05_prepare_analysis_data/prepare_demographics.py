"""Prepare participant demographics using the Table 1 merge and recoding.

From the repository root:
    python scripts/05_prepare_analysis_data/prepare_demographics.py

Save only the merged participant-level data to data/analysis_ready/demographics.tsv.
"""

import argparse
from pathlib import Path

import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
SUBJECTS_FILE = REPOSITORY_ROOT / "data/common/meglong_rest_subjects.tsv"
# Edit this path for the local Cam-CAN BIDS repository.
PARTICIPANTS_FILE = Path("/imaging/camcan/ccrescan/BIDS/data/participants.tsv")
OUTPUT_FILE = REPOSITORY_ROOT / "data/analysis_ready/demographics.tsv"


def prepare_demographics(subjects_file, participants_file):
    """Return one row per listed participant, preserving order and missing matches.

    Retain all subject-list columns and add phase-specific ages in years,
    recoded sex/handedness and years of education. Recoding follows
    scripts/09_tables/table01_source_data_and_script.py unchanged.
    """
    subjects_df = pd.read_csv(subjects_file, sep="\t")
    participants_df = pd.read_csv(participants_file, sep="\t")
    demographics_df = participants_df[
        ["participant_id", "p2_meg_age", "p5_meg_age", "sex",
         "handedness", "years_education"]
    ].copy()
    demographics_df.rename(columns={
        "participant_id": "subject",
        "p2_meg_age": "age_p2",
        "p5_meg_age": "age_p5",
        "years_education": "years_of_education",
    }, inplace=True)
    demographics_df["subject"] = demographics_df["subject"].str.replace(
        "sub-", "", regex=False
    )
    demographics_df["sex"] = demographics_df["sex"].apply(
        lambda x: "Male" if "M" in x else ("Female" if "F" in x else "Other")
    )
    demographics_df["handedness"] = demographics_df["handedness"].apply(
        lambda x: "Right" if 100 >= x > 40 else (
            "Left" if -100 <= x < -40 else "Ambi/Mixed"
        )
    )
    merged_df = pd.merge(
        subjects_df, demographics_df, on="subject", how="left",
        sort=False, validate="one_to_one",
    )
    return merged_df


def main():
    """Load the source TSVs and save the merged data without a summary table."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--subjects-file", type=Path, default=SUBJECTS_FILE,
        help="Participant list (default: repository data/common list).",
    )
    args = parser.parse_args()
    merged_df = prepare_demographics(args.subjects_file, PARTICIPANTS_FILE)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    merged_df.to_csv(OUTPUT_FILE, sep="\t", index=False)
    print(f"Saved {len(merged_df)} participant rows to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
