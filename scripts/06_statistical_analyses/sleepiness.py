"""Test the association between Phase 5 sleepiness and age.

Adapted from preprocessing/stier/sleepiness.py. Preserve the original manual
score/time amendments, inner join, centring, sample-SD standardisation and both
LME formulas. This script does not fit spectral-parameter models.

The original participant random intercept is retained for this Phase 5-only
analysis. Most participants have one observation; review model identifiability
and duplicate participant rows before using these fits.
"""

import argparse
from pathlib import Path

import pandas as pd

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
AGE_FILE = REPOSITORY_ROOT / "data/common/meglong_rest_age.tsv"
OUTPUT_DIR = REPOSITORY_ROOT / "results/statistical_results/sleepiness"
MODELS = {
    "age": "score ~ age + (1|subject)",
    "age_afternoon": "score ~ age * afternoon + (1|subject)",
}


def prepare_data(sleepiness_file, age_file=AGE_FILE):
    """Join Phase 5 ages and sleepiness, retaining the original amendments."""
    # 1. Read sleepiness scores and time of the Rest session
    sleepiness = pd.read_csv(sleepiness_file)
    sleepiness.drop(columns=["MovieSleepScore"], inplace=True)
    sleepiness.rename(columns={"CCID": "subject", "RestSleepScore": "score", "SessionTime": "time"}, inplace=True)
    sleepiness.set_index("subject", inplace=True)

    # Add one score manually
    # CC420348, doesn’t seem to have a eprime folder. This may have been lost, or deleted.
    # CC222496, 7 for the rest and 6 for the movie. 
    # CC220518, not recorded for the rest, 3 for the movie
    sleepiness.loc['CC222496', 'score'] = 7
    sleepiness.loc['CC222496', 'time'] = '08:22:42'

    # Set time as a datetime object
    sleepiness["time"] = pd.to_datetime(sleepiness["time"], format="%H:%M:%S")

    # 2. Read age
    age = pd.read_csv(age_file, sep="\t")
    age.drop(columns=["p2_meg_age", "p3_meg_age"], inplace=True)
    age.rename(columns={"ccid": "subject", "p5_meg_age": "age"}, inplace=True)
    age.set_index("subject", inplace=True)

    # 3. Select common participants and merge sleepiness, time and age
    age_sleepiness = age.join(sleepiness, how="inner")

    # Amend the scores according to notes
    age_sleepiness.loc['CC320206', 'score'] = 5.5 # After entering sleepy score of 3, volunteer then changed their mind to say 5 or 6, but I have no way to go back and change it
    age_sleepiness.loc['CC510256', 'score'] = 10 # fell asleep 4 min in (woken up), fell asleep 7 min in
    age_sleepiness.loc['CC510438', 'score'] = 10 # Volunteer appeared to fall asleep occasionally, and would open their eyes once they woke up. Scan ran over to 10 mins. Volunteer reported a sleepiness of 5 despite obvious signs of sleepiness
    age_sleepiness.loc['CC620193', 'score'] = 10 # 3:30 open eyes tried to press some buttons; 5.30 - snoring

    # Print the number of participants by sleepiness score
    print(age_sleepiness.groupby("score").size())

    sleepy_subjects_9 = age_sleepiness[age_sleepiness["score"] >= 9]
    sleepy_subjects_8 = age_sleepiness[age_sleepiness["score"] >= 8]
    print(f"Participants with sleepiness score >= 9: {len(sleepy_subjects_9)}")
    print(f"Participants with sleepiness score >= 8: {len(sleepy_subjects_8)}")
    # raise ValueError("Check the sleepiness scores and amend them according to the notes above.")
    
    # Create a new column indicating whether the Rest session was in the afternoon (after 12:00 PM)
    age_sleepiness["afternoon"] = age_sleepiness["time"].dt.hour >= 12
    # Binarize the afternoon column to 0 and 1
    age_sleepiness["afternoon"] = age_sleepiness["afternoon"].astype(int)

    print(f"Number of participants with sleepiness scores and age: {len(age_sleepiness)}")
    print(f"Participants in age but not in sleepiness: {len(set(age.index) - set(sleepiness.index))}")

    # 4. Check whether there is an age effect on sleepiness using a linear regression model
    # demean the Age0 variable
    model_df = age_sleepiness.copy()
    model_df.reset_index(inplace=True)
    model_df['age'] = model_df['age'] - model_df['age'].mean()
    model_df['score'] = (model_df['score'] - model_df['score'].mean()) / model_df['score'].std()

    print(f"Duplicate participant rows: {model_df['subject'].duplicated().sum()}")
    return model_df


def main():
    """Read configured inputs, fit the original models and save coefficients."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sleepiness-file", type=Path, required=True,
        help="External MEGSleepResults_time.csv with scores and session times.",
    )
    parser.add_argument("--age-file", type=Path, default=AGE_FILE)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument(
        "--overwrite", action="store_true", help="Replace existing coefficient files.",
    )
    args = parser.parse_args()
    outputs = {
        name: args.output_dir / f"sleepiness_{name}_lme_results.tsv"
        for name in MODELS
    }
    if not args.overwrite and any(path.exists() for path in outputs.values()):
        raise FileExistsError(
            "Coefficient files already exist; choose another --output-dir "
            "or pass --overwrite."
        )
    model_df = prepare_data(args.sleepiness_file, args.age_file)
    from pymer4.models import Lmer

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, formula in MODELS.items():
        model = Lmer(formula, data=model_df)
        model.fit()
        print(f"{name}: linear mixed-effects model results:")
        print(model.coefs)
        model.coefs.to_csv(outputs[name], sep="\t", index=True)


if __name__ == "__main__":
    main()
