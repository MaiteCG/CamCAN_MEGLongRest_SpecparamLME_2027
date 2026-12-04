"""Export four-model sex effects on parcel-averaged high-beta (20–30 Hz) power for S15.

Use the same external model directories as the Table 03 source-data exporter.
Read high_beta_band_power/observed_stats_corrected_p.tsv for Basic, Empty-room,
Cardiac and 6-covariate models. Select sex1, SexByA0_r, SexBydA_r and SexByA0dA_r.
Preserve every source column and numerical string; add model and source_file
for provenance. Save data/tables_source_data/supplementary/table_s15_source_data.tsv.
No model fitting, residualisation or correction is rerun. Existing exports
are replaced. Use --stats-root to override the parcelsavg statistics root.

Run from the repository root:
    python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s15_source_data.py
"""

import argparse
import csv
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
PARCELSAVG_DIR = Path(
    "/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/"
    "aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg"
)
CORRECTION_FOLDER = "mcc_tfce_f_stats_allpar_p0.05_f_w"
MODEL_SOURCE_DIRS = {
    "basic": (PARCELSAVG_DIR / "lme_sexint_resid_maxT_finley_2betas_10000rand"
              / CORRECTION_FOLDER),
    "emptyroom": (PARCELSAVG_DIR / "lme_sexint_1cov_emptyroom_maxT_finley_2betas_10000rand_resid"
                  / CORRECTION_FOLDER),
    "cardiac": (PARCELSAVG_DIR / "lme_sexint_1cov_ecg_maxT_finley_2betas_10000rand_resid"
                / CORRECTION_FOLDER),
    "sixcovariate": (PARCELSAVG_DIR / "lme_sexint_allcov_maxT_finley_2betas_10000rand_resid"
                     / CORRECTION_FOLDER),
}
OUTPUT_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s15_source_data.tsv"
)
PARAMETER = "high_beta_band_power"
EFFECTS = ("sex1", "SexByA0_r", "SexBydA_r", "SexByA0dA_r")
FILENAME = "observed_stats_corrected_p.tsv"


def main():
    """Validate four model inputs, then export their 16 sex-related coefficients."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stats-root", type=Path, default=PARCELSAVG_DIR)
    args = parser.parse_args()
    columns = None
    output_rows = []
    required = {"parameter", "Variable", "Effect", "Estimate", "SE", "DF",
                "T-stat", "P-val", "Corrected_p"}
    for model, default_directory in MODEL_SOURCE_DIRS.items():
        directory = args.stats_root / default_directory.relative_to(PARCELSAVG_DIR)
        source_file = directory / PARAMETER / FILENAME
        with source_file.open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            fieldnames = reader.fieldnames or []
            missing = required.difference(fieldnames)
            if missing:
                raise ValueError(f"{source_file}: missing columns {sorted(missing)}")
            if {"model", "source_file"}.intersection(fieldnames):
                raise ValueError(f"{source_file}: source has reserved provenance columns")
            if columns is None:
                columns = fieldnames
            elif columns != fieldnames:
                raise ValueError(f"{source_file}: inconsistent source columns")
            effects = {}
            for row in reader:
                if row["parameter"] != PARAMETER or row["Variable"] != "parcel_average":
                    raise ValueError(f"{source_file}: unexpected parameter or Variable")
                effect = row["Effect"]
                if effect not in EFFECTS:
                    continue
                if effect in effects:
                    raise ValueError(f"{source_file}: duplicate effect {effect}")
                effects[effect] = dict(row, model=model, source_file=str(source_file))
            missing = set(EFFECTS).difference(effects)
            if missing:
                raise ValueError(f"{source_file}: missing effects {sorted(missing)}")
            output_rows.extend(effects[effect] for effect in EFFECTS)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_FILE.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["model", *columns, "source_file"],
                                delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Saved {len(output_rows)} rows to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
