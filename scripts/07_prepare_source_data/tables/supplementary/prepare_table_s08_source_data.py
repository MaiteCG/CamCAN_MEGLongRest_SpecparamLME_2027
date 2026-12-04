"""Export parcel-average age-effect statistics for Supplementary Table S08.

Data are parcel-averaged MEG parameters from the basic model, excluding
the five participants identified as having fallen asleep or showing marked
sleepiness. Exclusions were applied in the saved analysis; these scripts
do not select participants.

Read observed_stats_corrected_p.tsv from the ten specified parameter folders.
Save their A0, dA and A0:dA rows unchanged in
data/tables_source_data/supplementary/table_s08_source_data.tsv.
Retain every source column and numerical string. No fitting, rounding or
p-value correction is performed. Existing exports are replaced.

Run from the repository root:
    python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s08_source_data.py
Use --source-dir to override the external statistics directory.
"""

import argparse
import csv
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
SOURCE_DIR = Path(
    "/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/"
    "aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/"
    "lme_sexint_resid_sleep_maxT_finley_2betas_10000rand/"
    "mcc_tfce_f_stats_allpar_p0.05_f_w"
)
OUTPUT_FILE = (
    REPOSITORY_ROOT / "data/tables_source_data/supplementary/table_s08_source_data.tsv"
)
FILENAME = "observed_stats_corrected_p.tsv"
AGE_EFFECTS = ("A0", "dA", "A0:dA")
PARAMETERS = (
    "exponent", "alpha_peak_frequency", "alpha_band_power", "beta_peak_frequency",
    "beta_band_power", "low_alpha_peak_frequency", "low_alpha_band_power",
    "low_beta_band_power", "high_beta_peak_frequency",
    "high_beta_band_power",
)


def main():
    """Validate all ten parameter inputs before writing 30 age-effect rows."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=SOURCE_DIR)
    args = parser.parse_args()
    columns = None
    output_rows = []
    required = {
        "parameter", "Variable", "Effect", "Estimate", "SE", "DF", "T-stat",
        "P-val", "Corrected_p",
    }
    for parameter in PARAMETERS:
        source_file = args.source_dir / parameter / FILENAME
        with source_file.open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            fieldnames = reader.fieldnames or []
            missing = required.difference(fieldnames)
            if missing:
                raise ValueError(f"{source_file}: missing columns {sorted(missing)}")
            if columns is None:
                columns = fieldnames
            elif fieldnames != columns:
                raise ValueError(f"{source_file}: inconsistent source columns")
            effects = {}
            for row in reader:
                if row["parameter"] != parameter or row["Variable"] != "parcel_average":
                    raise ValueError(f"{source_file}: unexpected parameter or Variable")
                effect = row["Effect"]
                if effect not in AGE_EFFECTS:
                    continue
                if effect in effects:
                    raise ValueError(f"{source_file}: duplicate age effect {effect}")
                effects[effect] = row
            missing = set(AGE_EFFECTS).difference(effects)
            if missing:
                raise ValueError(f"{source_file}: missing age effects {sorted(missing)}")
            output_rows.extend(effects[effect] for effect in AGE_EFFECTS)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_FILE.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Saved {len(output_rows)} rows to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
