"""Copy the five parameter-statistics TSVs used for Tables 2, 3 and 4.

Run from the repository root:
    python scripts/07_prepare_source_data/tables/prepare_table_02_03_04_source_data.py

Preserve each file unchanged under data/tables_source_data/ with table-specific
names and a model suffix. Basic, Empty-room, Cardiac and six-covariate model
paths are configured in MODEL_SOURCE_DIRS; set a path to None to skip a model.
Each model path must contain the parameter folders directly.
Existing copies are replaced on subsequent runs.
"""

from pathlib import Path
import shutil


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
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
SAVE_DIR = REPOSITORY_ROOT / "data/tables_source_data"
OUTPUT_FILES = {
    "exponent": "table_02_exponent.tsv",
    "alpha_band_power": "table_03_alpha_power.tsv",
    "alpha_peak_frequency": "table_03_alpha_frequency.tsv",
    "beta_band_power": "table_04_beta_power.tsv",
    "beta_peak_frequency": "table_04_beta_frequency.tsv",
}
FILENAME = "observed_stats_corrected_p.tsv"


def main():
    """Check all configured inputs, skip unset models, then copy unchanged files."""
    copies = []
    for model, source_dir in MODEL_SOURCE_DIRS.items():
        if source_dir is None:
            print(f"Skipping {model}: source directory is not configured.")
            continue
        for parameter, filename in OUTPUT_FILES.items():
            source = Path(source_dir) / parameter / FILENAME
            if not source.is_file():
                raise FileNotFoundError(source)
            output_name = f"{Path(filename).stem}_{model}.tsv"
            copies.append((source, SAVE_DIR / output_name))
    for source, destination in copies:
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        print(f"Copied statistics to {destination}")


if __name__ == "__main__":
    main()
