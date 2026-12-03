"""Export Figure 4 source tables and copy its fsaverage rendering assets.

Adapt the data loading in figure04_R1_script.py, using residualised model
inputs and observed_stats_corrected_p.tsv for age-effect annotations.
Edit DATA_DIR or the analysis directories below for another installation.

Run from the repository root:
    python scripts/07_prepare_source_data/figures/prepare_figure_04_source_data.py

No models, permutations or figures are generated. Existing exports are replaced.
"""

from pathlib import Path
import shutil

import numpy as np
import pandas as pd
from scipy import stats


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = Path("/imaging/camcan/sandbox/mc06/data")
STATS_DIR = (
    DATA_DIR / "BIDS_long_p5_rest_arm1/derivatives"
    / "aperiodic_filt0.1-145Hz_fs300Hz/stats"
)
PARCEL_STATS_DIR = STATS_DIR / "parcels/lmeF_clusmass_finley_2betas_10000rand"
# Set this to a specific correction subfolder if multiple analyses are present.
BARPLOT_ANALYSIS_DIR = (
    STATS_DIR / "parcelsavg/lme_sexint_resid_maxT_finley_2betas_10000rand"
)
FREESURFER_SOURCE = DATA_DIR / "BIDS_test/derivatives/freesurf_long/fsaverage"
FREESURFER_DESTINATION = REPOSITORY_ROOT / "data/freesurfer_files/fsaverage"
SAVE_DIR = REPOSITORY_ROOT / "data/figure_source_data"
PARAMETERS = (
    "exponent", "alpha_band_power", "alpha_peak_frequency",
    "beta_band_power", "beta_peak_frequency",
)
AGE_GROUPS = ("Young", "Middle", "Old")
SESSIONS = ("P2", "P5")
AGE_EFFECTS = ("A0", "dA", "A0:dA")
FREESURFER_FILES = tuple(
    relative
    for hemi in ("lh", "rh")
    for relative in (
        f"surf/{hemi}.inflated", f"surf/{hemi}.curv",
        f"label/{hemi}.aparc_sub.annot",
    )
)


def require_columns(table, columns, path):
    """Reject incomplete schemas with the originating filename in the error."""
    missing = set(columns).difference(table.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    if table.empty:
        raise ValueError(f"{path}: empty input table")


def parameter_directory(parameter):
    """Select one model directory containing outcomes, ages and corrected stats."""
    direct = BARPLOT_ANALYSIS_DIR / parameter
    candidates = [direct] if (direct / "lme_input_data.tsv").is_file() else sorted(
        path.parent for path in BARPLOT_ANALYSIS_DIR.glob(
            f"*/{parameter}/lme_input_data.tsv"
        )
    )
    if len(candidates) != 1:
        raise ValueError(
            f"{parameter}: expected one analysis directory, found {len(candidates)} "
            f"under {BARPLOT_ANALYSIS_DIR}; select a correction subfolder explicitly."
        )
    directory = candidates[0]
    for name in ("lme_input_data.tsv", "averaged_data.tsv", "observed_stats_corrected_p.tsv"):
        if not (directory / name).is_file():
            raise FileNotFoundError(directory / name)
    return directory


def parcel_statistics(parameter):
    """Preserve omnibus F statistics and derive the original brain-map Z values."""
    path = PARCEL_STATS_DIR / parameter / "corrected_tfce_f_stats_allparams.tsv"
    table = pd.read_csv(path, sep="\t")
    require_columns(table, ("parcel", "stat", "ndf", "ddf", "Corrected_p"), path)
    table["parcel"] = table["parcel"].str.replace(
        "_l", "-l", regex=False
    ).str.replace("_r", "-r", regex=False)
    if table["parcel"].isna().any() or table["parcel"].duplicated().any():
        raise ValueError(f"{path}: missing or duplicate parcel labels")
    table["hemisphere"] = table["parcel"].str.extract(r"-(lh|rh)$", expand=False)
    if table["hemisphere"].isna().any():
        raise ValueError(f"{path}: parcel labels must end in -lh or -rh")
    if (not np.isfinite(table[["stat", "ndf", "ddf"]].to_numpy()).all()
            or (table["stat"] < 0).any() or (table[["ndf", "ddf"]] <= 0).any().any()):
        raise ValueError(f"{path}: invalid F statistics or degrees of freedom")
    valid_p = table["Corrected_p"].dropna()
    if not np.isfinite(valid_p).all() or not valid_p.between(0, 1).all():
        raise ValueError(f"{path}: invalid corrected p-values")
    # Match f_to_z(..., two_tailed=True) in the original figure script.
    tail_p = stats.f.sf(table["stat"], table["ndf"], table["ddf"]) / 2
    table["z_stat"] = stats.norm.isf(np.maximum(tail_p, np.finfo(float).tiny))
    table = table.rename(columns={"Corrected_p": "corrected_p"})
    table["significant"] = table["corrected_p"].le(0.05) & table["corrected_p"].notna()
    table.insert(0, "parameter", parameter)
    table["source_file"] = str(path)
    return table


def parcel_averages(parameter, directory):
    """Join model outcomes to uncentred ages and preserve per-parameter tertiles."""
    outcome_path = directory / "lme_input_data.tsv"
    age_path = directory / "averaged_data.tsv"
    outcomes = pd.read_csv(outcome_path, sep="\t", dtype={"subject": str})
    ages = pd.read_csv(age_path, sep="\t", dtype={"subject": str})
    keys = ["subject", "session"]
    require_columns(outcomes, keys + ["sex", "parcel_average"], outcome_path)
    require_columns(ages, keys + ["A0"], age_path)
    outcomes = outcomes.loc[outcomes["session"].isin(SESSIONS), keys + ["sex", "parcel_average"]]
    ages = ages.loc[ages["session"].isin(SESSIONS), keys + ["A0"]]
    table = outcomes.merge(ages, on=keys, how="left", validate="one_to_one")
    if table.empty or table[keys + ["A0", "sex"]].isna().any().any():
        raise ValueError(f"{parameter}: empty sample or missing subject/session, age or sex")
    if not np.isfinite(table["A0"]).all():
        raise ValueError(f"{parameter}: baseline ages must be finite")
    if (table.groupby("subject")[["A0", "sex"]].nunique() > 1).any().any():
        raise ValueError(f"{parameter}: inconsistent baseline age or sex across sessions")
    subjects = table.drop_duplicates("subject").set_index("subject")
    groups, boundaries = pd.qcut(
        subjects["A0"], q=3, labels=list(AGE_GROUPS), retbins=True,
    )
    table["age_group"] = table["subject"].map(groups)
    lower = dict(zip(AGE_GROUPS, boundaries[:-1]))
    upper = dict(zip(AGE_GROUPS, boundaries[1:]))
    table["age_group_lower"] = table["age_group"].astype(object).map(lower)
    table["age_group_upper"] = table["age_group"].astype(object).map(upper)
    table.insert(0, "parameter", parameter)
    table["source_file"] = str(outcome_path)
    table["age_source_file"] = str(age_path)
    return table


def annotation(effect, t_stat, corrected_p):
    """Keep the original annotation format, using full-precision corrected p."""
    if corrected_p >= 0.05:
        return ""
    threshold = min(value for value in (0.05, 0.01, 0.001, 0.0001, 0.00001, 0.000001)
                    if corrected_p < value)
    label = (r'$\mathregular{10^{-4}}$' if threshold == 0.0001
             else f"{threshold:.6f}".rstrip("0"))
    return f"{effect}: T = {t_stat:.2f}, p < {label}"


def age_effect_statistics(parameter, directory):
    """Export A0, dA and A0:dA directly from the residualised corrected results."""
    path = directory / "observed_stats_corrected_p.tsv"
    table = pd.read_csv(path, sep="\t")
    require_columns(table, ("Effect", "T-stat", "Corrected_p"), path)
    if "parameter" in table and not table["parameter"].eq(parameter).all():
        raise ValueError(f"{path}: parameter values do not match {parameter}")
    table = table.loc[table["Effect"].isin(AGE_EFFECTS)].copy()
    if table["Effect"].duplicated().any() or set(table["Effect"]) != set(AGE_EFFECTS):
        raise ValueError(f"{path}: expected one row for each age effect")
    table = table.set_index("Effect").loc[list(AGE_EFFECTS)].reset_index()
    if (not np.isfinite(table[["T-stat", "Corrected_p"]].to_numpy()).all()
            or not table["Corrected_p"].between(0, 1).all()):
        raise ValueError(f"{path}: invalid T statistics or corrected p-values")
    table = table.rename(columns={
        "Effect": "effect", "T-stat": "t_stat", "Corrected_p": "corrected_p",
    })
    if "parameter" not in table:
        table.insert(0, "parameter", parameter)
    table["annotation"] = [
        annotation(effect, t, p)
        for effect, t, p in table[["effect", "t_stat", "corrected_p"]].itertuples(
            index=False, name=None
        )
    ]
    table["source_file"] = str(path)
    return table


def copy_freesurfer_files():
    """Copy both inflated surfaces, curvature files and parcel annotations.

    Preserve surf/label subdirectories for MNE Brain(subject='fsaverage',
    surf='inflated', cortex='low_contrast'). No participant MRI data are copied.
    """
    for relative in FREESURFER_FILES:
        if not (FREESURFER_SOURCE / relative).is_file():
            raise FileNotFoundError(FREESURFER_SOURCE / relative)
    for relative in FREESURFER_FILES:
        source = FREESURFER_SOURCE / relative
        destination = FREESURFER_DESTINATION / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
    print(f"Copied {len(FREESURFER_FILES)} fsaverage assets to {FREESURFER_DESTINATION}")


def main():
    """Assemble all tables before writing exports and copying template assets."""
    directories = {parameter: parameter_directory(parameter) for parameter in PARAMETERS}
    tables = {
        "figure_04_parcel_statistics.tsv": pd.concat(
            [parcel_statistics(p) for p in PARAMETERS], ignore_index=True
        ),
        "figure_04_parcel_averages.tsv": pd.concat(
            [parcel_averages(p, directories[p]) for p in PARAMETERS], ignore_index=True
        ),
        "figure_04_age_effect_statistics.tsv": pd.concat(
            [age_effect_statistics(p, directories[p]) for p in PARAMETERS], ignore_index=True
        ),
    }
    for relative in FREESURFER_FILES:
        if not (FREESURFER_SOURCE / relative).is_file():
            raise FileNotFoundError(FREESURFER_SOURCE / relative)
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    for filename, table in tables.items():
        path = SAVE_DIR / filename
        table.to_csv(path, sep="\t", index=False)
        print(f"Saved {len(table)} rows to {path}")
    copy_freesurfer_files()


if __name__ == "__main__":
    main()
