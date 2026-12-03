"""Prepare parcel-mean spectra for Figures 2 and 3 without generating plots.

Use the preparation in source/figure02_R1_source_data.py for the two spectra
read by source/figure02_R1_script.py. Average previously exported spectra;
do not rerun fitting or interpolation. Edit DATA_DIR for the derivative root.

Run from the repository root:
    python scripts/07_prepare_source_data/figures/prepare_figure02_03_source_data.py
"""

from pathlib import Path

import numpy as np
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SUBJECTS_FILE = REPOSITORY_ROOT / "data/common/meglong_rest_subjects.tsv"
DATA_DIR = Path("/imaging/camcan/sandbox/mc06/data")
SAVE_DIR = REPOSITORY_ROOT / "data/figure_source_data"
FITTING_AS = "finley"
SESSIONS = ("P2", "P5")
OUTPUT_FILES = {
    "total_interpolated": "figures_02_03_total_parcel_power.tsv",
    "aperiodic_adjusted_log": "figures_02_03_periodic_parcel_power.tsv",
}


def component_path(subject, session, arm, component):
    """Locate a Finley component exported with interpolation enabled."""
    if component not in OUTPUT_FILES:
        raise ValueError(f"Unsupported component: {component}")
    derivatives = (
        DATA_DIR / f"BIDS_long_{session.lower()}_rest_arm{arm}" / "derivatives"
    )
    folder = (
        derivatives / "after_enigma/fooof_results"
        / f"sub-{subject}" / f"ses-{session}"
    )
    prefix = f"sub-{subject}_ses-{session}_meg_label_task-rest"
    suffix = "_interp" if component == "aperiodic_adjusted_log" else ""
    return folder / f"{prefix}_{FITTING_AS}_fooof_{component}{suffix}.tsv"


def read_parcel_mean(path, component):
    """Return sorted frequencies (Hz) and the arithmetic parcel mean.

    Total power remains in its stored linear units and must be positive.
    Periodic power remains in its stored log10(total/aperiodic) space, where
    zero/negative values are valid. Omit all-NaN null-fit parcels only for
    periodic power; reject partial missingness, infinities or no valid parcels.
    These rules match the original source-data preparation.
    """
    spectra = pd.read_csv(path, sep="\t")
    if spectra.empty or "parcel" not in spectra.columns:
        raise ValueError(f"Expected nonempty parcel spectra in {path}")
    labels = spectra["parcel"]
    if (labels.isna().any() or labels.astype(str).str.strip().eq("").any()
            or labels.duplicated().any()):
        raise ValueError(f"Parcel names must be nonempty and unique in {path}")
    spectra = spectra.set_index("parcel")
    frequencies = spectra.columns.to_numpy(dtype=float)
    powers = spectra.to_numpy(dtype=float)
    if (not frequencies.size or not np.isfinite(frequencies).all()
            or np.unique(frequencies).size != frequencies.size):
        raise ValueError(f"Expected unique, finite frequency bins in {path}")
    if component == "aperiodic_adjusted_log":
        null_parcels = np.isnan(powers).all(axis=1)
        if null_parcels.any():
            print(f"Omitting {null_parcels.sum()} null-fit parcels in {path}")
            powers = powers[~null_parcels]
        if not len(powers) or not np.isfinite(powers).all():
            raise ValueError(f"Expected at least one complete finite parcel in {path}")
    elif not np.isfinite(powers).all() or (powers <= 0).any():
        raise ValueError(f"Expected finite, positive total spectra in {path}")
    order = np.argsort(frequencies)
    return frequencies[order], powers.mean(axis=0)[order]


def create_component_table(subjects_df, component):
    """Combine both sessions in subject-list order, keeping the full frequency range.

    Require identical frequency bins within each component. The two components
    may have different bins, as supported by the Figure 2/3 loader.
    """
    rows = []
    reference_frequencies = None
    for subject, arm in subjects_df[["subject", "arm"]].itertuples(index=False, name=None):
        for session in SESSIONS:
            path = component_path(subject, session, arm, component)
            frequencies, mean_psd = read_parcel_mean(path, component)
            if reference_frequencies is None:
                reference_frequencies = frequencies
            elif not np.array_equal(frequencies, reference_frequencies):
                raise ValueError(f"Frequency bins differ between datasets in {path}")
            rows.append([subject, session, *mean_psd])
    if not rows:
        raise ValueError("No subject/session datasets were requested.")
    return pd.DataFrame(
        rows, columns=["subject", "session", *map(str, reference_frequencies)]
    )


def main():
    """Validate and assemble both spectra before saving the two requested TSVs."""
    subjects_df = pd.read_csv(SUBJECTS_FILE, sep="\t", dtype={"subject": str})
    if not {"subject", "arm"}.issubset(subjects_df.columns):
        raise ValueError("Subject list must contain subject and arm columns.")
    if (subjects_df[["subject", "arm"]].isna().any().any()
            or subjects_df["subject"].duplicated().any()):
        raise ValueError("Subject list must have unique subjects and nonmissing arms.")
    tables = {
        component: create_component_table(subjects_df, component)
        for component in OUTPUT_FILES
    }
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    for component, table in tables.items():
        output = SAVE_DIR / OUTPUT_FILES[component]
        table.to_csv(output, sep="\t", index=False)
        print(f"Saved {len(table)} subject/session rows to {output}")


if __name__ == "__main__":
    main()
