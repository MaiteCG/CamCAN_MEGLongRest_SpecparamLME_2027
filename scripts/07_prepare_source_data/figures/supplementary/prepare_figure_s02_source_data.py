"""Prepare Supplementary Figure 2 sensor spectra from saved Finley fits.

Derived from sens/supp_figure03_source_data.ipynb. Average channels within
participants, then participants within phase, without fitting new models.
Edit DATA_DIR for the external derivative root.

Run from the repository root:
    python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s02_source_data.py
"""

from pathlib import Path

import mne
import numpy as np
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = Path("/imaging/camcan/sandbox/mc06/data")
SUBJECTS_FILE = REPOSITORY_ROOT / "data/common/meglong_rest_subjects.tsv"
SAVE_DIR = REPOSITORY_ROOT / "data/figure_source_data/supplementary"
PHASES = ("p2", "p5")
MEGTYPE = "grad"
FITTING_PARAM = "finley"
PROC = "filtecg04eog08"
PSD_DESCRIPTION = "dur532sepo2sWL"
PSD_DERIVATIVE = "mne-bids-pipeline_stier_filt0.1-145Hz_fs300Hz_trans_z44mm"
APERIODIC_DERIVATIVE = "aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm"
NORMALIZE_PSD = False
COMPONENTS = {
    "aperiodic_fixed": "_specparam_aperiodic.npy",
    "aperiodic_knee": "knee_specparam_aperiodic.npy",
    "total_fixed": "_specparam_total.npy",
}


def derivative_folder(subject, arm, phase, derivative):
    """Return a subject's sensor-level derivative folder for one phase."""
    return (DATA_DIR / f"BIDS_long_{phase}_rest_arm{arm}" / "derivatives"
            / derivative / f"sub-{subject}" / "meg")


def power_units(subject, arm, phase):
    """Read gradiometer units from the first participant's saved Spectrum."""
    if NORMALIZE_PSD:
        return "(normalized, a.u.)"
    path = derivative_folder(subject, arm, phase, PSD_DERIVATIVE) / (
        f"sub-{subject}_task-rest_proc-{PROC}_desc-{PSD_DESCRIPTION}_psd.hdf5"
    )
    spectrum = mne.time_frequency.read_spectrum(path)
    return spectrum.units()[MEGTYPE]


def mean_spectrum(path):
    """Return frequency bins and the channel mean from an exported NPY dict.

    Spectra must be channels x frequencies (epochs have already been averaged
    upstream). As in the notebook, use ordinary averages, not nan-aware means.
    The dictionary format requires loading a trusted local NumPy pickle.
    """
    saved = np.load(path, allow_pickle=True).item()
    spectra = np.asarray(saved["spectra"])
    frequencies = np.asarray(saved["freqs"])
    if (spectra.ndim != 2 or not spectra.shape[0] or frequencies.ndim != 1
            or spectra.shape[1] != len(frequencies) or not len(frequencies)):
        raise ValueError(f"{path}: expected channels x frequencies and a frequency vector")
    if not np.isfinite(frequencies).all() or (np.diff(frequencies) <= 0).any():
        raise ValueError(f"{path}: frequency bins must be finite and strictly increasing")
    averaged = np.average(spectra, axis=0)
    if NORMALIZE_PSD:
        integral = np.trapezoid(averaged, frequencies)
        if not np.isfinite(integral) or integral <= 0:
            raise ValueError(f"{path}: invalid integrated power for normalisation")
        averaged = averaged / integral
    return frequencies, averaged


def create_source_tables(subjects):
    """Preserve the notebook's component order and equal-participant averages."""
    tables = {}
    reference_frequencies = None
    first = subjects.iloc[0]
    for phase in PHASES:
        print(f"Processing {phase}")
        columns = {}
        for component, suffix in COMPONENTS.items():
            participant_means = []
            for subject, arm in subjects[["subject", "arm"]].itertuples(index=False, name=None):
                prefix = (
                    f"sub-{subject}_task-rest_proc-{PROC}_desc-"
                    f"{PSD_DESCRIPTION}{MEGTYPE}{FITTING_PARAM}"
                )
                path = derivative_folder(subject, arm, phase, APERIODIC_DERIVATIVE) / (
                    prefix + suffix
                )
                frequencies, averaged = mean_spectrum(path)
                if reference_frequencies is None:
                    reference_frequencies = frequencies
                elif not np.array_equal(frequencies, reference_frequencies):
                    raise ValueError(f"{path}: frequency grid differs from other inputs")
                participant_means.append(averaged)
            columns[component] = np.mean(participant_means, axis=0)
        tables[phase] = pd.DataFrame({
            "freqs": reference_frequencies,
            **columns,
            "units": power_units(first["subject"], first["arm"], phase),
        })
    return tables


def main():
    """Read the participant list, assemble both phases, then save two source CSVs."""
    subjects = pd.read_csv(SUBJECTS_FILE, sep="\t", dtype={"subject": str})
    if not {"subject", "arm"}.issubset(subjects.columns) or subjects.empty:
        raise ValueError("Expected a nonempty subject/arm list")
    if subjects[["subject", "arm"]].isna().any().any() or subjects["subject"].duplicated().any():
        raise ValueError("Subjects must be unique and subject/arm values nonmissing")
    tables = create_source_tables(subjects)
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    for phase, table in tables.items():
        path = SAVE_DIR / f"figure_s02_{phase}_source_data.csv"
        table.to_csv(path, index=False, encoding="utf-8-sig")
        print(f"Saved {path}")


if __name__ == "__main__":
    main()
