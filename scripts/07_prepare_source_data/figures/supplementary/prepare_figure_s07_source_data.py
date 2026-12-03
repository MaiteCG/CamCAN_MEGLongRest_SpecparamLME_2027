"""Prepare empty-room spectra for Supplementary Figure S07.

Derived from camcan_meglongrest_specparamlme_2026/results/supp_figure08_source_data.ipynb.
Edit DATA_DIR for the external BIDS derivative root. Preserve the original
interpolation, averaging and population-standard-deviation SEM calculation.

Run from the repository root:
    python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s07_source_data.py
"""

from pathlib import Path

import mne
import numpy as np
import pandas as pd
from specparam.utils.spectral import interpolate_spectra


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = Path("/imaging/camcan/sandbox/mc06/data")
SUBJECTS_FILE = REPOSITORY_ROOT / "data/common/meglong_rest_subjects.tsv"
OUTPUT_FILE = REPOSITORY_ROOT / "data/figure_source_data/supplementary/figure_s07_source_data.tsv"
PSD_DERIVATIVE = "mne-bids-pipeline_erm_filt0.1-145Hz_fs300Hz"
PHASES = ("p2", "p5")
MEGTYPE = "grad"
NORMALIZE_PSD = False


def load_subject_emptyroom_spectrum(subject, arm, phase):
    """Read one epoch spectrum and return channel-mean interpolated PSD and units."""
    path = (
        DATA_DIR / f"BIDS_long_{phase}_rest_arm{arm}" / "derivatives"
        / PSD_DERIVATIVE / f"sub-{subject}" / "meg"
        / f"sub-{subject}_task-noise_proc-filt_desc-dur50sepo2sWL_psd.hdf5"
    )
    psd = mne.time_frequency.read_spectrum(path)
    spectra, frequencies = psd.pick(MEGTYPE).get_data(return_freqs=True)
    units = "(normalized, a.u.)" if NORMALIZE_PSD else psd.units()[MEGTYPE]
    mask = (frequencies >= 1) & (frequencies <= 40)
    frequencies = frequencies[mask]
    spectra = spectra[:, :, mask]
    spectra = np.average(spectra, axis=0)
    frequencies, spectra = interpolate_spectra(frequencies, spectra, [21.9, 23.9])
    spectra = np.average(spectra, axis=0)
    if NORMALIZE_PSD:
        spectra = spectra / np.trapezoid(spectra, frequencies)
    return spectra, frequencies, units


def create_source_table(subjects):
    """Average participants per phase and compute SEM of paired P5−P2 spectra.

    Retain NumPy's population standard deviation (ddof=0) from the notebook,
    divided by sqrt(n_subjects). Reuse this error band for both phase curves.
    Ordinary averages propagate missing values; no participants are dropped.
    """
    sums = [None, None]
    differences = []
    reference_frequencies = None
    reference_units = None
    for subject, arm in subjects[["subject", "arm"]].itertuples(index=False, name=None):
        paired = []
        for index, phase in enumerate(PHASES):
            spectrum, frequencies, units = load_subject_emptyroom_spectrum(subject, arm, phase)
            if reference_frequencies is None:
                reference_frequencies = frequencies
                reference_units = units
            elif not np.array_equal(frequencies, reference_frequencies) or units != reference_units:
                raise ValueError("Empty-room spectra must share frequency bins and power units")
            sums[index] = spectrum.copy() if sums[index] is None else sums[index] + spectrum
            paired.append(spectrum)
        differences.append(paired[1] - paired[0])
    means = [spectrum / len(subjects) for spectrum in sums]
    sem = np.asarray(differences).std(axis=0, ddof=0) / np.sqrt(len(subjects))
    return pd.DataFrame({
        "freqs": reference_frequencies,
        "phase_2_spectrum": means[0],
        "phase_5_spectrum": means[1],
        "spectra_sem": sem,
        "chan_units": reference_units,
    })


def main():
    """Read all listed participants and save the prepared supplementary TSV."""
    subjects = pd.read_csv(SUBJECTS_FILE, sep="\t", dtype={"subject": str})
    if not {"subject", "arm"}.issubset(subjects.columns) or subjects.empty:
        raise ValueError("Expected a nonempty subject/arm list")
    if subjects[["subject", "arm"]].isna().any().any() or subjects["subject"].duplicated().any():
        raise ValueError("Subjects must be unique and subject/arm values nonmissing")
    table = create_source_table(subjects)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUTPUT_FILE, sep="\t", index=False)
    print(f"Saved {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
