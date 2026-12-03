'''
Script to generate the source data for Supplementary Figure S06. It saves separate sensor and parcel tables of peak detections per frequency bin (0.5 Hz resolution). Each input file is normalized by its number of channels or parcels before summing across datasets.


Description: Extracts the number of peaks detected per frequency bin across all the datasets. The input data are sensor TSV files or parcel raw-results CSV files, which contain the aperiodic/periodic parameters for each subject, phase, and sensor type separately. The peak parameters in these input files are NOT yet classified into a classic frequency bands (theta, alpha, beta, etc.). The output of this script will be used to create a figure like in Donoghue et al., 2020, Figure 7B, showing the counts of peak detections across all the datasets, per frequency bin (0.5 Hz resolution).

Author: Maité Crespo García
Date: 15-04-2026 (created)
'''

# Derived from sens/supp_figureS06_source_data.py.
# Run: python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s06_source_data.py
# Configure DATA_DIR for external derivatives. Existing exports are skipped
# unless OVERWRITE is set to True.

# Imports
import json
import numpy as np
import pandas as pd
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = Path("/imaging/camcan/sandbox/mc06/data")
SAVE_DIR = REPOSITORY_ROOT / "data/figure_source_data/supplementary"

# --- Main global variables ---
PIPVER = 'stier'
TASK = 'rest'  # 'emptyroom'
PHASES = ['p2', 'p5']
ARMS = [1, 2]
MEGTYPE = 'grad' # only done for gradiometers
DATA_SPACES = ('sensors', 'parcels')

OVERWRITE = False

# Processed data to use for extraction of aperiodic parameters
ICSELECTION = 'ecg04eog08' #  'allbutecg04' # 'eog08' #
PROC = 'filt' + ICSELECTION #'sss' #'clean'

# whether to use epochs or raw data
CROPDATA = 532

METHOD = 'specparam' #'fooof' # irasa

LFREQ = 0.1 #Hz
HFREQ = 145.0 #Hz
FSAMPLE = 300.0 #Hz
FRANGE = f"{round(LFREQ, 1)}-{int(HFREQ)}Hz"

ZMM = 44 # destination z coordinate head position in mm

# --- Package used for aperiodic fitting ---
PACKAGE = 'specparam' #'fooof' # irasa

FITTING_PARAM = 'finley'

JSONFILE = (REPOSITORY_ROOT / 'scripts/04_spectral_parameterisation/sens'
            / f'aperiodic_fitting_params_{FITTING_PARAM}.json')
FREQ_RANGE = None
if JSONFILE.exists():
    with JSONFILE.open() as JSON_FILE:
        JSON_DICT = json.load(JSON_FILE)

    EPOCH_DURATION = JSON_DICT['epoch_duration']
    POWMETHOD = JSON_DICT['powmethod']
    FRES = JSON_DICT['fres']
    FREQ_RANGE = JSON_DICT['freq_range']
else:
    raise FileNotFoundError(f'Fitting parameters file {JSONFILE} not found.')

PSDDESC = f'dur{CROPDATA}sepo{EPOCH_DURATION}s{POWMETHOD}'
SFRES = '' if FRES == 0.1 else f'fres{FRES}Hz'

# --- Directories and files ---
LOAD_DERIV_FOLDERS = {
    'sensors': f'aperiodic_filt{FRANGE}_fs{int(FSAMPLE)}Hz_trans_z{ZMM}mm',
    'parcels': Path('after_enigma') / 'fooof_results',
}


# ---- File with subjects and arms ----
SUBJLISTFILE = REPOSITORY_ROOT / 'data/common' / f'meglong_{TASK}_subjects.tsv'

# --- Functions ---
def parameter_file(subject, phase, arm, data_space):
    """Locate the sensor TSV or parcel raw-results CSV for one dataset."""
    bids_project_folder = f'BIDS_long_{phase}_{TASK}_arm{arm}'
    load_derivdir = (DATA_DIR / bids_project_folder
                     / 'derivatives' / LOAD_DERIV_FOLDERS[data_space])
    if data_space == 'parcels':
        session = phase.upper()
        filename = (
            f'sub-{subject}_ses-{session}_{FITTING_PARAM}'
            '_fooof_interp_raw_results.csv'
        )
        return load_derivdir / f'sub-{subject}' / f'ses-{session}' / filename

    filename = (
        f'sub-{subject}_task-{TASK}_proc-{PROC}'
        f'_desc-{PSDDESC}{MEGTYPE}{FITTING_PARAM}_{PACKAGE}.tsv'
    )
    return load_derivdir / f'sub-{subject}' / 'meg' / filename


def normalized_peak_counts(loadfile, fbins, data_space):
    """Count peaks in [bin, bin + 0.5) and divide by all channels/parcels.

    Rows without detected peaks still contribute to the denominator. Both input
    formats store peak centre frequencies in numbered cf_* columns; their number
    can vary between files. Missing peak values do not contribute to any bin.
    """
    separator, identifier = {
        'sensors': ('\t', 'channel'),
        'parcels': (',', 'parcel'),
    }[data_space]
    df = pd.read_csv(loadfile, sep=separator).set_index(identifier)
    if df.empty:
        raise ValueError(f'Parameter table has no channels/parcels: {loadfile}')

    frequency_columns = [
        column for column in df.columns
        if column.startswith('cf_') and column[3:].isdigit()
    ]
    if not frequency_columns:
        raise ValueError(f'Parameter table has no numbered cf_* columns: {loadfile}')
    frequencies = df[frequency_columns].to_numpy(dtype=float).ravel()
    return np.array([
        np.count_nonzero((frequencies >= lower) & (frequencies < lower + 0.5))
        / len(df)
        for lower in fbins
    ])


def main():
    """Save sensor and parcel peak counts without refitting spectra."""
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    subjectsdf = pd.read_csv(SUBJLISTFILE, sep='\t').set_index('subject')
    fbins = np.arange(FREQ_RANGE[0], FREQ_RANGE[1], 0.5)

    for data_space in DATA_SPACES:
        tag = MEGTYPE if data_space == 'sensors' else 'parcels'
        countsfile = SAVE_DIR / f'figure_s06_source_data_{tag}.tsv'
        if countsfile.is_file() and not OVERWRITE:
            print(f'File {countsfile} already exists. Skipping {tag}.')
            continue

        counts = np.zeros(len(fbins), dtype=float)
        n_files = 0
        for phase in PHASES:
            for subject, row in subjectsdf.iterrows():
                loadfile = parameter_file(subject, phase, int(row['arm']), data_space)
                if not loadfile.is_file():
                    print(f'Missing {tag} file: {loadfile}. Skipping this dataset.')
                    continue

                print(f'Processing subject {subject} phase {phase} data {tag}')
                counts += normalized_peak_counts(loadfile, fbins, data_space)
                n_files += 1

        if n_files == 0:
            print(f'No input files found for {tag}; no output table saved.')
            continue

        # Sum the per-file mean counts across subjects and phases.
        countsdf = pd.DataFrame({'frequency_bin': fbins, 'count': counts})
        countsdf.to_csv(countsfile, sep='\t', index=True, index_label='row')
        print(f'Normalized counts for {tag} ({n_files} files) saved to {countsfile}.')


if __name__ == "__main__":
    main()
