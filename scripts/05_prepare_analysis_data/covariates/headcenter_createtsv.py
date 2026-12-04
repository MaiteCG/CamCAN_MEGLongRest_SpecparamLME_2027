"""
Script Name: headcenter_createtsv.py
Description: With --input-source, select raw or derivatives without transformation.
--processing selects the derivative processing tag.
This extracts the head center coordinates from the MEG data of the longitudinal sample (for each subject and phase) and then saves it in a TSV file. It also adds the Age0 and deltaAge variables, so this file can be used in the LME analyses. We want to see if there are age effects on head position in the CamCAN longitudinal MEG sample, in order to decide whether and how to control for this factor.

Author: Maité Crespo García
Date: 14-Oct-2025 (created old version), 10-02-2026 (this version, after new subjects were added, and using the last preprocessing pipeline version, but without trans)

"""
import argparse
import logging
from pathlib import Path
import time

import mne
import pandas as pd

logger = logging.getLogger(__name__)
REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
COMMON_DATA = REPOSITORY_ROOT / "data/common"
INTERMEDIATE_DIR = REPOSITORY_ROOT / "data/derivatives/covariates"

# Main variables
phases = ['p2', 'p5']
task = 'rest'
pipver = 'stier'
arms = [1, 2]

overwrite = False

exclude_subjects = ['CC520597', 'CC620685', 'CC612069', 'CC510321'] #'CC420094', 'CC520552', 'CC520562',
selected_subjects = ['CC520552', ] # detected as outlier in previous checks #'CC520562', #'CC420094',
run_selected = False

def input_file(data_dir, subject, phase, arm, input_source="raw", processing="sss"):
    """Resolve the raw or selected preprocessing branch without fallback."""
    bids_root = Path(data_dir) / f'BIDS_long_{phase}_{task}_arm{arm}'
    if input_source == "raw":
        return (bids_root / 'rawdata' / f'sub-{subject}' / 'meg'
                / f'sub-{subject}_task-{task}_run-01_meg.fif')
    if input_source != "derivatives":
        raise ValueError(f"Unknown input source: {input_source}")
    derivative = f'mne-bids-pipeline_{pipver}_filt0.1-145Hz_fs300Hz'
    return (bids_root / 'derivatives' / derivative / f'sub-{subject}' / 'meg'
            / f'sub-{subject}_task-{task}_run-01_proc-{processing}_raw.fif')

# Main function
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="External directory containing BIDS_long_* folders.")
    parser.add_argument(
        "--input-source", choices=["raw", "derivatives"],
        default="raw", help="FIF source: raw or derivatives without transformation (default: raw).",
    )
    parser.add_argument(
        "--processing", choices=["sss", "filt", "filtecg04eog08"], default="sss",
        help="Derivative processing tag; ignored for raw inputs (default: sss).",
    )
    parser.add_argument("--subjects-file", type=Path,
                        default=COMMON_DATA / "meglong_rest_subjects.tsv")
    parser.add_argument("--age-file", type=Path,
                        default=COMMON_DATA / "meglong_rest_age.tsv")
    parser.add_argument("--output-dir", type=Path, default=INTERMEDIATE_DIR)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    trans_suffix = {
        "raw": "_raw", "derivatives": "",
    }[args.input_source]
    savedir = args.output_dir
    subjectsfile = args.subjects_file
    agefilename = args.age_file
    overwrite = args.overwrite
    if run_selected:
        global selected_subjects
        outputfile = savedir / f'headpos_{task}_longit{trans_suffix}_selectedsubjects.tsv'
    else:
        outputfile = savedir / f'headpos_{task}_longit{trans_suffix}.tsv'

    # -----------------------------------------------------------------------------------------
    # First thing: Check if the output file already exists
    # -----------------------------------------------------------------------------------------
    if outputfile.exists() and not overwrite:
        msg = f"Output file {outputfile} already exists. Use --overwrite to recreate it."
        logging.info(msg)
        print(msg)
        return

    # -----------------------------------------------------------------------------------------
    # Load dataframe with the subjects and their corresponding arms
    # -----------------------------------------------------------------------------------------
    subjectsdf = pd.read_csv(subjectsfile, sep='\t').set_index('subject')
    subjects = subjectsdf.index.tolist()
    subjects = [s for s in subjects if s not in exclude_subjects]
    print(f'Number of subjects included in this sample: {len(subjects)}')
    if run_selected:
        subjects = selected_subjects

    # -----------------------------------------------------------------------------------------
    # Load age data
    # -----------------------------------------------------------------------------------------
    if not run_selected:
        agedf = pd.read_csv(agefilename, sep='\t').set_index('ccid')
        agedf = agedf.rename(columns={'p2_meg_age':'p2_age', 'p5_meg_age':'p5_age'})
        agedf = agedf.loc[subjects] # select only the rows corresponding to the subjects in this sample

    # -----------------------------------------------------------------------------------------    # Create empty dataframe to store head position data
    # -----------------------------------------------------------------------------------------
    spaces = ('Head', 'Device')
    coords = ('x', 'y', 'z')
    varsoi = ['Radius']
    varsoi += [f'Origin_{space}_Coord_{coord}' for space in spaces for coord in coords]
    outdf = initialize_dataframe(varsoi)

    for subject in subjects:
        for phase in phases:
            t0 = time.time()

            # Create a temporary dataframe to store the variables for this subject and phase
            tmpdf = initialize_dataframe(varsoi)

            if not run_selected:
                # Save subject, phase, age0 and deltaAge in the dataframe
                tmpdf = pd.concat([tmpdf, pd.DataFrame({'subject': [subject],
                                                        'phase': [phase],
                                                        'Age0': [agedf.loc[subject, 'p2_age']],
                                                        'deltaAge': [agedf.loc[subject, f'{phase}_age'] - agedf.loc[subject, 'p2_age']]})],                             ignore_index=True)
            else:
                tmpdf = pd.concat([tmpdf, pd.DataFrame({'subject': [subject],
                                                        'phase': [phase]})], ignore_index=True)

            # Define subject-specific directories and files
            if subject not in subjectsdf.index:
                arm = 1
            else:
                arm = subjectsdf.loc[subject,'arm']

            rawfile = input_file(
                args.data_dir, subject, phase, arm, args.input_source, args.processing,
            )

            if not rawfile.exists():
                msg = f'File {rawfile} does not exist, skipping subject {subject} phase {phase}.'
                print(msg, flush=True)
                logger.warning(msg)
                continue

            info = mne.io.read_info(rawfile, verbose=False)
            radius, origin_head, origin_device = mne.bem.fit_sphere_to_headshape(info, dig_kinds='auto', units='m', verbose=None)

            # Save the head sphere radius in the temporary dataframe
            tmpdf.loc[0, 'Radius'] = radius * 1000 # in mm, because mne returns it in meters

            # Save head center coordinates in the temporary dataframe
            for space in spaces:
                for i, coord in enumerate(coords):
                    coord_val = eval(f'origin_{space.lower()}[i]') * 1000 # in mm, because mne returns it in meters
                    tmpdf.loc[0, f'Origin_{space}_Coord_{coord}'] = coord_val

            # Append the temporary dataframe to the output dataframe (adds a new row)
            outdf = pd.concat([outdf, tmpdf], ignore_index=True)

            t1 = time.time()
            deltat = t1 - t0
            msg = f'Subject {subject} head centre computed in {deltat:.2f} seconds.'
            print(msg, flush=True)
            logger.info(msg)

    # Preserve the original index column in the intermediate table.
    # Save the output dataframe to a file
    savedir.mkdir(parents=True, exist_ok=True)
    outdf.to_csv(outputfile, sep='\t')
    print(f'Saved {len(outdf)} head-position rows to {outputfile}')

# --- Other functions ---
def initialize_dataframe(varsoi):
    # Create an empty dataframe to store the final results
    columns = ['subject', 'phase', 'Age0', 'deltaAge']
    columns.extend(varsoi)
    df = pd.DataFrame(columns=columns)
    return df

# --------------------------------
if __name__ == "__main__":
    main()

