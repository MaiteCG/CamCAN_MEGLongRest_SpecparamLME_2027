'''
Script: headmov_createtsv.py (derived from headmov_summary.py)

Description: Computes summary measures for head motion, that will
 be used as covariates in LME analyses.

Output: A tsv file per task and phase with head motion summary measures
 for all subjects in the longitudinal sample.

Author: Maité Crespo García
Affiliation: MRC Cognition and Brain Sciences Unit, Cambridge, UK
Date: 17/12/2025

'''
import argparse
import logging
from pathlib import Path
import time

import mne
import numpy as np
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

cropdata = 532

lfreq = 0.1 #Hz
hfreq = 145.0 #Hz
fsample = 300.0 #Hz
frange = f"{round(lfreq, 1)}-{int(hfreq)}Hz"

trans = True # Whether to use head transformation or not
zmm = 44 # destination z coordinate head position in mm

overwrite = False

# exclude_subjects = ['CC520597', 'CC620685', 'CC612069', 'CC510321']
selected_subjects = ['CC520552', ] #['CC310051', 'CC420173', 'CC520980'] # , 'CC520597', 'CC420094', 'CC520562' ['CC420094', 'CC520552', 'CC520562'] # detected as outlier in previous checks
run_selected = False

# Directories and files
if trans:
    deriv_folder = f'mne-bids-pipeline_{pipver}_filt{frange}_fs{int(fsample)}Hz_trans_z{zmm}mm'
else:
    deriv_folder = f'mne-bids-pipeline_{pipver}_filt{frange}_fs{int(fsample)}Hz'


def main():

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="External directory containing BIDS_long_* folders.")
    parser.add_argument("--subjects-file", type=Path,
                        default=COMMON_DATA / "meglong_rest_subjects.tsv")
    parser.add_argument("--output-dir", type=Path, default=INTERMEDIATE_DIR)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument('--subject', type=str, default=None, dest='subject', action='store')
    parser.add_argument('--phase', choices=phases, default=None)
    args = parser.parse_args()
    subjlistfile = args.subjects_file
    overwrite = args.overwrite

    # Read file with subjects and arms
    subjectsdf = pd.read_csv(subjlistfile, sep='\t').set_index('subject')

    if args.subject is not None:
        subjects = [args.subject]
    else:
        subjects = subjectsdf.index.tolist()

    if args.phase is not None:
        phases_to_process = [args.phase]
    else:
        phases_to_process = phases


    # ---- Define head motion tsv file (output) ----
    if run_selected:
        headmotionfile = args.output_dir / f'meglong_{task}_headmov_selectedsubjects.tsv'
        subjects = selected_subjects
    else:
        headmotionfile = args.output_dir / f'meglong_{task}_headmov.tsv'

    if headmotionfile.exists() and not overwrite:
        msg = f'Head motion file {headmotionfile} already exists. Use --overwrite to recreate it.'
        print(msg)
        logger.info(msg)
        return

    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Create the dataframe that will contain head movement values, per subject and phase
    headmov = pd.DataFrame(columns=['Subject', 'Phase', 'STD_EuclidDist_Headposmm', 'MaxDisplac_RelMedian_x_mm', 'MaxDisplac_RelMedian_y_mm', 'MaxDisplac_RelMedian_z_mm', 'MaxDisplac_RelMedian_mm', 'MaxDisplac_Diff_x_mm_per_s', 'MaxDisplac_Diff_y_mm_per_s', 'MaxDisplac_Diff_z_mm_per_s', 'MaxDisplac_Diff_mm_per_s', 'MedianDisplac_Diff_mm_per_s', 'P95Displac_Diff_mm_per_s', 'Median_x_mm', 'Median_y_mm', 'Median_z_mm'])
    headmov['Subject'] = np.repeat(subjects, len(phases_to_process))
    headmov['Phase'] = phases_to_process * len(subjects)

    # loop over subjects
    for id in subjects:
        if run_selected:
            armx = 1
        else:
            armx = subjectsdf.loc[id,'arm']

        for phase in phases_to_process:
            t0 = time.time()

            # ---- Define Directories ----
            bids_project_folder = f'BIDS_long_{phase}_{task}_arm{armx}'
            derivdir = args.data_dir / bids_project_folder / 'derivatives' / deriv_folder
            megdir = derivdir / ('sub-' + id) / 'meg'

            # ---- Define Head position file ----
            fname = f'sub-{id}_task-{task}_run-01_headpos.txt'
            headposfile = megdir / fname

            if not headposfile.exists():
                msg = f'File {headposfile} does not exist, skipping subject {id} in phase {phase}.'
                print(msg)
                logger.error(msg)
                continue

            # read head position file with pandas to get the column names
            tmpdf = pd.read_csv(headposfile, sep='\t')
            hpnames = tmpdf.columns.tolist() # should give the column names in a list, but

            # get the column names properly
            if len(hpnames) == 1:
                hpnames = hpnames[0].split()
            #print(hpnames)

            # read head position file with mne functions (properly reads the head position data)
            # This is the "time-varying device-to-head transformation parameters,"
            head_pos = mne.chpi.read_head_pos(headposfile) # this contains the quaternions

            # Convert to head-to-device transform
            #inv_head_pos = mne.transforms.invert_transform(raw.info["dev_head_t"]) #mne.transforms.invert_transform(head_pos) # this contains the quaternions, but in head-to-device format

            #xyz = head_pos[:, hpnames.index('q4'):hpnames.index('g-value')] # get the x, y, z coordinates of the head position (in m)
            #xyz_mm = xyz*1000 # convert to mm
            # get translation, rotation and time arrays from head position data (mne function)
            trans, rot, tm = mne.chpi.head_pos_to_trans_rot_t(head_pos) # tm is time

            # also ensures pos is okay
            # trans, rot, and t are for dev_head_t, but what we really want
            # is head_dev_t (i.e., where the head origin is in device coords)
            use_trans = np.einsum('ijk,ik->ij', rot[:, :3, :3].transpose([0, 2, 1]),
                                -trans) * 1000

            fsample_hp = 1/np.median(np.diff(tm)) # Median sampling frequency from recorded timestamps.

            #trans_mm = trans*1000 # convert to mm

            xyz_mm = use_trans
            median_pos= np.median(xyz_mm, axis=0) # median position across time points, per dimension

            trans_mm_rel = xyz_mm - median_pos# translation relative to median position, per time point and dimension

            euclid_dist = np.linalg.norm(trans_mm_rel, axis=1)
            std_euclid_dist = np.std(euclid_dist)
            # Store the values in the dataframe
            row = (headmov['Subject'] == id) & (headmov['Phase'] == phase)
            headmov.loc[row, 'STD_EuclidDist_Headposmm'] = std_euclid_dist

            max_displac_relmedian_x_mm = np.max(np.abs(trans_mm_rel[:,0]))
            max_displac_relmedian_y_mm = np.max(np.abs(trans_mm_rel[:,1]))
            max_displac_relmedian_z_mm = np.max(np.abs(trans_mm_rel[:,2]))
            max_displac_relmedian_mm = np.max(euclid_dist)

            headmov.loc[row, 'MaxDisplac_RelMedian_x_mm'] = max_displac_relmedian_x_mm
            headmov.loc[row, 'MaxDisplac_RelMedian_y_mm'] = max_displac_relmedian_y_mm
            headmov.loc[row, 'MaxDisplac_RelMedian_z_mm'] = max_displac_relmedian_z_mm
            headmov.loc[row, 'MaxDisplac_RelMedian_mm'] = max_displac_relmedian_mm

            # Get the difference between time points, per dimension
            max_displac_diff_x_mm = np.max(np.abs(np.diff(xyz_mm[:,0])))
            max_displac_diff_y_mm = np.max(np.abs(np.diff(xyz_mm[:,1])))
            max_displac_diff_z_mm = np.max(np.abs(np.diff(xyz_mm[:,2])))
            max_displac_diff_mm = np.max(np.linalg.norm(np.diff(xyz_mm, axis=0), axis=1))

            headmov.loc[row, 'MaxDisplac_Diff_x_mm_per_s'] = max_displac_diff_x_mm
            headmov.loc[row, 'MaxDisplac_Diff_y_mm_per_s'] = max_displac_diff_y_mm
            headmov.loc[row, 'MaxDisplac_Diff_z_mm_per_s'] = max_displac_diff_z_mm
            headmov.loc[row, 'MaxDisplac_Diff_mm_per_s'] = max_displac_diff_mm

            step = np.linalg.norm(np.diff(xyz_mm, axis=0), axis=1)  # Displacement per recorded interval; no resampling.

            median_disp = np.median(step)          # Historical column name assumes approximately 1-s intervals.
            p95_disp = np.percentile(step, 95)     # mm/s

            headmov.loc[row, 'MedianDisplac_Diff_mm_per_s'] = median_disp
            headmov.loc[row, 'P95Displac_Diff_mm_per_s'] = p95_disp

            headmov.loc[row, 'Median_x_mm'] = median_pos[0]
            headmov.loc[row, 'Median_y_mm'] = median_pos[1]
            headmov.loc[row, 'Median_z_mm'] = median_pos[2]

            # save out the head motion dataframe to tsv file (intermediate saving)
            headmov.to_csv(headmotionfile, sep='\t', index=False)

            # Timing and logging
            t1 = time.time()
            deltat = t1 - t0
            msg = f'Subject {id} in phase {phase}: head movement saved in tsv file in {deltat:.2f} seconds.'
            print(msg)
            logger.info(msg)

    # Historical *_mm_per_s columns are retained without changing calculations.
    # They are per-interval displacements where timestamp intervals differ from 1 s.
    # Final save of the head motion dataframe to tsv file
    headmov.to_csv(headmotionfile, sep='\t', index=False)
    msg = f'Head movement tsv file saved in {headmotionfile}.'
    print(msg)
    logger.info(msg)

if __name__ == "__main__":
    main()
