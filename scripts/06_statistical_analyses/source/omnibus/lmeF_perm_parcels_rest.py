"""
Rest parcel omnibus F-statistics and permutation correction.

LME age * sex interaction, F test against the null model without the age factors, applied over all PARCELS, to obtain the spatial distribution of the effects. Then, it performs a CLUSTER-based permutation test to obtain the corrected p-values for the effects of interest.

This script implements a permutation scheme for a linear mixed effects model
with two-session subject blocks. It generates a common randomisation scheme
to be reused across all target variables in a permutation iteration. The script
also includes functions to permute target variables while preserving the two-session subject blocks and to fit the linear mixed effects model using the permuted data.
The permutation scheme is designed to handle missing data by excluding subjects with missing target values in either session. The script also calculates the cluster-maximum statistics across all parameters in each permutation iteration.
The script is intended to be used in a permutation testing framework for statistical analysis of longitudinal data.

"""
from mne.viz import Brain
from scipy.sparse.csgraph import connected_components
import numpy as np
import matplotlib.pyplot as plt
import mne
mne.set_config('MNE_TQDM', 'off')
import pandas as pd
from pathlib import Path
from pymer4.models import Lmer
from pymer4.stats import lrt
from rpy2 import robjects
from pymer4.bridge import R2pandas
import sys
import os
import os.path as op

from nibabel.freesurfer.io import read_annot, read_geometry
from scipy import sparse

CODE_DIR = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(CODE_DIR))

from common.dataset import get_agefactors_df
from common.parcels import get_labels_names

import maipy.mcgdirs as dirs
DATA_DIR = Path(dirs.mysandboxdatadir)

DERIV_DIR = DATA_DIR / "BIDS_test" / "derivatives"
FREESURFER_DIR = DERIV_DIR / "freesurf_long"
FSAVERAGE_DIR = FREESURFER_DIR / "fsaverage"

# LOAD_STATS_DIR = DERIV_DIR / "after_enigma" / "fooof_results" / "stats"
        

STATS_DIR = DATA_DIR / "BIDS_long_p5_rest_arm1" / "derivatives" / "aperiodic_filt0.1-145Hz_fs300Hz" / "stats"

ICSELECTION = 'ecg04eog08' # set to 'ecg04eog08' for clean data, 'eog08' for data with only EOG removed, 'allbutecg04' for data with only ECG components in, all brain and EOG data removed.

DOINTERPOLATION = True # whether to use the interpolated data (True) or the original data (False)
SINTERP = '' if DOINTERPOLATION else '_nointerp'

IGNORENOISEPEAK = False # whether to ignore the noise peaks in the data (True) or not (False)
SIGNORENOISEPEAKS = '_nonoisepeaks' if IGNORENOISEPEAK else '' 

LOGDIFF = False # whether to use the data from log10(rest) - log10(emptyroom)
TORATIO = '' # whether to use the data from rest / emptyroom ratio (True) or not (False) #'toemptyroomratiofilt' if not logdiff else ''

KNEE=False # whether to fit the aperiodic component with a knee (instead of a simple power law, or fixed mode). 
WITHKNEE = 'knee' if KNEE else ''
# aperiodic_mode = 'knee' if KNEE else 'fixed'

FITTING_PARAM = 'finley' # 'schmidt' # 'oursv2' #'oursv1' # 

# ---- Define the version of bands division to use ----
BANDSDIV = '2betas' # '2betas' or '3betas'
WITHOFFSET = False # whether to include the offset parameter in the statistical analyses (LME)
WITHOFFSET_STR = '_withoffset' if WITHOFFSET else ''


N_PERM = 10000 # number of randomisations to perform for the permutation test
MIN_SUBJECTS = 70 # minimum number of subjects required for a parcel

POSTFIX = '' #'_peakminustotalnoise' if logdiff else ''

if ICSELECTION == 'ecg04eog08' and DOINTERPOLATION==True and IGNORENOISEPEAK==False and LOGDIFF==False and TORATIO=='':
    LOAD_FOLDER = f'lmeF_clusmass_{FITTING_PARAM}{WITHKNEE}_{BANDSDIV}{WITHOFFSET_STR}{SINTERP}{SIGNORENOISEPEAKS}_{N_PERM}rand'
else:
    LOAD_FOLDER = f'lmeF_clusmass_{FITTING_PARAM}{WITHKNEE}_{BANDSDIV}{WITHOFFSET_STR}{SINTERP}{SIGNORENOISEPEAKS}_{ICSELECTION}{TORATIO}{POSTFIX}_{N_PERM}rand'


# LOAD_DIR = STATS_DIR / LOAD_FOLDER
SAVE_DIR = STATS_DIR / 'parcels' / LOAD_FOLDER

LOAD_STATS_DIR = STATS_DIR / 'parcels'

# PROC = 'filt' + ICSELECTION #'sss' #'clean'

OVERWRITE = False # whether to overwrite existing files (True) or not (False)

RNG = np.random.default_rng(12345)

RUN_LOCAL = False # whether to run the permutation test locally (True) or send it to the cluster (False)
RUN_PERMUTATIONS = True # whether to run the permutation test (True) or not (False)

# Submit one parameter at a time, within the per-user memory and job limits.
# Initial memory request; confirm peak RSS on representative full chunks.
# Permutations run sequentially, so chunk length does not multiply fit memory.
CLUSTER_MEM_GB_PER_JOB = 6
CLUSTER_TOTAL_MEM_GB = 840
CLUSTER_MAX_ACTIVE_JOBS = 128
CLUSTER_MAX_QUEUED_JOBS = 128
CLUSTER_MAX_TIMEOUT_HOURS = 168
CLUSTER_SECS_PER_PERM = 600  # Seconds for ONE permutation across ALL parcels; calibrate on cluster.
CLUSTER_TIMEOUT_SAFETY_FACTOR = 1.5
CLUSTER_TIMEOUT_OVERHEAD_MIN = 10

EFFECTS_OF_INTEREST = [
                "A0",
                "dA",
                "A0:dA",
            ]

PARAMETERS_OF_INTEREST = ['high_alpha_band_power', 'high_alpha_peak_frequency', 'low_alpha_band_power', 'low_alpha_peak_frequency', 'exponent', 'alpha_band_power', 'alpha_peak_frequency', 'beta_band_power', 'beta_peak_frequency', 'low_beta_band_power', 'low_beta_peak_frequency', 'high_beta_band_power', 'high_beta_peak_frequency', 'gamma_band_power'] #, ] #,  'theta_band_power', 'theta_peak_frequency', 
# 
COVARIATES_FILE = DATA_DIR / 'meglong_covariates.tsv'

THRESHOLD_TFCE = dict(start=0, step=0.5)

def main():

    # Read parcel names without writing adjacency or creating result directories.
    parcels_names = [name.replace('-', '_') for name in get_labels_names(str(FREESURFER_DIR))]
    prepared_parameters = {}

    for parameter in PARAMETERS_OF_INTEREST:
        parameter_str = parameter.replace('_band', '')
        datafile = LOAD_STATS_DIR / f'{parameter_str}_aslongpaper.csv'

        if not datafile.exists():
            print(f"Data file {datafile} does not exist. Skipping {parameter}.")
            continue

        # 1. Load the data (subject, session, A0, dA, + all parameters)
        data_df = load_data(datafile)
        
        # 2. Ensure same parcels names in dataframe as in adjacency
        data_df, parcels = check_parcels_names(data_df, parcels_names)
        # NOTE: parcels and parcels_names should be the same at this point

        # 3. Add dA and A0 to the dataframe, if not present.
        data_df = add_dA_A0(data_df)

        # 4. Add the covariate(s) to the dataframe. In this case, we add 'sex' only.
        covariates_list=['sex']
        data_df = add_covariates(data_df, COVARIATES_FILE, covariates_list)

        # 5. Reorder and select only the necessary columns
        data_df = data_df.loc[:, ['subject', 'session', 'A0', 'dA'] + covariates_list + parcels]
        
        # 6. Change encoding of categorical variables (sex)
        data_df['sex'] = data_df['sex'].map({"'M'": 'Male', "'F'": 'Female', "F'": 'Female', "M": 'Male', "F": 'Female'})

        counts = count_complete_subjects(data_df, parcels, covariates_list)
        n_eligible = int((counts >= MIN_SUBJECTS).sum())
        if not n_eligible:
            maximum = int(counts.max()) if len(counts) else 0
            print(f"Skipping {parameter}: no parcel has at least {MIN_SUBJECTS} "
                  f"complete subjects (maximum: {maximum}).")
            continue
        print(f"{parameter}: {n_eligible}/{len(parcels)} parcels meet "
              f"the {MIN_SUBJECTS}-complete-subject requirement.")
        prepared_parameters[parameter] = (data_df, parcels, covariates_list)

    if not prepared_parameters:
        print("No parameters meet the complete-subject requirement; no results created.")
        return

    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    parcel_adjacency, adjacency_names = load_parcel_adjacency_and_names()
    if list(adjacency_names) != parcels_names:
        raise ValueError("Cached adjacency parcel names do not match the input parcel order.")
    parameters_of_interest = list(prepared_parameters)
    parameters_completed = np.zeros(len(parameters_of_interest), dtype=bool)
    for parameter in parameters_of_interest:
        data_df, parcels, covariates_list = prepared_parameters[parameter]

        # 7. Compute the observed statistics for each channel of the current parameter using the original data. If the observed statistics have already been computed and saved, this step will be skipped unless OVERWRITE is set to True.
        print(f"Computing observed statistics for parameter: {parameter}")
        run_observed_stats(data_df, parameter, parcels, covariates_list)

        # # 8. Find the observed clusters for each effect of interest using the original data.
        # find_observed_chisq_clusters(parameter, parcel_adjacency, SAVE_DIR)
        # find_observed_f_clusters(parameter, parcel_adjacency, SAVE_DIR)
        

        if RUN_PERMUTATIONS:
            # 8. Generate or load the common randomisation scheme to be reused across all target variables in each permutation iteration, for all permutations. This scheme will be saved once, then only loaded.
            permutation_scheme = load_or_make_permutation_scheme(data_df, subject_col="subject")

            # 9. Find missing permutations
            missing = find_missing_permutations(parameter)
            #print(f"Missing permutations for {parameter}: {missing}")
            print(f"Number of missing permutations: {len(missing)}")

            if OVERWRITE:
                print("Overwriting existing permutations.")
                missing = list(range(N_PERM))

            if len(missing) > 0:
                if RUN_LOCAL:                
                    for p in sorted(missing):

                        # 10. For each missing permutation, get the corresponding permutation scheme and run the permutation test for all parameters, either in parallel on the cluster or locally, depending on the RUN_LOCAL flag.                    
                        run_permutation_test(data_df, parameter, parcels, covariates_list, i_perm=p, permutation_scheme=permutation_scheme[p])
                        # raise ValueError("Stopping after one permutation for testing purposes. Remove this line to run all permutations.")

                else:
                    missing_sorted = sorted(missing)
                    max_workers, max_per_chunk = cluster_job_limits(
                        CLUSTER_MEM_GB_PER_JOB, CLUSTER_SECS_PER_PERM
                    )
                    # Finish each array before submitting the next array/parameter.
                    array_capacity = max_workers * max_per_chunk
                    for start in range(0, len(missing_sorted), array_capacity):
                        jobs = send_to_cluster(
                            data_df, parameter, parcels, covariates_list,
                            missing_sorted[start:start + array_capacity],
                            permutation_scheme,
                            mem_gb=CLUSTER_MEM_GB_PER_JOB,
                            secs_per_perm=CLUSTER_SECS_PER_PERM,
                        )
                        errors = []
                        for job in jobs:
                            try:
                                job.result()
                            except Exception as exc:
                                errors.append((job.job_id, repr(exc)))
                        if errors:
                            raise RuntimeError(
                                f"{parameter}: {len(errors)} of {len(jobs)} chunks failed; "
                                f"first failures: {errors[:5]}"
                            )

            # Correct results in this run once all newly submitted jobs finish.
            incomplete = find_missing_permutations(parameter)
            if incomplete:
                raise RuntimeError(f'{parameter}: {len(incomplete)} permutations remain incomplete.')
            if not incomplete:
                parameters_completed[parameters_of_interest.index(parameter)] = True
                print("All permutations have been computed.")

                # --------------------------------------------------------------
                # MCC part I. Save the maximal statistics across parcels for the current parameter, for each permutation. This will be used to compute the corrected p-values for parcels across all parameters.
                # --------------------------------------------------------------
              
                max_stats_file = SAVE_DIR / parameter / "max_null_stats.npy"

                if max_stats_file.exists() and not OVERWRITE:
                    print(f"Maximal statistics across parcels for {parameter} already computed and saved in {max_stats_file}.")
                
                else:
                    
                    # Find parcels meeting MIN_SUBJECTS for the permutation test.
                    observed_stats = load_observed_stats(parameter, stat_type='f')
                    mask = observed_stats.loc[parcels_names, 'n_subjects'] >= MIN_SUBJECTS

                    max_stats = {'max_chisq': np.empty(N_PERM), 'max_f': np.empty(N_PERM)}

                    for p in range(N_PERM):
                        perm_file = SAVE_DIR / parameter / "permutations" / f"perm_{p:05d}.npy"
                        if not perm_file.exists():
                            raise FileNotFoundError(f"Permutation file {perm_file} does not exist.")
                        
                        stats_this_perm = np.load(perm_file, allow_pickle=True).item()
                        max_stats['max_chisq'][p] = np.max(stats_this_perm['chisq'][mask])
                        max_stats['max_f'][p] = np.max(stats_this_perm['f'][mask])
                        # print(f"Permutation {p}: max_chisq = {max_stats['max_chisq'][p]}, max_f = {max_stats['max_f'][p]}")

                    np.save(max_stats_file, max_stats)

                # Run the code to compute the max stat corrected p-values across parcels for the current parameter (partial correction).

                corrected_f_stats_file = SAVE_DIR / parameter / "corrected_max_f_stats.tsv"
                corrected_chisq_stats_file = SAVE_DIR / parameter / "corrected_max_chisq_stats.tsv"

                if all([corrected_f_stats_file.exists(), corrected_chisq_stats_file.exists()]) and not OVERWRITE:
                    print(f"Corrected statistics for {parameter} already computed and saved in {corrected_f_stats_file} and {corrected_chisq_stats_file}.")
                else:
                    print(f"Computing corrected statistics for {parameter}...")

                    # Load the observed statistics
                    observed_chisq_stats = load_observed_stats(parameter, stat_type='chisq')
                    observed_f_stats = load_observed_stats(parameter, stat_type='f')

                    observed_chisq_stats = observed_chisq_stats.loc[parcels_names, :].copy()  # Ensure the order matches the parcels
                    observed_f_stats = observed_f_stats.loc[parcels_names, :].copy()  # Ensure the order matches the parcels

                    # Load the max stats across parcels for the current parameter
                    max_stats_file = SAVE_DIR / parameter / "max_null_stats.npy"
                    max_stats = np.load(max_stats_file, allow_pickle=True).item()

                    # Compute corrected p-values for each parcel based on the max stats
                    observed_chisq_stats['Corrected_p'] = np.nan
                    observed_chisq_stats['Corrected_sig'] = ''
                    observed_f_stats['Corrected_p'] = np.nan
                    observed_f_stats['Corrected_sig'] = ''

                    for parcel in parcels_names:
                        if observed_chisq_stats.loc[parcel, 'n_subjects'] >= MIN_SUBJECTS:
                            chisq_value = observed_chisq_stats.loc[parcel, 'Chisq']
                            chisq_corrected_p = (np.sum(max_stats['max_chisq'] >= chisq_value) + 1) / (N_PERM + 1)
                            observed_chisq_stats.loc[parcel, 'Corrected_p'] = chisq_corrected_p
                            observed_chisq_stats.loc[parcel, 'Corrected_sig'] = '***' if chisq_corrected_p < 0.001 else ('**' if chisq_corrected_p < 0.01 else ('*' if chisq_corrected_p < 0.05 else ''))

                        if observed_f_stats.loc[parcel, 'n_subjects'] >= MIN_SUBJECTS:
                            f_value = observed_f_stats.loc[parcel, 'stat']
                            f_corrected_p = (np.sum(max_stats['max_f'] >= f_value) + 1) / (N_PERM + 1)
                            observed_f_stats.loc[parcel, 'Corrected_p'] = f_corrected_p
                            observed_f_stats.loc[parcel, 'Corrected_sig'] = '***' if f_corrected_p < 0.001 else ('**' if f_corrected_p < 0.01 else ('*' if f_corrected_p < 0.05 else ''))

                    # Save the corrected statistics to new files
                    observed_chisq_stats.to_csv(corrected_chisq_stats_file, sep='\t')
                    observed_f_stats.to_csv(corrected_f_stats_file, sep='\t')

                # Run the code to compute the TFCE cluster statistics

                observed_clusters_file = SAVE_DIR / parameter / "observed_tfce_f_clusters.npy"
                maxnull_clusters_file = SAVE_DIR / parameter / "max_null_tfce_f_clusters.npy"

                if all([observed_clusters_file.exists(), maxnull_clusters_file.exists()]) and not OVERWRITE:
                    print(f"Observed and permuted clusters for {parameter} already computed and saved in {observed_clusters_file} and {maxnull_clusters_file}.")
                
                else:
                    print(f"Computing TFCE cluster statistics for {parameter}...")

                    # Find the parcels that do not meet the minimum subject threshold for the permutation test.
                    observed_stats = load_observed_stats(parameter, stat_type='f')
                    mask_bad = observed_stats.loc[parcels_names, 'n_subjects'] < MIN_SUBJECTS

                    # Convert the stats to array and set the parcels below MIN_SUBJECTS to zero.
                    observed_stats = observed_stats.loc[parcels_names, 'stat'].to_numpy()
                    observed_stats[mask_bad] = 0  # Zero parcels below MIN_SUBJECTS.
                   
                    # --- 1. Compute Observed TFCE Scores ---
                    observed_tfce = run_mne_tfce(observed_stats, parcel_adjacency, threshold_tfce=THRESHOLD_TFCE)
                    np.save(observed_clusters_file, observed_tfce)                    
                    
                    # --- 2. Compute Permuted TFCE Scores ---
                    max_null_tfce = np.zeros(N_PERM)

                    print(f"Computing max null TFCE scores for {parameter}...")

                    for p in range(N_PERM):
                        perm_file = SAVE_DIR / parameter / "permutations" / f"perm_{p:05d}.npy"
                        if not perm_file.exists():
                            raise FileNotFoundError(f"Permutation file {perm_file} does not exist.")
                            
                        stats_this_perm = np.load(perm_file, allow_pickle=True).item()
                        perm_stats = stats_this_perm['f']  # Use the F-statistics for the permutation
                        perm_stats[mask_bad] = 0  # Zero parcels below MIN_SUBJECTS.

                        # Transform this permutation's stat map into a TFCE map
                        perm_tfce_map = run_mne_tfce(perm_stats, parcel_adjacency, threshold_tfce=THRESHOLD_TFCE)
                        
                        # Track ONLY the single maximum TFCE score across the entire asset network
                        max_null_tfce[p] = np.max(perm_tfce_map)

                    np.save(maxnull_clusters_file, max_null_tfce)
                        

                # Run the code to MCC the current parameter's TFCE cluster statistics across all parcels (partial correction).

                parcels_corrected_p_file = SAVE_DIR / parameter / "corrected_tfce_f_p_values.npy"
                corrected_stats_file = SAVE_DIR / parameter / "corrected_tfce_f_stats.tsv"

                if all([parcels_corrected_p_file.exists(), corrected_stats_file.exists()]) and not OVERWRITE:
                    print(f"Corrected TFCE cluster statistics for {parameter} already computed and saved in {parcels_corrected_p_file} and {corrected_stats_file}.")
                
                else:
                    print(f"Computing corrected TFCE cluster statistics for {parameter}...")

                    # --- 3. Calculate Family-Wise Error (FWE) Corrected P-Values ---
                    # For each source, count how many times the max null score exceeded the observed score
                    # Load the observed TFCE scores and the max null TFCE scores
                    observed_tfce = np.load(observed_clusters_file, allow_pickle=True)
                    max_null_tfce = np.load(maxnull_clusters_file, allow_pickle=True)
                    observed_tfce = list(observed_tfce)  # Convert to list for easier iteration
                    p_values = np.zeros_like(observed_tfce)

                    for source_idx in range(len(observed_tfce)):
                        # Percentage of null maximums greater than or equal to observed score
                        num_exceeding = np.sum(max_null_tfce >= observed_tfce[source_idx])
                        p_values[source_idx] = (num_exceeding +1) / (N_PERM + 1)  # Add 1 to numerator and denominator for a conservative estimate 

                    # Save the corrected p-values for each parcel
                    np.save(parcels_corrected_p_file, p_values)

                    observed_stats = load_observed_stats(parameter, stat_type='f')
                    observed_stats = observed_stats.loc[parcels_names, :].copy()  # Ensure the order matches the parcels
                    observed_stats['Corrected_p'] = p_values
                    observed_stats['Corrected_sig'] = observed_stats['Corrected_p'].apply(lambda p: '***' if p < 0.001 else ('**' if p < 0.01 else ('*' if p < 0.05 else '')))

                    observed_stats.to_csv(corrected_stats_file, sep='\t')
                    # raise ValueError(f"Corrected TFCE cluster statistics for {parameter} computed and saved in {parcels_corrected_p_file} and {corrected_stats_file}. Please check the results.")
                
                    plot_clusters_on_brain(parameter, SAVE_DIR, FREESURFER_DIR, correction_type='tfce', allparams=False)
                    plot_clusters_on_brain(parameter, SAVE_DIR, FREESURFER_DIR, correction_type='max', allparams=False)
                    # raise ValueError(f"TFCE cluster statistics for {parameter} computed and saved. Please check the results.")

    #===============================================================================================
    # MCC across all parameters
    # --------------------------------------------------------------------------
    #                 
    # Correct cluster p-values across all parameters
    if RUN_PERMUTATIONS and np.all(parameters_completed):   

        max_stats_across_parameters = {
            "chisq": np.full(N_PERM, -np.inf),
            "f": np.full(N_PERM, -np.inf),
        }

        def checked_array(values, shape, description):
            values = np.asarray(values, dtype=float)
            if values.shape != shape or not np.isfinite(values).all():
                raise ValueError(
                    f"{description}: expected finite values with shape {shape}, "
                    f"got {values.shape}"
                )
            return values
        
        for parameter in parameters_of_interest:
            parameter_dir = SAVE_DIR / parameter

            # Read each parameter's complete max-stat arrays once.
            max_stats = np.load(
                parameter_dir / "max_null_stats.npy",
                allow_pickle=True,
            ).item()

            for stat_type, saved_key in (
                ("chisq", "max_chisq"),
                ("f", "max_f"),
            ):
                null_maxima = checked_array(
                    max_stats[saved_key],
                    (N_PERM,),
                    f"{parameter}: {saved_key}",
                )
                max_stats_across_parameters[stat_type] = np.maximum(
                    max_stats_across_parameters[stat_type],
                    null_maxima,
                )

        np.save(SAVE_DIR / "max_stats_across_parameters.npy", max_stats_across_parameters)

        # Compute corrected p-values for each parcel of each parameter, based on the maximum statistics.
        for parameter in parameters_of_interest:

            chisq_stats = load_observed_stats(parameter, stat_type='chisq')
            f_stats = load_observed_stats(parameter, stat_type='f')

            chisq_stats = chisq_stats.loc[parcels_names, :].copy()  # Ensure the order matches the parcels
            f_stats = f_stats.loc[parcels_names, :].copy()  # Ensure the order matches the parcels

            chisq_stats['Corrected_p'] = np.nan
            chisq_stats['Corrected_sig'] = ''

            f_stats['Corrected_p'] = np.nan
            f_stats['Corrected_sig'] = ''

            for parcel in chisq_stats.index:
                chisq_value = chisq_stats.loc[parcel, 'Chisq']
                f_value = f_stats.loc[parcel, 'stat']

                chisq_corrected_p = (np.sum(max_stats_across_parameters['chisq'] >= chisq_value) + 1) / (N_PERM + 1)
                f_corrected_p = (np.sum(max_stats_across_parameters['f'] >= f_value) + 1) / (N_PERM + 1)

                # Save for parcels meeting MIN_SUBJECTS, otherwise leave as NaN.
                if chisq_stats.loc[parcel, 'n_subjects'] >= MIN_SUBJECTS:
                    chisq_stats.loc[parcel, 'Corrected_p'] = chisq_corrected_p
                    chisq_stats.loc[parcel, 'Corrected_sig'] = '***' if chisq_corrected_p < 0.001 else ('**' if chisq_corrected_p < 0.01 else ('*' if chisq_corrected_p < 0.05 else ''))

                if f_stats.loc[parcel, 'n_subjects'] >= MIN_SUBJECTS:
                    f_stats.loc[parcel, 'Corrected_p'] = f_corrected_p
                    f_stats.loc[parcel, 'Corrected_sig'] = '***' if f_corrected_p < 0.001 else ('**' if f_corrected_p < 0.01 else ('*' if f_corrected_p < 0.05 else ''))

            # Save the corrected statistics to new files
            chisq_stats.to_csv(SAVE_DIR / parameter / "corrected_max_chisq_stats_allparams.tsv", sep='\t')
            f_stats.to_csv(SAVE_DIR / parameter / "corrected_max_f_stats_allparams.tsv", sep='\t')

        # Correct the saved TFCE cluster statistics across all parcels and parameters.
        # Each entry must use the same permutation across parameters.
        max_tfce_across_parameters = np.full(N_PERM, -np.inf)
        tfce_results_across_parameters = {}

        for parameter in parameters_of_interest:
            parameter_dir = SAVE_DIR / parameter
            # Use the files produced by the current within-parameter step.
            null_tfce = checked_array(
                np.load(parameter_dir / "max_null_tfce_f_clusters.npy"),
                (N_PERM,),
                f"{parameter}: null TFCE maxima",
            )
            observed_tfce = checked_array(
                np.load(parameter_dir / "observed_tfce_f_clusters.npy"),
                (len(parcels_names),),
                f"{parameter}: observed TFCE",
            )

            max_tfce_across_parameters = np.maximum(
                max_tfce_across_parameters, null_tfce
            )
            tfce_results_across_parameters[parameter] = observed_tfce

        np.save(SAVE_DIR / "max_tfce_across_parameters.npy", max_tfce_across_parameters)

        for parameter in parameters_of_interest:
            f_stats = load_observed_stats(parameter, stat_type='f')
            f_stats = f_stats.loc[parcels_names].copy()

            f_stats['observed_tfce'] = tfce_results_across_parameters[parameter]
            f_stats['Corrected_p'] = np.nan
            f_stats['Corrected_sig'] = ''

            for parcel in f_stats.index:
                if f_stats.loc[parcel, 'n_subjects'] >= MIN_SUBJECTS:
                    tfce_value = f_stats.loc[parcel, 'observed_tfce']
                    corrected_p = (np.sum(max_tfce_across_parameters >= tfce_value) + 1) / (N_PERM + 1)
                    f_stats.loc[parcel, 'Corrected_p'] = corrected_p
                    f_stats.loc[parcel, 'Corrected_sig'] = '***' if corrected_p < 0.001 else ('**' if corrected_p < 0.01 else ('*' if corrected_p < 0.05 else ''))

            f_stats.to_csv(SAVE_DIR / parameter / "corrected_tfce_f_stats_allparams.tsv", sep='\t')
        
        

    # 7. Repeat steps 4-6 for a specified number of permutations.
    print("Permutation testing completed.")

    # Plot the corrected observed clusters on brain plots
    for parameter in parameters_of_interest:
        plot_clusters_on_brain(parameter, SAVE_DIR, FREESURFER_DIR, correction_type='tfce', allparams=True)
        plot_clusters_on_brain(parameter, SAVE_DIR, FREESURFER_DIR, correction_type='max', allparams=True)


# ==================================================================================================
#   FUNCTIONS
# --------------------------------------------------------------------------------------------------

def load_data(datafile):
    df = pd.read_csv(datafile)
    if 'phase' in df.columns:
        df.rename(columns={'phase': 'session'}, inplace=True)
    df["session"] = df["session"].str.upper()

    if 'Age0' in df.columns and 'deltaAge' in df.columns:
        df.rename(columns={'Age0': 'A0', 'deltaAge': 'dA'}, inplace=True)
    return df

def load_parcel_adjacency_and_names():
    """
    Load the parcel adjacency matrix and the corresponding parcel names. Save them if not already saved. The adjacency matrix is used to identify clusters of adjacent parcels in the statistical analysis.
    """

    parcels_adjacency_file = SAVE_DIR / "parcels_adjacency.npy"
    if parcels_adjacency_file.exists() and not OVERWRITE:
        print(f"Loading parcel adjacency from {parcels_adjacency_file}")
        parcels_adjacency = np.load(parcels_adjacency_file, allow_pickle=True).item()
        parcel_adjacency = parcels_adjacency['parcel_adjacency']
        parcels_names = parcels_adjacency['parcels_names']

    else:
        print(f"Parcel adjacency file {parcels_adjacency_file} does not exist. Computing parcel adjacency.")

        labels_names = get_labels_names(str(FREESURFER_DIR))

        # parcels must be the exact ordered names used in your statistic vector.
        parcel_adjacency, parcels_names = get_parcel_adjacency(
            FSAVERAGE_DIR, parcel_order=labels_names
        )

        parcels_names = [parcel.replace('-', '_') for parcel in parcels_names]
        print(f"Number of parcels in adjacency: {len(parcels_names)}")

        parcels_adjacency = {'parcel_adjacency': parcel_adjacency, 'parcels_names': parcels_names}

        np.save(parcels_adjacency_file, parcels_adjacency)

    return parcel_adjacency, parcels_names


def check_parcels_names(data_df, parcels_names):
    """
    Ensure that the parcels names in the dataframe match the parcels names in the adjacency matrix."""
    parcels = get_parcels_names(data_df)
    print(f"Number of parcels found in data: {len(parcels)}")
    parcels = [parcel.replace('-', '_') for parcel in parcels]
    data_df.columns = [col.replace('-', '_') for col in data_df.columns]

    # Compare the parcels found in the data with the parcels in the adjacency matrix
    for par1, par2 in zip(parcels, parcels_names):
        if par1 != par2:
            raise ValueError(f"Parcel mismatch: {par1} (data) vs {par2} (adjacency)")
    
    if len(parcels) != len(parcels_names):
        raise ValueError(f"Number of parcels in data ({len(parcels)}) does not match number of parcels in adjacency ({len(parcels_names)})")
    
    return data_df, parcels


def add_dA_A0(data_df):
    """
    Add dA and A0 to the dataframe, if not present.
    """
    if "A0" not in data_df.columns or "dA" not in data_df.columns:
        # Load the age factors
        agefactors = prepare_agefactors()

        # Merge the agefactors dataframe with the data dataframe on subject and session
        data_df.set_index(["subject", "session"], inplace=True)
        data_df = data_df.merge(agefactors, on=["subject", "session"], how="inner")
        data_df.reset_index(inplace=True)
        
    return data_df


def add_covariates(data_df, covariates_file, covariates_list=['sex']):
    """
        Add covariates to the dataframe. In this case, we add 'sex' only.
    """
    # Load covariates and merge with the data_df
    dfcov = pd.read_csv(covariates_file, sep='\t')
    dfcov.rename(columns={'phase': 'session'}, inplace=True)
    dfcov['session'] = dfcov['session'].str.upper()

    data_df.set_index(["subject", "session"], inplace=True)

    # 6. covariates into the main dataframe with all variables
    data_df = data_df.merge(dfcov.loc[:, ['subject', 'session'] + covariates_list], how='left', on = ['subject', 'session'])

    data_df.reset_index(inplace=True)

    return data_df


def load_observed_stats(parameter, stat_type='f'):
    """
    Loads the observed statistics TSV for the given parameter and statistic type ('f' or 'chisq')."""

    observed_stats_file = SAVE_DIR / parameter / f"observed_{stat_type}_stats.tsv"
    observed_stats = pd.read_csv(observed_stats_file, sep='\t')
    if stat_type == 'f':
        observed_stats.dropna(subset=['F.scaling'], inplace=True)
        observed_stats.set_index('parcel', inplace=True)
    elif stat_type == 'chisq':
        observed_stats.dropna(subset=['Chisq', 'Df'], inplace=True)
        observed_stats.set_index('parcel', inplace=True)
    else:
        raise ValueError(f"Unknown stat_type: {stat_type}. Must be 'f' or 'chisq'.")
    return observed_stats


# Pass-through identity function to skip MNE's internal calculation
def identity_stat_fun(data):
    # print(f"Identity stat function called with data shape: {data.shape}")
    data = data[0,:]  # Extract the first element of the list and all columns
    # print(f"Returning data shape: {data.shape}")
    return data

# Wrapper to cleanly get TFCE scores out of MNE
def run_mne_tfce(stat_map, adj_matrix, threshold_tfce):
    fake_data = np.array(stat_map[np.newaxis, np.newaxis, :])  # Create a fake data array with shape (1, 1, n_parcels)
    #print(f"Running MNE TFCE with fake data shape: {fake_data[0].shape} and adjacency matrix shape: {adj_matrix.shape}")
    tfce_map, _, _, _ = mne.stats.spatio_temporal_cluster_1samp_test(
        fake_data, 
        threshold=threshold_tfce, 
        tail=1,
        adjacency=adj_matrix, 
        stat_fun=identity_stat_fun,
        n_permutations=1,
        verbose='WARNING' # Keep it quiet during loops
    )

    if tfce_map.ndim == 2 and tfce_map.shape[0] == 1:
        tfce_map = tfce_map[0, :]  # Extract the first element of the first two dimensions
    
    return tfce_map



def get_stat_data(hemi, freesurfer_dir, stat_df, tcolname, pcolname):
    import nibabel as nib
    # Read the annotation file for the specified hemisphere (fsaverage)
    aparc_file = op.join(freesurfer_dir, 'fsaverage', 'label', f'{hemi}.aparc_sub.annot')
    labels, ctab, names = nib.freesurfer.read_annot(aparc_file)
    names2=[i.decode() for i in names] #convert from binary
    if 'corpuscallosum' in names2: names2.remove('corpuscallosum')
    if 'unknown' in names2: names2.remove('unknown')

    roi_data = np.zeros(len(labels))

    stat_df = stat_df.set_index('parcel')  

    parcel_names = [f"{name}-{hemi}" for name in names2]
    stats = stat_df.loc[parcel_names, [tcolname, pcolname]]

    significant = stats[pcolname].le(0.05) & stats[pcolname].notna()
    values = stats[tcolname].where(significant, 0).to_numpy()

    roi_data[:len(values)] = values


    # for idx, name in enumerate(names2):
    #     roi_data[idx]=stat_df.loc[f'{name}-{hemi}', tcolname]
    #     if stat_df.loc[f'{name}-{hemi}', pcolname] > 0.05 or np.isnan(stat_df.loc[f'{name}-{hemi}', pcolname]):
    #         roi_data[idx] = 0

    vtx_data = roi_data[labels]
    vtx_data[labels == -1] = 0

    if np.all(vtx_data == 0):
        vtx_min = 0
    else:
        vtx_min = np.min(vtx_data[np.nonzero(vtx_data)])
    return vtx_data, vtx_min

def plot_clusters_on_brain(parameter, save_dir, freesurfer_dir, correction_type='tfce', allparams=True):
    """
    Plot the clusters on brain plots for a given parameter and effect.
    """
    import matplotlib.pyplot as plt
    from nilearn import plotting

    if allparams:
        allparams_str = "_allparams"
    else:
        allparams_str = ""

    corrected_observed_stats_file = save_dir / parameter / f"corrected_{correction_type}_f_stats{allparams_str}.tsv"
    stats_df = pd.read_csv(corrected_observed_stats_file, sep='\t')
    
    # Replace '_' with '-' in the parcel names to match the annotation files
    stats_df['parcel'] = stats_df['parcel'].str.replace('_l', '-l').str.replace('_r', '-r')  
    
    vtx_data_lh, _ = get_stat_data('lh', freesurfer_dir, stats_df, 'stat', 'Corrected_p')
    vtx_data_rh, _ = get_stat_data('rh', freesurfer_dir, stats_df, 'stat', 'Corrected_p')

    img1, img2, img3, img4 = add_vtx_data(vtx_data_lh, vtx_data_rh, freesurfer_dir)
    figname = save_dir / parameter / f"{parameter}_{correction_type}{allparams_str}.png"
    plot_and_save_figure(img1, img2, img3, img4, figname)


def add_vtx_data(vtx_data_lh, vtx_data_rh, freesurfer_dir):

    if np.all(vtx_data_lh == 0):
        vtx_min_lh = 0
        vtx_max_lh = 0
    else:
        vtx_min_lh = np.min(vtx_data_lh[np.nonzero(vtx_data_lh)])
        vtx_max_lh = np.max(vtx_data_lh [np.nonzero(vtx_data_lh)])

    if np.all(vtx_data_rh == 0):
        vtx_min_rh = 0
        vtx_max_rh = 0
    else:
        vtx_min_rh = np.min(vtx_data_rh[np.nonzero(vtx_data_rh)])
        vtx_max_rh = np.max(vtx_data_rh [np.nonzero(vtx_data_rh)])

    for hemi in ['lh', 'rh']:
        if hemi == 'lh':
            vtx_data = vtx_data_lh
            vtx_min = vtx_min_lh
            vtx_max = vtx_max_lh
        else:
            vtx_data = vtx_data_rh
            vtx_min = vtx_min_rh
            vtx_max = vtx_max_rh

        for view in ['lateral', 'medial']:
            brain = Brain('fsaverage', hemi, 'inflated', subjects_dir=freesurfer_dir, cortex='low_contrast', background='white', views=view)
            if vtx_min < 0 and vtx_max > 0:
                brain.add_data(vtx_data, colormap='coolwarm', alpha=1, fmid=0)
            elif vtx_min >= 0 and vtx_max > 0:
                brain.add_data(vtx_data, colormap='Reds', alpha=1, fmin=vtx_min)
            elif vtx_min < 0 and vtx_max <= 0:
                brain.add_data(vtx_data, colormap='Blues_r', alpha=1, fmax=vtx_max)
            
            img = brain.screenshot()
            brain.close()
            if hemi == 'lh' and view == 'lateral':
                img1 = img
            elif hemi == 'lh' and view == 'medial':
                img2 = img
            elif hemi == 'rh' and view == 'lateral':
                img3 = img
            elif hemi == 'rh' and view == 'medial':
                img4 = img
    
    return img1, img2, img3, img4


def plot_and_save_figure(img1, img2, img3, img4, figname):
    
    fig, ax = plt.subplots(2,2)
    ax[0][0].imshow(img1)
    tmp=ax[0][0].axis('off')
    ax[0][1].imshow(img2)
    tmp=ax[0][1].axis('off')
    ax[1][0].imshow(img3)
    tmp=ax[1][0].axis('off')
    ax[1][1].imshow(img4)
    tmp=ax[1][1].axis('off')
    plt.tight_layout()
    #plt.show()
    fig.savefig(figname, dpi=300,bbox_inches='tight')
    print(f'figname: %s' % figname)
    plt.close(fig)

def prepare_agefactors() -> pd.DataFrame:
    agefactors = get_agefactors_df(dirs.mysandboxdatadir).copy()
    agefactors["session"] = agefactors["session"].str.upper()
    return agefactors.sort_values(["subject", "session"]).set_index(
        ["subject", "session"]
    )

def get_parcel_adjacency(fsaverage_dir, parcel_order=None):
    """Build boundary adjacency, optionally ordered to match statistical data."""
    fsaverage_dir = Path(fsaverage_dir)
    matrices, parcel_names = [], []

    for hemi in ("lh", "rh"):
        ids, _, raw_names = read_annot(
            fsaverage_dir / "label" / f"{hemi}.aparc_sub.annot",
            orig_ids=False,
        )
        coordinates, faces = read_geometry(
            fsaverage_dir / "surf" / f"{hemi}.white"
        )
        if len(ids) != len(coordinates):
            raise ValueError(f"{hemi}: annotation and surface sizes differ")

        names = [name.decode() for name in raw_names]
        excluded = {"unknown", "corpuscallosum", "medialwall", "medial_wall"}
        keep = [
            i for i, name in enumerate(names)
            if name.lower() not in excluded and np.any(ids == i)
        ]

        # Convert annotation IDs into consecutive retained-parcel indices.
        mapping = np.full(len(names), -1, dtype=int)
        mapping[keep] = np.arange(len(keep))
        vertex_parcel = np.full(len(ids), -1, dtype=int)
        valid = ids >= 0
        vertex_parcel[valid] = mapping[ids[valid]]

        # Each triangle supplies three surface edges.
        edges = np.concatenate([
            faces[:, [0, 1]],
            faces[:, [1, 2]],
            faces[:, [2, 0]],
        ])
        pairs = vertex_parcel[edges]
        pairs = pairs[
            (pairs >= 0).all(axis=1)
            & (pairs[:, 0] != pairs[:, 1])
        ]

        adjacency = sparse.coo_matrix(
            (
                np.ones(len(pairs), dtype=bool),
                (pairs[:, 0], pairs[:, 1]),
            ),
            shape=(len(keep), len(keep)),
        ).tocsr()
        adjacency = adjacency.maximum(adjacency.T)

        matrices.append(adjacency)
        parcel_names.extend(f"{names[i]}-{hemi}" for i in keep)

    adjacency = sparse.block_diag(matrices, format="csr")

    # Reorder/subset both axes to match the parcels actually analysed.
    if parcel_order is not None:
        parcel_order = list(parcel_order)
        if len(set(parcel_order)) != len(parcel_order):
            raise ValueError("Duplicate parcel names in parcel_order")
        lookup = {name: i for i, name in enumerate(parcel_names)}
        missing = set(parcel_order) - set(lookup)
        if missing:
            raise ValueError(f"Parcels absent from annotation: {sorted(missing)}")
        indices = [lookup[name] for name in parcel_order]
        adjacency = adjacency[indices][:, indices]
        parcel_names = parcel_order

    return adjacency, parcel_names

def find_observed_chisq_clusters(parameter, parcel_adjacency, save_dir):
    """
    Compute the observed clusters for each effect of interest using the original data.
    """
    clusters_file = save_dir / parameter / "observed_chisq_clusters.npy"
    if clusters_file.exists() and not OVERWRITE:
        print(f"Observed clusters already computed and saved in {clusters_file}.")
        return

    observed_stats_file = save_dir / parameter / "observed_chisq_stats.tsv"
    observed_stats = pd.read_csv(observed_stats_file, sep='\t')
    observed_stats.replace('', np.nan, inplace=True)
    observed_stats.dropna(subset=['Chisq', 'P-val'], inplace=True)
    observed_stats.set_index('parcel', inplace=True)

    cluster_results = {}

    chisq_values = observed_stats['Chisq'].values
    p_values = observed_stats['P-val'].values

    clusters, cluster_stats = find_parcel_clusters(chisq_values, p_values, parcel_adjacency, threshold=0.05)  # Example threshold
    
    cluster_results = {
        'clusters': clusters,
        'cluster_stats': cluster_stats
    }

    # Save the observed clusters to a file    
    np.save(clusters_file, cluster_results)
    print(f"Observed clusters saved to {clusters_file}")


def find_observed_f_clusters(parameter, parcel_adjacency, save_dir):
    """
    Compute the observed clusters for each effect of interest using the original data.
    """
    clusters_file = save_dir / parameter / "observed_f_clusters.npy"
    if clusters_file.exists() and not OVERWRITE:
        print(f"Observed clusters already computed and saved in {clusters_file}.")
        return

    observed_stats_file = save_dir / parameter / "observed_f_stats.tsv"
    observed_stats = pd.read_csv(observed_stats_file, sep='\t')
    
    # Select only the rows corresponding to the F-test
    observed_stats = observed_stats[observed_stats['stat'] == 'Ftest']
    observed_stats.set_index('parcel', inplace=True)

    cluster_results = {}

    f_values = observed_stats['stat'].values
    p_values = observed_stats['p.value'].values

    clusters, cluster_stats = find_parcel_clusters(f_values, p_values, parcel_adjacency, threshold=0.05)  # Example threshold
    
    cluster_results = {
        'clusters': clusters,
        'cluster_stats': cluster_stats
    }

    # Save the observed clusters to a file    
    np.save(clusters_file, cluster_results)
    print(f"Observed clusters saved to {clusters_file}")


def find_parcel_clusters(stat_map, p_map, adjacency, threshold):
    """
    Find positive and negative sensor clusters separately.

    Parameters
    ----------
    stat_map : array, shape (n_parcels,)
        Test statistic at each sensor.

    adjacency : sparse matrix, shape (n_parcels, n_parcels)
        Parcel adjacency.

    threshold : float
        Cluster-forming statistic threshold. If threshold > 1, then it is assumed to be a t-statistic threshold. If threshold < 1, then it is assumed to be a p-value threshold.

    Returns
    -------
    clusters : list of arrays
        Parcel indices belonging to each cluster.

    cluster_stats : array
        Cluster-mass statistic for each cluster.
    """

    istval = np.abs(threshold) > 1

    clusters = []
    cluster_stats = []

    # Handle positive and negative clusters separately
    for sign in (1, -1):

        if istval:
            if sign == 1:
                mask = stat_map >= threshold
            else:
                mask = stat_map <= -threshold
        else:
            mask = (p_map < threshold) & (stat_map * sign > 0)

        parcel_idx = np.flatnonzero(mask)

        if len(parcel_idx) == 0:
            continue

        adj_sub = adjacency[parcel_idx][:, parcel_idx]

        n_components, labels = connected_components(
            adj_sub,
            directed=False
        )

        for component in range(n_components):

            cluster_idx = parcel_idx[
                labels == component
            ]

            clusters.append(cluster_idx)

            # Cluster mass
            cluster_stat = np.sum(
                stat_map[cluster_idx]
            )

            cluster_stats.append(cluster_stat)

    return clusters, np.asarray(cluster_stats)


def run_permutation_test(df, parameter, parcels, covariates, i_perm, permutation_scheme):
    """
    Run the permutation test for the specified parcels and number of permutations.
    """

    swap_flags, permutation_rank = permutation_scheme

    
    stats_this_perm = {
        stat: np.empty(len(parcels)) for stat in ['chisq', 'chisq_p', 'f', 'f_p']        
        }
    
    for idx, parcel in enumerate(parcels):

        df_perm = permute_target(
            df,
            target=parcel,
            swap_flags=swap_flags,
            permutation_rank=permutation_rank,
            subject_col="subject",
            session_col="session",
        )

        chisq_stats, f_stats = _fit_lme(
            df_perm,
            parcel,
            covariates,
        )

        # Set all '' values to NaN in the Chisq and P-val columns
        chisq_stats.replace('', np.nan, inplace=True)
        chisq_stats.dropna(subset=['Chisq', 'P-val'], inplace=True)

        chisq = chisq_stats['Chisq'].values[0]
        chisq_pval = chisq_stats['P-val'].values[0]

        f = f_stats.loc['Ftest', 'stat']
        f_pval = f_stats.loc['Ftest', 'p.value']
        
        stats_this_perm['chisq'][idx] = chisq
        stats_this_perm['chisq_p'][idx] = chisq_pval
        stats_this_perm['f'][idx] = f
        stats_this_perm['f_p'][idx] = f_pval

    # Save the maximum statistics for this permutation to a file
    perm_file = SAVE_DIR / parameter / "permutations" / f"perm_{i_perm:05d}.npy"
    perm_file.parent.mkdir(parents=True, exist_ok=True)
    np.save(perm_file, stats_this_perm)
    # print(stats_this_perm)

def find_missing_permutations(parameter):
    """
    Identify permutations that have not completed yet (no statistics saved).
    """
    permutations_dir = SAVE_DIR / parameter / "permutations"
    if not permutations_dir.exists():
        return list(set(range(N_PERM)))  # If the directory doesn't exist, all permutations are missing.
    else:
        existing_permutations = {
            int(file.stem.split('_')[-1])  # Extract the permutation number from the filename
            for file in permutations_dir.glob("perm_*.npy")
        }

    all_permutations = set(range(N_PERM))
    missing_permutations = all_permutations - existing_permutations

    return list(missing_permutations)


def load_or_make_permutation_scheme(df, subject_col="subject"):
    """
    Load a previously saved permutation scheme or create a new one if it doesn't exist.
    """
    scheme_file = SAVE_DIR / "permutation_scheme.npy"

    if scheme_file.exists():
        data = np.load(scheme_file, allow_pickle=True)
        permutation_scheme = data.item()  # Load the dictionary from the .npy file
    else:
        permutation_scheme = {}

        subjects = tuple(df[subject_col].unique())
        seen = {}

        for p in range(N_PERM):
            swap_flags, permutation_rank = make_permutation_scheme(
                df, subject_col=subject_col, rng=RNG
            )

            # Fixed subject order makes this independent of dictionary order.
            signature = (
                tuple(swap_flags[s] for s in subjects),
                tuple(permutation_rank[s] for s in subjects),
            )

            if signature in seen:
                raise ValueError(
                    f"Permutation schemes for {seen[signature]} and {p} "
                    "are identical."
                )

            seen[signature] = p
            permutation_scheme[p] = (swap_flags, permutation_rank)

        np.save(scheme_file, permutation_scheme)

    return permutation_scheme


def run_chunk(data, parameter, parcels, covariates, permutations, scheme):
    """Run permutations sequentially, keeping successes if another fit fails."""
    import traceback
    from submitit.core.utils import UncompletedJobError

    failed = []
    for p in permutations:
        try:
            # permute_target and _fit_lme copy their data before modifying it.
            run_permutation_test(data, parameter, parcels, covariates, p, scheme[p])
        except UncompletedJobError:
            # Do not swallow Submitit's timeout/preemption handling.
            raise
        except Exception as exc:
            traceback.print_exc()
            failed.append((p, repr(exc)))
    if failed:
        raise RuntimeError(
            f"{parameter}: {len(failed)} of {len(permutations)} permutations "
            f"failed; first failures: {failed[:5]}"
        )


def cluster_job_limits(mem_gb, secs_per_perm):
    """Return the worker cap and permutations/job allowed by the walltime estimate.

    The 168-hour limit applies to each job, not the entire analysis. Account for
    both runtime headroom and startup time before choosing a chunk size.
    """
    import math

    positive_settings = {
        'mem_gb': mem_gb,
        'secs_per_perm': secs_per_perm,
        'CLUSTER_TOTAL_MEM_GB': CLUSTER_TOTAL_MEM_GB,
        'CLUSTER_MAX_TIMEOUT_HOURS': CLUSTER_MAX_TIMEOUT_HOURS,
    }
    for name, value in positive_settings.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive.")
    for limit in (CLUSTER_MAX_ACTIVE_JOBS, CLUSTER_MAX_QUEUED_JOBS):
        if not isinstance(limit, int) or limit < 1:
            raise ValueError("Active and queued job limits must be positive integers.")
    if (not math.isfinite(CLUSTER_TIMEOUT_SAFETY_FACTOR)
            or CLUSTER_TIMEOUT_SAFETY_FACTOR < 1):
        raise ValueError("The timeout safety factor must be finite and at least 1.")
    if (not math.isfinite(CLUSTER_TIMEOUT_OVERHEAD_MIN)
            or CLUSTER_TIMEOUT_OVERHEAD_MIN < 0):
        raise ValueError("The timeout overhead must be finite and nonnegative.")

    max_workers = min(
        math.floor(CLUSTER_TOTAL_MEM_GB / mem_gb),
        CLUSTER_MAX_ACTIVE_JOBS,
        CLUSTER_MAX_QUEUED_JOBS,
    )
    if max_workers < 1:
        raise ValueError("One job requests more than the total allowed memory.")
    available_minutes = (
        math.floor(CLUSTER_MAX_TIMEOUT_HOURS * 60) - CLUSTER_TIMEOUT_OVERHEAD_MIN
    )
    max_per_chunk = math.floor(
        available_minutes * 60 / (secs_per_perm * CLUSTER_TIMEOUT_SAFETY_FACTOR)
    )
    if max_per_chunk < 1:
        raise ValueError("One permutation's estimated timeout exceeds the walltime limit.")
    return max_workers, max_per_chunk


def send_to_cluster(data: pd.DataFrame, parameter, parcels, covariates, missing,
                    permutation_scheme: dict[int, tuple[dict, dict]],
                    mem_gb: float = CLUSTER_MEM_GB_PER_JOB,
                    secs_per_perm: float = CLUSTER_SECS_PER_PERM):
    """Submit one array whose chunks fit the memory, job-count, and time limits."""
    import math
    import submitit

    missing = sorted(missing)
    if not missing:
        return []
    max_parallel_jobs, max_per_chunk = cluster_job_limits(mem_gb, secs_per_perm)
    n_workers = min(max_parallel_jobs, len(missing))
    chunks = [missing[i::n_workers] for i in range(n_workers)]
    longest_chunk = max(map(len, chunks))
    if longest_chunk > max_per_chunk:
        raise ValueError("Too many permutations for one array; split into sequential arrays.")
    timeout_min = math.ceil(
        longest_chunk * secs_per_perm / 60 * CLUSTER_TIMEOUT_SAFETY_FACTOR
        + CLUSTER_TIMEOUT_OVERHEAD_MIN
    )
    if timeout_min > math.floor(CLUSTER_MAX_TIMEOUT_HOURS * 60):
        raise ValueError("Estimated chunk timeout exceeds the walltime limit.")

    JOBS_DIR = SAVE_DIR / "slurm_jobs" / parameter
    JOBS_DIR.mkdir(parents=True, exist_ok=True)

    # executor is the submission interface (logs are dumped in the folder)
    executor = submitit.AutoExecutor(folder=JOBS_DIR)

    # Set your Slurm parameters
    executor.update_parameters(
        timeout_min=timeout_min,
        cpus_per_task=1,
        mem_gb=mem_gb,
        slurm_job_name=f"perm_{parameter}_{missing[0]}-{missing[-1]}",
        slurm_array_parallelism=n_workers,
    )

    jobs = []
    with executor.batch():
        for chunk in chunks:
            jobs.append(
                # Submit the function to the cluster
                executor.submit(
                    run_chunk,
                    data,
                    parameter,
                    parcels,
                    covariates,
                    chunk,
                    {p: permutation_scheme[p] for p in chunk},
                )
            )

    print(
        f"Submitted {len(jobs)} chunks for {parameter}, covering {len(missing)} "
        f"permutations; maximum concurrency: {n_workers}; "
        f"memory: {mem_gb:g} GB/job ({n_workers * mem_gb:g} GB total); "
        f"timeout: {timeout_min} minutes per chunk."
    )
    return jobs


def count_complete_subjects(df, parcels, covariates):
    """Count model-ready P2/P5 subject pairs separately for each parcel."""
    counts = {}
    for parcel in parcels:
        columns = ['subject', 'session', 'A0', 'dA', parcel] + covariates
        complete_rows = df[columns].dropna()
        complete_rows = complete_rows[complete_rows['session'].isin(['P2', 'P5'])]
        grouped = complete_rows.groupby('subject')['session']
        # Require exactly two observations in two distinct sessions.
        counts[parcel] = int(((grouped.size() == 2) & (grouped.nunique() == 2)).sum())
    return pd.Series(counts, dtype=int)


def run_observed_stats(df, parameter, parcels, covariates):
    """
    Compute the observed statistics for each parameter using the original data.
    """
    # Protect direct callers as well as the preflight check in main().
    counts = count_complete_subjects(df, parcels, covariates)
    if not (counts >= MIN_SUBJECTS).any():
        print(f"Skipping {parameter}: no parcel has {MIN_SUBJECTS} complete subjects.")
        return

    save_param_dir = SAVE_DIR / parameter
    save_param_dir.mkdir(parents=True, exist_ok=True)

    observed_chisq_file = save_param_dir / "observed_chisq_stats.tsv"
    observed_f_file = save_param_dir / "observed_f_stats.tsv"

    if observed_chisq_file.exists() and observed_f_file.exists() and not OVERWRITE:
        print(f"Observed statistics already computed and saved in {observed_chisq_file} and {observed_f_file}.")
        return
    
    # Compute the original statistics (LME) for each variable of interest (column)
    chisq_list = []
    f_list = []
    for parcel in parcels:
        param_df = df[['subject', 'session', 'A0', 'dA', parcel] + covariates].copy().dropna()
        complete_subjects = get_complete_subjects(param_df, parcel, subject_col="subject", n_sessions=2)

        param_df = param_df[param_df['subject'].isin(complete_subjects)]

        n_subjects = param_df['subject'].nunique()
        n_observations = len(param_df)

        print(f"Computing observed statistics for {parcel}...")
        chisq_stats, f_stats = lme_age(param_df, parcel, covariates)

        chisq_stats.insert(0, 'n_subjects', n_subjects)
        chisq_stats.insert(1, 'n_observations', n_observations)
        f_stats.insert(0, 'n_subjects', n_subjects)
        f_stats.insert(1, 'n_observations', n_observations)

        chisq_list.append(chisq_stats)
        f_list.append(f_stats)

    chisq_results = pd.concat(chisq_list, ignore_index=True)
    f_results = pd.concat(f_list, ignore_index=True)
    chisq_results.to_csv(observed_chisq_file, sep='\t', index=False)
    f_results.to_csv(observed_f_file, sep='\t', index=False)
    print(f"Observed statistics saved to {observed_chisq_file} and {observed_f_file}.")





def get_parcels_names(df):
    # Get the list of channel names from the dataframe columns, excluding 'subject', 'session', 'A0', and 'dA'
    parcels = [col for col in df.columns if col not in ['subject', 'session']]
    return parcels


def find_goodvars(df):
    vars = [col for col in df.columns if col not in ['subject', 'session', 'A0', 'dA']]
    goodvars = []
    for var in vars:
        # Count the number of subjects with non-missing values in both sessions
        df_session = df[['subject', 'session', var]].dropna()
        counts = df_session.groupby('subject').size()
        nsubs = (counts == 2).sum()
        if nsubs >= MIN_SUBJECTS:
            goodvars.append(var)

    df = df[['subject', 'session', 'A0', 'dA'] + goodvars]
    return df, goodvars

def _fit_lme(
    data: pd.DataFrame,
    parameter: str,
    covariates: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Fit one pymer4 model and return coefficient and ANOVA tables."""

    model_columns = ["subject", parameter, "A0", "dA"]
    if covariates is not None:
        model_columns.extend(covariates)

    model_data = data[model_columns].copy()

    # Lmer = _load_lmer()
    fixed_effects_red = "sex"
    fixed_effects_full = "A0 * dA * sex"  # Include the interaction term between Age0, deltaAge, and sex

    # Center the Age0 and deltaAge variables to improve model convergence
    model_data['A0'] = model_data['A0'] - model_data['A0'].mean(skipna=True) # Center the Age0 variable
    model_data['dA'] = model_data['dA'] - model_data['dA'].mean(skipna=True) # Center the deltaAge variable

    model_full = Lmer(f"{parameter} ~ {fixed_effects_full} + (1|subject)", data=model_data)
    model_red = Lmer(f"{parameter} ~ {fixed_effects_red} + (1|subject)", data=model_data)

    custom_factors = {
        'sex': {'Female': -1, 'Male': 1},
    }

    try:
        model_full.fit(REML=False, summarize=False, verbose=False, factors=custom_factors)
        model_red.fit(REML=False, summarize=False, verbose=False, factors=custom_factors)
    except TypeError:
        model_full.fit(REML=False, summarize=False, factors=custom_factors)
        model_red.fit(REML=False, summarize=False, factors=custom_factors)

    # Compare the two models via Likelihood-Ratio Test (LRT)
    chisq_stats = lrt([model_red, model_full], refit=False)

    compare_f = robjects.r("""
        function(full, reduced) {
            result <- pbkrtest::KRmodcomp(full, reduced)
            as.data.frame(result$test)
        }
    """)

    f_stats = R2pandas(
        compare_f(model_full.model_obj, model_red.model_obj)
    )

    return chisq_stats, f_stats

def lme_age(
    df: pd.DataFrame,
    parcel: str,
    covariates: list[str] | None = None,
) -> pd.DataFrame:
    """Fit the observed age LME and append Cohen's f2 for target effects."""

    print(f"Fitting observed model for {parcel!r}...")

    chisq_stats, f_stats = _fit_lme(
        df, parcel, covariates
    )

    # Add the name of the parcel to the results for clarity
    chisq_stats.insert(0, 'parcel', parcel)
    f_stats.insert(0, 'parcel', parcel)

    return chisq_stats, f_stats


def make_permutation_scheme(df, subject_col="subject", rng=None):
    """
    Generate ONE common randomisation scheme to be reused across
    all target variables in a permutation iteration.

    Returns
    -------
    swap_flags : dict
        Whether each subject's two sessions should be swapped.

    permutation_rank : dict
        A random rank for every subject. For each target variable,
        subjects with missing data are removed and the remaining
        subjects are ordered according to these same ranks.
    """

    if rng is None:
        rng = np.random.default_rng()

    subjects = np.asarray(df[subject_col].unique())

    # Randomly swap sessions for ~50% of subjects.
    swap_flags = {
        subject: bool(flag)
        for subject, flag in zip(
            subjects,
            rng.integers(0, 2, size=len(subjects))
        )
    }

    # Generate a common random ordering of all subjects.
    shuffled_subjects = rng.permutation(subjects)

    permutation_rank = {
        subject: rank
        for rank, subject in enumerate(shuffled_subjects)
    }

    return (swap_flags, permutation_rank)


def get_complete_subjects(
    df,
    target,
    subject_col="subject",
    n_sessions=2,
):
    """
    Return subjects having exactly n_sessions rows and no missing
    target values in those rows.
    """

    grouped = df.groupby(subject_col)[target]

    complete = grouped.apply(
        lambda x: len(x) == n_sessions and x.notna().all()
    )

    return complete.index[complete].to_numpy()


def permute_target(
    df,
    target,
    swap_flags,
    permutation_rank,
    subject_col="subject",
    session_col="session",
):
    """
    Permute one target variable while preserving two-session
    subject blocks.

    The session column is used only to identify the temporal order
    of the two observations. It does not need to be part of the LME.
    """

    complete_subjects = get_complete_subjects(
        df,
        target,
        subject_col=subject_col,
        n_sessions=2,
    )

    out = df[df[subject_col].isin(complete_subjects)].copy()

    recipients = sorted(complete_subjects)

    donors = sorted(
        complete_subjects,
        key=lambda s: permutation_rank[s],
    )

    donor_map = dict(zip(recipients, donors))

    permuted_values = {}

    for recipient, donor in donor_map.items():

        donor_rows = (
            df.loc[df[subject_col] == donor]
            .sort_values(session_col)
        )

        values = donor_rows[target].to_numpy(copy=True)

        if len(values) != 2:
            raise ValueError(
                f"Subject {donor} does not have exactly two sessions."
            )

        if swap_flags[donor]:
            values = values[::-1]

        permuted_values[recipient] = values

    for recipient in recipients:

        idx = (
            out.loc[out[subject_col] == recipient]
            .sort_values(session_col)
            .index
        )

        out.loc[idx, target] = permuted_values[recipient]

    return out


# ------------------------------------------------------------------------------
if __name__ == "__main__":
    main()
