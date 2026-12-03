"""Residualised sex-interaction LME for empty-room spectral parameters.

Load sex from meglong_covariates.tsv and fit A0 * dA + sex plus the three
sex interactions residualised off that baseline by unweighted OLS. Match
new_lme_sexint_perm_topoavg_resid.py: complete two-session samples, centred
ages, contr.poly(2) sex coding, REML and Type III ANOVA without re-orthogonalising.
Prepare each parameter's predictor projection once and keep it fixed during
raw-outcome block permutations. Save centred inputs and projection metadata.
Residualisation changes predictors, not responses. It preserves the full model
column space, while changing the meaning of baseline coefficients. Inherited
block permutations do not preserve other nonzero effects; coefficient-specific
inference under those alternatives requires separate validation.

Keep inherited input files and max-|T| correction families; write separate
_resid outputs. Cached fits require identical input/model signatures.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from pymer4.models import Lmer
import sys
import json
import hashlib

CODE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CODE_DIR))

import maipy.mcgdirs as dirs
DATA_DIR = Path(dirs.mysandboxdatadir)

STATS_DIR = DATA_DIR / "BIDS_long_p5_rest_arm1" / "derivatives" / "aperiodic_filt0.1-145Hz_fs300Hz" / "stats"

PROC = 'filt'

#ICSELECTION = 'ecg04eog08' # set to 'ecg04eog08' for clean data, 'eog08' for data with only EOG removed, 'allbutecg04' for data with only ECG components in, all brain and EOG data removed.

DOINTERPOLATION = True # whether to use the interpolated data (True) or the original data (False)
SINTERP = '' if DOINTERPOLATION else '_nointerp'

IGNORENOISEPEAK = False # whether to ignore the noise peaks in the data (True) or not (False)
SIGNORENOISEPEAKS = '_nonoisepeaks' if IGNORENOISEPEAK else ''


#KNEE=False # whether to fit the aperiodic component with a knee (instead of a simple power law, or fixed mode).
#WITHKNEE = 'knee' if KNEE else ''
# aperiodic_mode = 'knee' if KNEE else 'fixed'

FITTING_PARAM = 'finley' # 'schmidt' # 'oursv2' #'oursv1' #

# ---- Define the version of bands division to use ----
BANDSDIV = '2betas' # '2betas' or '3betas'

N_PERM = 10000 # number of randomisations to perform for the permutation test

LOAD_FOLDER = (
    f'lme_maxT_{FITTING_PARAM}_{BANDSDIV}'
    f'{SINTERP}{SIGNORENOISEPEAKS}_'
    f'{PROC}_emptyroom_{N_PERM}rand'
)

LOAD_DIR = STATS_DIR / LOAD_FOLDER
SAVE_DIR = STATS_DIR / 'new' / (LOAD_FOLDER + '_resid')

#PROC = 'filt' + ICSELECTION #'sss' #'clean'

# Datafile with all variables means across channels (direct input for LME)
DATA_FILENAME = (
    f'aperiodic_stier_{PROC}_emptyroom_{FITTING_PARAM}_'
    f'{BANDSDIV}{SINTERP}{SIGNORENOISEPEAKS}_allvars_means.tsv'
)

DATA_FILE = SAVE_DIR / DATA_FILENAME

OVERWRITE = False # whether to overwrite existing files (True) or not (False)

RNG_SEED = 12345
RNG = np.random.default_rng(RNG_SEED)
COVARIATES_FILE = DATA_DIR / 'meglong_covariates.tsv'
COVARIATES = ['sex']
MIN_SUBJECTS = 70
SEX_CONTRASTS = {'Female': -1 / np.sqrt(2), 'Male': 1 / np.sqrt(2)}
RESIDUAL_NAMES = ['SexByA0_r', 'SexBydA_r', 'SexByA0dA_r']
BASELINE_NAMES = ['(Intercept)', 'A0', 'dA', 'sex1', 'A0:dA']
FIXED_EFFECTS = 'A0 * dA + sex + ' + ' + '.join(RESIDUAL_NAMES)

RUN_LOCAL = False # whether to run the permutation test locally (True) or send it to the cluster (False)
RUN_PERMUTATIONS = True # whether to run the permutation test (True) or not (False)

# Submit sequential arrays within the configured per-user memory and job limits.
# Initial memory request; confirm peak RSS on representative full chunks.
# Permutations run sequentially, so chunk length does not multiply fit memory.
CLUSTER_MEM_GB_PER_JOB = 3
CLUSTER_TOTAL_MEM_GB = 840
CLUSTER_MAX_ACTIVE_JOBS = 128
CLUSTER_MAX_QUEUED_JOBS = 128
CLUSTER_MAX_TIMEOUT_HOURS = 168
CLUSTER_SECS_PER_PERM = 600  # Seconds per full permutation (all targets); calibrate on cluster.
CLUSTER_TIMEOUT_SAFETY_FACTOR = 1.5
CLUSTER_TIMEOUT_OVERHEAD_MIN = 10


EFFECTS_OF_INTEREST = ['A0', 'dA', 'A0:dA', 'sex1'] + RESIDUAL_NAMES

def main():
    SAVE_DIR.mkdir(parents=True, exist_ok=True)

    # 0. Check if the datafile exists, and if not, copy it from the previous analysis folder.
    if not DATA_FILE.exists():
        input_candidates = [STATS_DIR / 'new' / LOAD_FOLDER / DATA_FILENAME,
                            LOAD_DIR / DATA_FILENAME]
        load_file = next((p for p in input_candidates if p.exists()), None)
        if load_file is None:
            raise FileNotFoundError(f'Input data missing: {input_candidates}')
        from shutil import copyfile
        copyfile(load_file, DATA_FILE)

    # 1. Load the data (subject, session, A0, dA, + all parameters)
    data_df = add_covariates(load_data(DATA_FILE))

    # 2. Then, limit the data to the parameters of interest that contain a minimum number of complete subjects (i.e., 70).
    data_df, parameters = find_goodvars(data_df)

    # 3. Compute the observed statistics for each parameter using the original data.
    run_observed_stats(data_df, parameters)

    if RUN_PERMUTATIONS:
        # 4. Find missing permutations
        missing = find_missing_permutations()
        print(f"Missing permutations: {missing}")
        print(f"Number of missing permutations: {len(missing)}")

        if OVERWRITE:
            print("Overwriting existing permutations.")
            missing = list(range(N_PERM))

        if len(missing) > 0:
            # 5. Generate or load the common randomisation scheme to be reused across all target variables in each permutation iteration, for all permutations. This scheme will be saved once, then only loaded.
            subjects = sorted(set().union(*(set(data['subject']) for data in data_df.values())), key=str)
            permutation_scheme = load_or_make_permutation_scheme(
                pd.DataFrame({'subject': subjects}), subject_col='subject')

            # 6. For each missing permutation, get the corresponding permutation scheme and run the permutation test for all parameters, either in parallel on the cluster or locally, depending on the RUN_LOCAL flag.
            if RUN_LOCAL:
                for p in sorted(missing):
                    run_permutation_test(data_df, parameters, p, permutation_scheme[p])
            else:
                missing = sorted(missing)
                max_workers, max_per_chunk = cluster_job_limits(
                    CLUSTER_MEM_GB_PER_JOB, CLUSTER_SECS_PER_PERM
                )
                # Finish each array before submitting the next array/parameter.
                array_capacity = max_workers * max_per_chunk
                for start in range(0, len(missing), array_capacity):
                    jobs = send_to_cluster(
                        data_df, parameters, missing[start:start + array_capacity], permutation_scheme,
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
                            f"all_parameters: {len(errors)} of {len(jobs)} chunks failed; "
                            f"first failures: {errors[:5]}"
                        )


        # Recheck completed outputs before correction.
        missing = find_missing_permutations()
        if missing:
            raise RuntimeError(f"all_parameters: {len(missing)} permutations remain incomplete.")
        if not missing:
            print("All permutations have been completed.")

            # 7. For each effect, build the null distribution and compute the corrected p-values based on the maximum statistics across all parameters in each permutation iteration.

            corrected_stats_file = SAVE_DIR / "corrected_stats.tsv"
            if corrected_stats_file.exists() and not OVERWRITE:
                print(f"Corrected statistics already computed and saved in {corrected_stats_file}.")
                return

            # Load observed statistics
            observed_stats_file = SAVE_DIR / "observed_stats.tsv"
            observed_stats = pd.read_csv(observed_stats_file, sep='\t').set_index(['Variable', 'Effect'])
            parameters = observed_stats.index.get_level_values('Variable').unique()

            observed_stats['Corrected_p'] = np.nan
            observed_stats['Corrected_sig'] = ''
            observed_stats['Corrected_p_megtype'] = np.nan
            observed_stats['Corrected_sig_megtype'] = ''

            max_absT_stats = {
                effect: np.empty(N_PERM)
                for effect in EFFECTS_OF_INTEREST
            }

            max_absT_stats_mag = {
                effect: np.empty(N_PERM)
                for effect in EFFECTS_OF_INTEREST
            }

            max_absT_stats_grad = {
                effect: np.empty(N_PERM)
                for effect in EFFECTS_OF_INTEREST
            }

            for effect in EFFECTS_OF_INTEREST:
                for p in range(N_PERM):
                    perm_file = SAVE_DIR / "permutations" / f"perm_{p:05d}.npy"
                    if perm_file.exists():
                        stats_this_perm = np.load(perm_file, allow_pickle=True).item()
                        max_absT_stats[effect][p] = max(abs(stats_this_perm[effect]['max_t']), abs(stats_this_perm[effect]['min_t']))
                        max_absT_stats_mag[effect][p] = max(abs(stats_this_perm[effect]['max_t_mag']), abs(stats_this_perm[effect]['min_t_mag']))
                        max_absT_stats_grad[effect][p] = max(abs(stats_this_perm[effect]['max_t_grad']), abs(stats_this_perm[effect]['min_t_grad']))
                    else:
                        raise FileNotFoundError(f"Permutation file {perm_file} does not exist.")


            # Compute corrected p-values based on the maximum statistics across all parameters in each permutation iteration.
            for effect in EFFECTS_OF_INTEREST:
                # print number of NaN values in the max_absT_stats arrays
                print(f"Effect: {effect}, NaN values in max_absT_stats: {np.isnan(max_absT_stats[effect]).sum()}")

                # remove NaN values from the max_absT_stats arrays
                max_absT_stats[effect] = max_absT_stats[effect][~np.isnan(max_absT_stats[effect])]
                max_absT_stats_mag[effect] = max_absT_stats_mag[effect][~np.isnan(max_absT_stats_mag[effect])]
                max_absT_stats_grad[effect] = max_absT_stats_grad[effect][~np.isnan(max_absT_stats_grad[effect])]


                for parameter in parameters:
                    t_obs = observed_stats.loc[(parameter, effect), 'T-stat']
                    p_corrected = (np.sum(max_absT_stats[effect] >= abs(t_obs)) + 1) / (N_PERM + 1)
                    observed_stats.loc[(parameter, effect), 'Corrected_p'] = p_corrected
                    observed_stats.loc[(parameter, effect), 'Corrected_sig'] = '***' if p_corrected < 0.001 else ('**' if p_corrected < 0.01 else ('*' if p_corrected < 0.05 else ''))

                    # For mag and grad separately
                    if '_mag' in parameter:
                        p_corrected_mag = (np.sum(max_absT_stats_mag[effect] >= abs(t_obs)) + 1) / (N_PERM + 1)
                        observed_stats.loc[(parameter, effect), 'Corrected_p_megtype'] = p_corrected_mag
                        observed_stats.loc[(parameter, effect), 'Corrected_sig_megtype'] = '***' if p_corrected_mag < 0.001 else ('**' if p_corrected_mag < 0.01 else ('*' if p_corrected_mag < 0.05 else ''))
                    elif '_grad' in parameter:
                        p_corrected_grad = (np.sum(max_absT_stats_grad[effect] >= abs(t_obs)) + 1) / (N_PERM + 1)
                        observed_stats.loc[(parameter, effect), 'Corrected_p_megtype'] = p_corrected_grad
                        observed_stats.loc[(parameter, effect), 'Corrected_sig_megtype'] = '***' if p_corrected_grad < 0.001 else ('**' if p_corrected_grad < 0.01 else ('*' if p_corrected_grad < 0.05 else ''))


            # Save the observed statistics with corrected p-values
            observed_stats.to_csv(corrected_stats_file, sep='\t')

    # 7. Repeat steps 4-6 for a specified number of permutations.
    print("Permutation testing completed.")

# ------------------------------------------------------------------------------
def run_permutation_test(df, parameters, i_perm, permutation_scheme):
    """
    Run the permutation test for the specified parameters and number of permutations.
    """


    swap_flags, permutation_rank = permutation_scheme

    stats_this_perm = {
        effect: {
            'max_t': -np.inf,
            'min_t': np.inf,
            'max_t_mag': -np.inf,
            'min_t_mag': np.inf,
            'max_t_grad': -np.inf,
            'min_t_grad': np.inf,
        }
        for effect in EFFECTS_OF_INTEREST
    }

    for parameter in parameters:

        df_perm = permute_target(
            df[parameter],
            target=parameter,
            swap_flags=swap_flags,
            permutation_rank=permutation_rank,
            subject_col="subject",
            session_col="session",
        )

        # ---------------------------------------
        # Replace this section with your pymer4
        # fitting function.
        # ---------------------------------------

        coefs, _ = _fit_lme(
            df_perm,
            parameter,
            EFFECTS_OF_INTEREST,
            covariates=COVARIATES,
            compute_anova=False,
        )

        megtype = parameter.rsplit('_', 1)[1]

        for effect in EFFECTS_OF_INTEREST:
            t = float(coefs.loc[effect, "T-stat"])
            if not np.isfinite(t):
                raise ValueError(f'{parameter}, permutation {i_perm}: nonfinite {effect} T-statistic.')
            stats_this_perm[effect]['max_t'] = max(stats_this_perm[effect]['max_t'], t)
            stats_this_perm[effect]['min_t'] = min(stats_this_perm[effect]['min_t'], t)

            # Within this parameter's sensor type
            max_key = f'max_t_{megtype}'
            min_key = f'min_t_{megtype}'

            stats_this_perm[effect][max_key] = max(stats_this_perm[effect][max_key], t)
            stats_this_perm[effect][min_key] = min(stats_this_perm[effect][min_key], t)

    # Save the maximum statistics for this permutation to a file
    perm_file = SAVE_DIR / "permutations" / f"perm_{i_perm:05d}.npy"
    perm_file.parent.mkdir(parents=True, exist_ok=True)
    np.save(perm_file, stats_this_perm)
    print(stats_this_perm)

def find_missing_permutations():
    """
    Identify permutations that have not completed yet (no statistics saved).
    """
    permutations_dir = SAVE_DIR / "permutations"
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

    if scheme_file.exists() and not OVERWRITE:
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

    subjects = set(df[subject_col])
    if set(permutation_scheme) != set(range(N_PERM)):
        raise ValueError('Saved permutation count differs; use a new SAVE_DIR or OVERWRITE=True.')
    for swaps, ranks in permutation_scheme.values():
        if (set(swaps) != subjects or set(ranks) != subjects
                or sorted(ranks.values()) != list(range(len(subjects)))):
            raise ValueError('Saved permutation subjects/ranks differ; use a new SAVE_DIR.')
    return permutation_scheme


def run_chunk(data, parameters, permutations, scheme):
    """Run permutations sequentially, keeping successes if another fit fails."""
    import traceback
    from submitit.core.utils import UncompletedJobError

    failed = []
    for p in permutations:
        try:
            # permute_target and _fit_lme copy their data before modifying it.
            run_permutation_test(data, parameters, p, scheme[p])
        except UncompletedJobError:
            # Do not swallow Submitit's timeout/preemption handling.
            raise
        except Exception as exc:
            traceback.print_exc()
            failed.append((p, repr(exc)))
    if failed:
        raise RuntimeError(
            f"all_parameters: {len(failed)} of {len(permutations)} permutations "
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


def send_to_cluster(data, parameters, missing,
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

    JOBS_DIR = SAVE_DIR / "slurm_jobs"
    JOBS_DIR.mkdir(parents=True, exist_ok=True)

    # executor is the submission interface (logs are dumped in the folder)
    executor = submitit.AutoExecutor(folder=JOBS_DIR)

    # Set your Slurm parameters
    executor.update_parameters(
        timeout_min=timeout_min,
        cpus_per_task=1,
        mem_gb=mem_gb,
        slurm_job_name=f"perm_all_parameters_{missing[0]}-{missing[-1]}",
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
                    parameters,
                    chunk,
                    {p: permutation_scheme[p] for p in chunk},
                )
            )

    print(
        f"Submitted {len(jobs)} chunks for all_parameters, covering {len(missing)} "
        f"permutations; maximum concurrency: {n_workers}; "
        f"memory: {mem_gb:g} GB/job ({n_workers * mem_gb:g} GB total); "
        f"timeout: {timeout_min} minutes per chunk."
    )
    return jobs


def run_observed_stats(model_inputs, parameters):
    """Fit observed models to the exact prepared inputs used in permutations."""
    observed_results_file = SAVE_DIR / 'observed_stats.tsv'
    if observed_results_file.exists() and not OVERWRITE:
        print(f'Observed statistics already saved in {observed_results_file}.')
        return
    results_list = []
    anova_list = []
    for parameter in parameters:
        data = model_inputs[parameter]
        validate_model_input(data)
        coefs, anova = _fit_lme(data, parameter, EFFECTS_OF_INTEREST, COVARIATES)
        coefs['cohens_f2'] = np.nan
        for effect in EFFECTS_OF_INTEREST:
            coefs.loc[effect, 'cohens_f2'] = compute_f2(anova, effect.replace('sex1', 'sex'))
        for table in (coefs, anova):
            table['n_subjects'] = data['subject'].nunique()
            table['n_observations'] = len(data)
        results_list.append(coefs)
        anova_list.append(anova)
    pd.concat(results_list, keys=parameters, names=['Variable', 'Effect']).to_csv(
        observed_results_file, sep='\t')
    pd.concat(anova_list, keys=parameters, names=['Variable', 'Effect']).to_csv(
        SAVE_DIR / 'observed_anova.tsv', sep='\t')
def load_data(datafile):
    df = pd.read_csv(datafile, sep='\t', index_col=0)
    if df.index.name == 'subject_phase':
        df.reset_index(inplace=True)
    if 'phase' in df.columns:
        df.rename(columns={'phase': 'session'}, inplace=True)
    if not 'session' in df.columns:
        df['subject'] = df['subject_phase'].str.split('_').str[0]
        df['session'] = df['subject_phase'].str.split('_').str[1]
        df.drop(columns=['subject_phase'], inplace=True)
    if 'Age0' in df.columns and 'deltaAge' in df.columns:
        df.rename(columns={'Age0': 'A0', 'deltaAge': 'dA'}, inplace=True)
    return df


def prepare_model_input(average_df, parameter):
    """Return the complete two-session, centred dataframe actually used in fits."""
    columns = ['subject', 'session', 'A0', 'dA'] + COVARIATES + [parameter]
    data = average_df[columns].copy()
    for column in ('A0', 'dA', parameter):
        data[column] = pd.to_numeric(data[column], errors='raise')
    data.replace([np.inf, -np.inf], np.nan, inplace=True)
    data.dropna(subset=columns, inplace=True)
    if data.duplicated(['subject', 'session']).any():
        raise ValueError('Duplicate subject/session rows in the average dataframe.')
    complete_subjects = get_complete_subjects(data, parameter, n_sessions=2)
    data = data.loc[data['subject'].isin(complete_subjects)].copy()
    data.sort_values(['subject', 'session'], inplace=True)
    data.reset_index(drop=True, inplace=True)
    centres = {name: float(data[name].mean()) if len(data) else None for name in ('A0', 'dA')}
    for name, centre in centres.items():
        if centre is not None:
            data[name] -= centre
    residualisation = None
    if data['subject'].nunique() >= MIN_SUBJECTS:
        data, residualisation = residualise_sex_interactions(data)
    return data, centres, residualisation


def sex_design_blocks(data):
    """R model.matrix blocks in BASELINE_NAMES/original_columns order."""
    a, d = data['A0'].to_numpy(dtype=float), data['dA'].to_numpy(dtype=float)
    sex = data['sex'].map(SEX_CONTRASTS).to_numpy(dtype=float)
    baseline = np.column_stack([np.ones(len(data)), a, d, sex, a * d])
    interactions = np.column_stack([a * sex, d * sex, a * d * sex])
    if not np.isfinite(baseline).all() or not np.isfinite(interactions).all():
        raise ValueError('Complete finite A0, dA and recognised sex required for residualisation.')
    return baseline, interactions


def residualise_sex_interactions(data):
    """Match the R v3 unweighted OLS block projection; no z-scoring."""
    validate_model_input(data, require_residuals=False)
    baseline, interactions = sex_design_blocks(data)
    projection = np.linalg.lstsq(baseline, interactions, rcond=None)[0]
    residuals = interactions - baseline @ projection
    result = data.copy()
    result[RESIDUAL_NAMES] = residuals
    transformation = dict(
        method='unweighted_OLS_block_projection',
        baseline_formula='~ A0 * dA + sex', original_formula='~ A0 * dA * sex',
        original_columns=['A0:sex1', 'dA:sex1', 'A0:dA:sex1'],
        residual_columns=RESIDUAL_NAMES, baseline_columns=BASELINE_NAMES,
        sex_levels=['Female', 'Male'], sex_contrasts=SEX_CONTRASTS,
        projection=projection.tolist(),
        max_abs_crossproduct=float(np.max(np.abs(baseline.T @ residuals))),
        scaling='Original centred age units and contr.poly(2) sex codes; no z-scoring',
        interpretation='Baseline coefficients refer to the residualised parameterisation; not Type II tests',
    )
    return result, transformation


def apply_sex_residualisation(data, transformation):
    """Transform new predictors after applying the saved training A0/dA centres."""
    if (transformation['baseline_columns'] != BASELINE_NAMES
            or transformation['residual_columns'] != RESIDUAL_NAMES
            or transformation['sex_contrasts'] != SEX_CONTRASTS):
        raise ValueError('Residualisation transformation has incompatible columns or sex contrasts.')
    baseline, interactions = sex_design_blocks(data)
    result = data.copy()
    result[RESIDUAL_NAMES] = interactions - baseline @ np.asarray(transformation['projection'])
    return result


def validate_model_input(data, require_residuals=True):
    if data['subject'].nunique() < MIN_SUBJECTS:
        raise ValueError(f'At least {MIN_SUBJECTS} complete subjects are required.')
    if len(data) != 2 * data['subject'].nunique() or data['session'].nunique() != 2:
        raise ValueError('The model requires the same two session labels for every subject.')
    if set(data['sex']) != {'Female', 'Male'}:
        raise ValueError('Both Female and Male subjects are required for the sex interaction.')
    if (data.groupby('subject')['sex'].nunique() != 1).any():
        raise ValueError('Sex must be constant within each subject.')
    a, d = data['A0'].to_numpy(), data['dA'].to_numpy()
    sex = data['sex'].map(SEX_CONTRASTS).to_numpy()
    design = np.column_stack([np.ones(len(data)), a, d, sex, a*d, a*sex, d*sex, a*d*sex])
    if np.linalg.matrix_rank(design) < design.shape[1]:
        raise ValueError('A0 * dA * sex fixed-effects design is rank deficient.')
    if require_residuals:
        baseline, _ = sex_design_blocks(data)
        residuals = data[RESIDUAL_NAMES].to_numpy(dtype=float)
        design = np.column_stack([baseline, residuals])
        if not np.isfinite(design).all() or np.linalg.matrix_rank(design) < design.shape[1]:
            raise ValueError('Residualised fixed-effects design is nonfinite or rank deficient.')


def add_covariates(data):
    data = data.copy()
    data['session'] = data['session'].astype('string').str.upper()
    missing = [name for name in COVARIATES if name not in data]
    if missing:
        covariates = pd.read_csv(COVARIATES_FILE, sep='\t')
        covariates.rename(columns={'phase': 'session'}, inplace=True)
        covariates['session'] = covariates['session'].astype('string').str.upper()
        data = data.merge(covariates[['subject', 'session'] + missing],
                          on=['subject', 'session'], how='left', validate='many_to_one')
    sex = data['sex'].astype('string').str.strip().str.strip("'").str.upper()
    encoded = sex.map({'M': 'Male', 'F': 'Female', 'MALE': 'Male', 'FEMALE': 'Female'})
    unknown = data.loc[data['sex'].notna() & encoded.isna(), 'sex'].unique()
    if len(unknown):
        raise ValueError(f"Unrecognised sex values: {unknown}")
    data['sex'] = encoded
    return data


def save_model_inputs(model_inputs, metadata, status):
    """Save the centred predictors/projection and guard against stale cached fits."""
    manifest = dict(
        analysis_version='residualised_sex_interactions',
        formula=f'response ~ {FIXED_EFFECTS} + (1|subject)',
        sex_contrasts=SEX_CONTRASTS, REML=True, anova_type=3,
        covariates_file=str(COVARIATES_FILE.resolve()),
        effects=EFFECTS_OF_INTEREST, parameters=list(model_inputs),
        min_subjects=MIN_SUBJECTS, n_permutations=N_PERM, rng_seed=RNG_SEED,
        projection_fixed_during_permutations=True, parameter_models=metadata)
    digest = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode())
    for parameter, data in model_inputs.items():
        digest.update(parameter.encode())
        digest.update(data.to_csv(index=False).encode())
    signature = digest.hexdigest()
    manifest_file = SAVE_DIR / 'analysis_manifest.json'
    if not OVERWRITE:
        if manifest_file.exists():
            previous = json.loads(manifest_file.read_text())
            if previous.get('input_signature') != signature:
                raise ValueError('Model inputs/settings changed; use a new SAVE_DIR '
                                 'or OVERWRITE=True before reusing cached results.')
        elif ((SAVE_DIR / 'observed_stats.tsv').exists()
              or (SAVE_DIR / 'permutation_scheme.npy').exists()
              or (SAVE_DIR / 'corrected_stats.tsv').exists()
              or any((SAVE_DIR / 'permutations').glob('perm_*.npy'))):
            raise ValueError('Cached results have no model-input manifest; '
                             'use a new SAVE_DIR or OVERWRITE=True.')
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    manifest['input_signature'] = signature
    manifest_file.write_text(json.dumps(manifest, indent=2) + '\n')
    pd.DataFrame(status).to_csv(SAVE_DIR / 'analysis_status.tsv', sep='\t', index=False)
    for parameter, data in model_inputs.items():
        directory = SAVE_DIR / 'model_inputs' / parameter
        directory.mkdir(parents=True, exist_ok=True)
        data.to_csv(directory / 'lme_input_data.tsv', sep='\t', index=False)
        transformation = metadata[parameter]['residualisation']
        pd.DataFrame(transformation['projection'], index=BASELINE_NAMES,
                     columns=RESIDUAL_NAMES).rename_axis('baseline_effect').to_csv(
                         directory / 'residualisation_projection.tsv', sep='\t')


def find_goodvars(df):
    """Prepare each eligible response once; retain the projection for all fits."""
    candidates = [col for col in df.columns if col.endswith(('_mag', '_grad'))]
    model_inputs, metadata, status = {}, {}, []
    for parameter in candidates:
        data, centres, transformation = prepare_model_input(df, parameter)
        n_subjects = data['subject'].nunique()
        eligible = n_subjects >= MIN_SUBJECTS
        status.append(dict(parameter=parameter, n_subjects=n_subjects,
                           n_observations=len(data),
                           status='eligible' if eligible else 'too_few_subjects'))
        if eligible:
            validate_model_input(data)
            model_inputs[parameter] = data
            metadata[parameter] = dict(age_centres=centres,
                                       residualisation=transformation)
    if not model_inputs:
        raise ValueError(f'No parameters have at least {MIN_SUBJECTS} complete '
                         'two-session subjects with age, sex and finite outcomes.')
    save_model_inputs(model_inputs, metadata, status)
    return model_inputs, list(model_inputs)

def compute_f2(anova_table, effect_name):
    # Calculate f2 for the 'Age' predictor
    # F-stat is in 'F-stat', Num DF in 'df1', Denom DF in 'df2'
    f_stat = anova_table.loc[effect_name, 'F-stat']
    df_num = anova_table.loc[effect_name, 'NumDF']
    df_den = anova_table.loc[effect_name, 'DenomDF']

    partial_eta2 = (f_stat * df_num) / (f_stat * df_num + df_den)
    cohens_f2   = partial_eta2 / (1 - partial_eta2)
    return cohens_f2

def _normalise_index(table: pd.DataFrame) -> pd.DataFrame:
    """Return a copy whose row labels are consistently stored as strings."""
    out = pd.DataFrame(table).copy()
    out.index = out.index.map(str)
    return out

def _fit_lme(
    data: pd.DataFrame,
    parameter: str,
    effects: None | list[str] = None,
    covariates: list[str] | None = None,
    *,
    compute_anova: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Fit one pymer4 model and return coefficient and ANOVA tables."""

    model_columns = ["subject", parameter, "A0", "dA"] + RESIDUAL_NAMES
    if covariates is not None:
        model_columns.extend(covariates)

    model_data = data[model_columns].copy()

    fixed_effects = FIXED_EFFECTS

    # A0 and dA were centred before saving lme_input_data.tsv.

    model = Lmer(f"{parameter} ~ {fixed_effects} + (1|subject)", data=model_data)

    # ordered=True requests contr.poly(2), matching R v3 and the projection.
    # Use it for every fit, including permutations that skip the ANOVA call.
    custom_factors = {'sex': ['Female', 'Male']}

    try:
        model.fit(REML=True, summary=False, verbose=False, factors=custom_factors, ordered=True)
    except TypeError:
        model.fit(REML=True, summary=False, factors=custom_factors, ordered=True)

    anova = (
        _normalise_index(model.anova(force_orthogonal=False))
        if compute_anova
        else None
    )

    coefs = _normalise_index(model.coefs)


    missing = [effect for effect in (effects or []) if effect not in coefs.index]
    if missing:
        raise KeyError(
            f"Coefficient rows {missing} absent for {parameter!r}. "
            f"Available rows: {list(coefs.index)}"
        )
    return coefs, anova
def lme_age(df, parameter, effects_of_interest=None):
    """Fit one already-prepared observed model and append ANOVA effect sizes."""
    coefs, anova = _fit_lme(df, parameter, effects_of_interest, COVARIATES)
    coefs['cohens_f2'] = np.nan
    for effect in (effects_of_interest or []):
        coefs.loc[effect, 'cohens_f2'] = compute_f2(anova, effect.replace('sex1', 'sex'))
    return coefs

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
