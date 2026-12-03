"""Sex-interaction LME with residualised sex interactions on averaged parcels.

Adapt new_lmeF_perm_parcels_beta.py's parcel inputs and corrected-stat selection
with the averaged-response LME/permutation workflow in
sens/new_lme_sexint_perm_topoavg.py. Following new_lme_sexint_parcelsavg_v3.R,
project the three sex interactions off the A0 * dA + sex baseline using
unweighted OLS on each complete, centred sample. Fit the baseline plus all
three residualised interactions and (1|subject), retaining
complete two-session subjects and enforcing MIN_SUBJECTS. Save the average,
centred model input, full coefficient table (including intercept), ANOVA and f2.
AVERAGE_METHOD selects an unweighted mean or a mean weighted by raw Ftest scores.
Apply one final two-sided max-|T| correction across eligible parameters for each
EFFECTS_OF_INTEREST separately, after all permutations finish. No spatial or
across-effects correction is performed on the averaged response.

Residualisation changes predictors, not the response. It preserves the full
model's column space, but baseline coefficients/tests have the residualised
parameterisation's meaning. Sex uses contr.poly(2) codes in the projection
and all fits. Save the projection to transform future centred predictors.

Parcel selection and the predictor projection are fixed during permutations. Selection and inference using
the same observations do not account for selection uncertainty. The inherited
raw-outcome block permutations do not preserve other nonzero model effects;
coefficient-specific inference requires separate validation of this scheme.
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

from source.dataset import get_agefactors_df
import maipy.mcgdirs as dirs
DATA_DIR = Path(dirs.mysandboxdatadir)

STATS_DIR = DATA_DIR / "BIDS_long_p5_rest_arm1" / "derivatives" / "aperiodic_filt0.1-145Hz_fs300Hz" / "stats"  # trans=False: untransformed parcel data

ICSELECTION = 'ecg04eog08' # set to 'ecg04eog08' for clean data, 'eog08' for data with only EOG removed, 'allbutecg04' for data with only ECG components in, all brain and EOG data removed.

DOINTERPOLATION = True # whether to use the interpolated data (True) or the original data (False)
SINTERP = '' if DOINTERPOLATION else '_nointerp'

IGNORENOISEPEAK = False # whether to ignore the noise peaks in the data (True) or not (False)
SIGNORENOISEPEAKS = '_nonoisepeaks' if IGNORENOISEPEAK else '' 
INTERPOLATION_RANGE = (22, 24.4) # frequency range to ignore in the data if IGNORENOISEPEAK is True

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


N_PERM = 10000 # number of randomisations for this averaged-response analysis
SOURCE_N_PERM = 10000 # number used by new_lmeF_perm_parcels_beta.py (source folder only)
MIN_SUBJECTS = 70 # minimum complete subjects required for the parcel-average LME

POSTFIX = '' #'_peakminustotalnoise' if logdiff else ''

if ICSELECTION == 'ecg04eog08' and DOINTERPOLATION==True and IGNORENOISEPEAK==False and LOGDIFF==False and TORATIO=='':
    LOAD_FOLDER = f'lmeF_clusmass_{FITTING_PARAM}{WITHKNEE}_{BANDSDIV}{WITHOFFSET_STR}{SINTERP}{SIGNORENOISEPEAKS}_{SOURCE_N_PERM}rand'
else:
    LOAD_FOLDER = f'lmeF_clusmass_{FITTING_PARAM}{WITHKNEE}_{BANDSDIV}{WITHOFFSET_STR}{SINTERP}{SIGNORENOISEPEAKS}_{ICSELECTION}{TORATIO}{POSTFIX}_{SOURCE_N_PERM}rand'


# LOAD_DIR = STATS_DIR / LOAD_FOLDER
SOURCE_STATS_DIR = STATS_DIR / 'parcels' / 'lmeF_clusmass_finley_2betas_10000rand'

LOAD_STATS_DIR = STATS_DIR / 'parcels'


OVERWRITE = False # whether to overwrite existing files (True) or not (False)

RNG_SEED = 12345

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


EFFECTS_OF_INTEREST = [
    'A0', 'dA', 'A0:dA', 'sex1', 'SexByA0_r', 'SexBydA_r', 'SexByA0dA_r',
]

PARAMETERS_OF_INTEREST = ['exponent', 'alpha_band_power', 'alpha_peak_frequency', 'beta_band_power', 'beta_peak_frequency', 'low_alpha_band_power', 'low_alpha_peak_frequency', 'low_beta_band_power', 'low_beta_peak_frequency', 'high_beta_band_power', 'high_beta_peak_frequency']#, 'theta_band_power', 'theta_peak_frequency', ,] #, 'gamma_band_power'] #, 

COVARIATES_FILE = DATA_DIR / 'meglong_covariates.tsv'

COVARIATES = ['sex']
SEX_CONTRASTS = {'Female': -1 / np.sqrt(2), 'Male': 1 / np.sqrt(2)}
RESIDUAL_NAMES = ['SexByA0_r', 'SexBydA_r', 'SexByA0dA_r']
BASELINE_NAMES = ['(Intercept)', 'A0', 'dA', 'sex1', 'A0:dA']
FIXED_EFFECTS = 'A0 * dA + sex + ' + ' + '.join(RESIDUAL_NAMES)
# Choose a corrected TSV written by new_lmeF_perm_parcels_beta.py.
# Other choices include corrected_max_f_stats.tsv and corrected_max_chisq_stats_allparams.tsv.
SELECTION_STATS_FILE = 'corrected_tfce_f_stats_allparams.tsv' #'corrected_tfce_f_stats.tsv' #
SELECTION_P_THRESHOLD = 0.05
AVERAGE_VARIABLE = 'parcel_average'
AVERAGE_METHOD = 'f_weighted' #'mean' # 'mean' or 
# Raw model-comparison F statistics; independent of which corrected TSV selects parcels.
F_WEIGHTS_STATS_FILE = 'observed_f_stats.tsv'

REMOVE_SUBJECTS_BY = 'sleep' # 'mmse' # 'sleep' # None
if REMOVE_SUBJECTS_BY == 'mmse':
    EXCLUDED_SUBJECTS = ['CC620918', 'CC621283', 'CC220107']
    print(f"Excluding subjects with MMSE <= 24 or ACE-R <=88: {EXCLUDED_SUBJECTS}")
elif REMOVE_SUBJECTS_BY == 'sleep':
    EXCLUDED_SUBJECTS = ['CC510256', 'CC510438', 'CC620193', 'CC620619', 'CC720718']
    print(f"Excluding subjects with sleep issues (sleepiness score >= 9): {EXCLUDED_SUBJECTS}")
else:
    EXCLUDED_SUBJECTS = []


SAVE_FOLDER = (LOAD_FOLDER.replace('lmeF_clusmass_', f'lme_sexint_resid{'' if REMOVE_SUBJECTS_BY is None else f'_{REMOVE_SUBJECTS_BY}'}_maxT_')
               .replace(f'_{SOURCE_N_PERM}rand', f'_{N_PERM}rand').replace('_parcelsavg', '').replace('_ecg04eog08', ''))
SAVE_DIR = (STATS_DIR / 'parcelsavg' / SAVE_FOLDER
            / (f'{Path(SELECTION_STATS_FILE).stem.replace('corrected_', 'mcc_').replace('allparams', 'allpar')}_p{SELECTION_P_THRESHOLD:g}'
               + ('_f_w' if AVERAGE_METHOD == 'f_weighted' else '')))

def main():
    if AVERAGE_METHOD not in {'mean', 'f_weighted'}:
        raise ValueError("AVERAGE_METHOD must be 'mean' or 'f_weighted'.")
    if not 0 < SELECTION_P_THRESHOLD <= 1:
        raise ValueError("SELECTION_P_THRESHOLD must lie in (0, 1].")
    if N_PERM < 1 or MIN_SUBJECTS < 1:
        raise ValueError("N_PERM and MIN_SUBJECTS must be positive.")
    if len(set(PARAMETERS_OF_INTEREST)) != len(PARAMETERS_OF_INTEREST):
        raise ValueError("PARAMETERS_OF_INTEREST contains duplicates.")
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    model_inputs = {}
    status = []
    missing_inputs = []

    # Prepare every parameter before generating a scheme on the UNION of subjects.
    # This permits different complete-subject sets across parameter averages.
    for parameter in PARAMETERS_OF_INTEREST:
        parameter_str = parameter.replace('_band', '')
        datafile = LOAD_STATS_DIR / f'{parameter_str}_aslongpaper.csv'
        selection_file = SOURCE_STATS_DIR / parameter / SELECTION_STATS_FILE
        if not datafile.exists() or not selection_file.exists():
            missing = [str(path) for path in (datafile, selection_file) if not path.exists()]
            missing_inputs.extend(missing)
            status.append(dict(parameter=parameter, status='missing_input', detail='; '.join(missing)))
            continue

        data = load_data(datafile)
        data = normalise_parcel_columns(data)
        parcels = get_parcels_names(data)

        if IGNORENOISEPEAK and 'beta' in parameter:
            data = remove_noise_peak(data, INTERPOLATION_RANGE, parcels)

        data = add_dA_A0(data)
        data = add_covariates(data)
        selected = select_significant_parcels(selection_file, parcels)
        selected_names = selected['parcel'].tolist()
        weights = None
        if AVERAGE_METHOD == 'f_weighted':
            weights = load_f_weights(parameter, selected_names)
            selected['F_stat'] = selected['parcel'].map(weights)
        average_df = make_average_dataframe(data, selected_names, weights=weights)
        model_df, centres, residualisation = prepare_model_input(average_df)
        n_subjects = model_df['subject'].nunique()
        reason = ('no_significant_parcels' if not selected_names else
                  'too_few_subjects' if n_subjects < MIN_SUBJECTS else 'eligible')
        save_parameter_inputs(parameter, selected, average_df, model_df, centres, selection_file,
                              residualisation)
        status.append(dict(parameter=parameter, status=reason, n_parcels=len(selected_names),
                           n_subjects=n_subjects, n_observations=len(model_df)))
        print(f'{parameter}: {len(selected_names)} selected parcels, {n_subjects} complete subjects ({reason})')
        if reason == 'eligible':
            validate_model_input(model_df)
            model_inputs[parameter] = model_df

    pd.DataFrame(status).to_csv(SAVE_DIR / 'analysis_status.tsv', sep='\t', index=False)
    if missing_inputs:
        raise FileNotFoundError('Missing requested inputs; final correction cannot proceed:\n'
                                + '\n'.join(missing_inputs))
    if not model_inputs:
        print('No parameters have selected parcels and sufficient complete subjects. No fits performed.')
        return

    for parameter, model_df in model_inputs.items():
        run_observed_stats(model_df, parameter)
    if not RUN_PERMUTATIONS:
        print('Observed analyses completed; permutations disabled.')
        return

    subjects = sorted(set().union(*(set(df['subject']) for df in model_inputs.values())), key=str)
    scheme = load_or_make_permutation_scheme(pd.DataFrame({'subject': subjects}))
    for parameter, model_df in model_inputs.items():
        missing = list(range(N_PERM)) if OVERWRITE else find_missing_permutations(parameter)
        print(f'{parameter}: {len(missing)} missing permutations')
        if RUN_LOCAL:
            for p in sorted(missing):
                run_permutation_test(model_df, parameter, p, scheme[p])
        else:
            missing = sorted(missing)
            max_workers, max_per_chunk = cluster_job_limits(
                CLUSTER_MEM_GB_PER_JOB, CLUSTER_SECS_PER_PERM
            )
            # Finish each array before submitting the next array/parameter.
            array_capacity = max_workers * max_per_chunk
            for start in range(0, len(missing), array_capacity):
                jobs = send_to_cluster(
                    model_df, parameter, missing[start:start + array_capacity], scheme,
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

    # No MCC is performed until every eligible parameter has all permutations.
    incomplete = [parameter for parameter in model_inputs if find_missing_permutations(parameter)]
    if incomplete:
        raise RuntimeError(f'Permutations are incomplete for: {incomplete}')
    correct_across_parameters(list(model_inputs))
    print('Residualised averaged-parcel sex-interaction analysis completed.')


def normalise_parcel_columns(data):
    """Match the beta script's hyphen-to-underscore naming, without adjacency."""
    data = data.copy()
    data.columns = [str(name).replace('-', '_') for name in data.columns]
    if data.columns.duplicated().any():
        raise ValueError('Duplicate column names after parcel-name normalisation.')
    return data


def get_parcels_names(data):
    """Atlas labels use the hemisphere suffixes -lh/-rh, normalised to _lh/_rh."""
    parcels = [name for name in data.columns if name.endswith(('_lh', '_rh'))]
    if not parcels:
        raise ValueError('No parcel columns with hemisphere suffixes _lh or _rh were found.')
    return parcels


def remove_noise_peak(df, freqs_range, parcels):
    """Remove the noise peak from the data by setting it to NaN."""
    datafile = LOAD_STATS_DIR / f'beta_peak_frequency_aslongpaper.csv'
    freqs_df = load_data(datafile)
    freqs_df = normalise_parcel_columns(freqs_df)

    # Get the indexes of frequencies in freqs_df that are within the freqs range and substitute those indexes with NaN in the df
    frequencies = freqs_df[parcels]

    is_noise_peak = (
        frequencies.ge(freqs_range[0])
        & frequencies.le(freqs_range[1])
    )
    df[parcels] = df[parcels].mask(is_noise_peak)

    return df


def add_dA_A0(data):
    """Add missing age factors using the same age table as the beta script."""
    missing = [name for name in ('A0', 'dA') if name not in data]
    if not missing:
        return data
    agefactors = get_agefactors_df(dirs.mysandboxdatadir).copy()
    agefactors['session'] = agefactors['session'].astype('string').str.upper()
    # Retain unmatched rows for the saved average; model preparation drops them.
    return data.merge(agefactors[['subject', 'session'] + missing],
                      on=['subject', 'session'], how='left', validate='many_to_one')


def select_significant_parcels(selection_file, parcels):
    """Read the source Corrected_p mask in source-table order, normalising and checking parcel names."""
    stats = pd.read_csv(selection_file, sep='\t')
    if not {'parcel', 'Corrected_p'}.issubset(stats.columns):
        raise ValueError(f'{selection_file}: expected parcel and Corrected_p columns.')
    stats['parcel'] = stats['parcel'].astype('string').str.replace('-', '_', regex=False)
    if stats['parcel'].isna().any() or stats['parcel'].duplicated().any():
        raise ValueError(f'{selection_file}: missing or duplicate parcel names.')
    if not set(parcels).issubset(stats['parcel']):
        raise ValueError(f'{selection_file}: does not cover all input parcels.')
    p_values = pd.to_numeric(stats['Corrected_p'], errors='raise')
    if ((p_values.dropna() < 0) | (p_values.dropna() > 1)).any():
        raise ValueError(f'{selection_file}: invalid Corrected_p values.')
    selected = stats.loc[p_values < SELECTION_P_THRESHOLD, ['parcel', 'Corrected_p']].copy()
    unknown = set(selected['parcel']) - set(parcels)
    if unknown:
        raise ValueError(f'Selected parcels absent from the data: {sorted(unknown)}')
    return selected.reset_index(drop=True)


def load_f_weights(parameter, parcels):
    """Load raw Ftest statistics in selected-parcel order from the previous step."""
    if not parcels:
        return pd.Series(dtype=float, index=pd.Index([], name='parcel'))
    path = SOURCE_STATS_DIR / parameter / F_WEIGHTS_STATS_FILE
    stats = pd.read_csv(path, sep='\t')
    if not {'parcel', 'stat'}.issubset(stats.columns):
        raise ValueError(f'{path}: expected parcel and stat columns for raw F weights.')
    # KRmodcomp also exports FtestU rows. The beta script distinguishes Ftest
    # using its nonmissing F.scaling; accept an explicit Test label as well.
    if 'Test' in stats:
        stats = stats.loc[stats['Test'] == 'Ftest'].copy()
    elif 'F.scaling' in stats:
        stats = stats.loc[stats['F.scaling'].notna()].copy()
    else:
        raise ValueError(f'{path}: expected Test or F.scaling to identify Ftest rows.')
    stats['parcel'] = stats['parcel'].astype('string').str.replace('-', '_', regex=False)
    if stats['parcel'].isna().any() or stats['parcel'].duplicated().any():
        raise ValueError(f'{path}: missing or duplicate parcel names in Ftest rows.')
    weights = pd.to_numeric(stats.set_index('parcel')['stat'], errors='raise')
    missing = set(parcels) - set(weights.index)
    if missing:
        raise ValueError(f'{path}: F statistics missing for parcels {sorted(missing)}')
    weights = weights.loc[parcels].astype(float)
    if not np.isfinite(weights.to_numpy()).all() or (weights < 0).any() or weights.sum() <= 0:
        raise ValueError(f'{path}: selected F weights must be finite, nonnegative, with positive total.')
    return weights


def weighted_average_across_parcels(values, weights):
    """Return row means sum(F*x)/sum(F), excluding NaN parcels from both sums.

    Weights are aligned by parcel name. Rows with no observed positive-weight
    parcels receive NaN, including rows whose observed parcels all have F=0.
    """
    if not isinstance(weights, pd.Series) or not weights.index.is_unique:
        raise ValueError('Weights must be a Series indexed by unique parcel names.')
    if not values.columns.is_unique:
        raise ValueError('Parcel columns must be unique.')
    if not set(values.columns).issubset(weights.index):
        raise ValueError('Weights are missing for one or more parcel columns.')
    weights = weights.reindex(values.columns).astype(float)
    if not np.isfinite(weights.to_numpy()).all() or (weights < 0).any():
        raise ValueError('F weights must be finite and nonnegative.')
    numerator = values.mul(weights, axis='columns').sum(axis=1, min_count=1)
    denominator = values.notna().mul(weights, axis='columns').sum(axis=1)
    return numerator.div(denominator.where(denominator > 0))


def make_average_dataframe(data, parcels, weights=None):
    """Retain every row and compute the configured NaN-aware parcel average."""
    result = data[['subject', 'session', 'A0', 'dA'] + COVARIATES].copy()
    values = data[parcels].apply(pd.to_numeric, errors='raise')
    if AVERAGE_METHOD == 'mean':
        result[AVERAGE_VARIABLE] = values.mean(axis=1, skipna=True)
    elif AVERAGE_METHOD == 'f_weighted':
        if weights is None:
            raise ValueError('F weights are required for f_weighted averaging.')
        result[AVERAGE_VARIABLE] = weighted_average_across_parcels(values, weights)
        result['sum_weights_available'] = values.notna().mul(weights.reindex(parcels), axis='columns').sum(axis=1)
    else:
        raise ValueError(f'Unknown AVERAGE_METHOD: {AVERAGE_METHOD}')
    result['n_parcels_available'] = values.notna().sum(axis=1)
    result['n_parcels_selected'] = len(parcels)
    return result

def prepare_model_input(average_df):
    """Return the complete two-session, centred dataframe actually used in fits."""
    columns = ['subject', 'session', 'A0', 'dA'] + COVARIATES + [AVERAGE_VARIABLE]
    data = average_df[columns].copy()
    for column in ('A0', 'dA', AVERAGE_VARIABLE):
        data[column] = pd.to_numeric(data[column], errors='raise')
    data.replace([np.inf, -np.inf], np.nan, inplace=True)
    data.dropna(subset=columns, inplace=True)
    if data.duplicated(['subject', 'session']).any():
        raise ValueError('Duplicate subject/session rows in the average dataframe.')
    complete_subjects = get_complete_subjects(data, AVERAGE_VARIABLE, n_sessions=2)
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

def save_parameter_inputs(parameter, selected, average_df, model_df, centres, selection_file,
                          residualisation):
    parameter_dir = SAVE_DIR / parameter
    parameter_dir.mkdir(parents=True, exist_ok=True)
    manifest = dict(parameter=parameter, source_stats_file=str(selection_file.resolve()),
                    selection_p_threshold=SELECTION_P_THRESHOLD, average_method=AVERAGE_METHOD,
                    f_weights_file=(str((SOURCE_STATS_DIR / parameter / F_WEIGHTS_STATS_FILE).resolve())
                                    if AVERAGE_METHOD == 'f_weighted' else None),
                    selected_parcels=selected['parcel'].tolist(), age_centres=centres,
                    min_subjects=MIN_SUBJECTS, n_permutations=N_PERM, rng_seed=RNG_SEED,
                    effects=EFFECTS_OF_INTEREST, formula=f'{AVERAGE_VARIABLE} ~ {FIXED_EFFECTS} + (1|subject)',
                    sex_contrasts=SEX_CONTRASTS, REML=True,
                    analysis_version='residualised_sex_interactions',
                    residualisation=residualisation, anova_type=3,
                    projection_fixed_during_permutations=True,
                    selection_fixed_during_permutations=True)
    digest = hashlib.sha256()
    for item in (json.dumps(manifest, sort_keys=True), selected.to_csv(index=False),
                 average_df.to_csv(index=False), model_df.to_csv(index=False)):
        digest.update(item.encode('utf-8'))
    manifest['input_signature'] = digest.hexdigest()
    manifest_file = parameter_dir / 'analysis_manifest.json'
    if manifest_file.exists() and not OVERWRITE:
        old = json.loads(manifest_file.read_text())
        if old.get('input_signature') != manifest['input_signature']:
            raise ValueError(f'{parameter}: inputs/settings changed; use a new SAVE_DIR or OVERWRITE=True.')
    elif not OVERWRITE and ((parameter_dir / 'observed_stats.tsv').exists()
                            or any((parameter_dir / 'permutations').glob('perm_*.npy'))):
        raise ValueError(f'{parameter}: cached results have no input manifest; use a new SAVE_DIR.')
    selected.to_csv(parameter_dir / 'selected_parcels.tsv', sep='\t', index=False)
    average_df.to_csv(parameter_dir / 'averaged_data.tsv', sep='\t', index=False)
    model_df.to_csv(parameter_dir / 'lme_input_data.tsv', sep='\t', index=False)
    manifest_file.write_text(json.dumps(manifest, indent=2) + '\n')
    if residualisation is not None:
        pd.DataFrame(residualisation['projection'], index=BASELINE_NAMES,
                     columns=RESIDUAL_NAMES).rename_axis('baseline_effect').to_csv(
                         parameter_dir / 'residualisation_projection.tsv', sep='\t')

def run_observed_stats(data, parameter):
    validate_model_input(data)
    parameter_dir = SAVE_DIR / parameter
    observed_file = parameter_dir / 'observed_stats.tsv'
    anova_file = parameter_dir / 'observed_anova.tsv'
    if observed_file.exists() and anova_file.exists() and not OVERWRITE:
        return
    coefs, anova = _fit_lme(data, AVERAGE_VARIABLE, EFFECTS_OF_INTEREST, COVARIATES)
    coefs['cohens_f2'] = np.nan
    for effect in EFFECTS_OF_INTEREST:
        coefs.loc[effect, 'cohens_f2'] = compute_f2(anova, effect.replace('sex1', 'sex'))
    # The intercept remains in the table; its ANOVA-based f2 is undefined.
    for table in (coefs, anova):
        table.insert(0, 'parameter', parameter)
        table.insert(1, 'Variable', AVERAGE_VARIABLE)
        table.insert(2, 'n_subjects', data['subject'].nunique())
        table.insert(3, 'n_observations', len(data))
        table.index.name = 'Effect'
    coefs.to_csv(observed_file, sep='\t')
    anova.to_csv(anova_file, sep='\t')

def run_permutation_test(data, parameter, i_perm, permutation_scheme):
    swaps, ranks = permutation_scheme
    permuted = permute_target(data, AVERAGE_VARIABLE, swaps, ranks)
    coefs, _ = _fit_lme(permuted, AVERAGE_VARIABLE, EFFECTS_OF_INTEREST,
                        COVARIATES, compute_anova=False)
    statistics = {effect: float(coefs.loc[effect, 'T-stat']) for effect in EFFECTS_OF_INTEREST}
    if not np.isfinite(list(statistics.values())).all():
        raise ValueError(f'{parameter}, permutation {i_perm}: nonfinite T statistics.')
    directory = SAVE_DIR / parameter / 'permutations'
    directory.mkdir(parents=True, exist_ok=True)
    np.save(directory / f'perm_{i_perm:05d}.npy', statistics)

def correct_across_parameters(parameters):
    """Two-sided max-|T| across parameters, independently for each named effect."""
    maxima = {effect: np.zeros(N_PERM) for effect in EFFECTS_OF_INTEREST}
    for parameter in parameters:
        for p in range(N_PERM):
            stats = np.load(SAVE_DIR / parameter / 'permutations' / f'perm_{p:05d}.npy',
                            allow_pickle=True).item()
            for effect in EFFECTS_OF_INTEREST:
                value = float(stats[effect])
                if not np.isfinite(value):
                    raise ValueError(f'{parameter}, permutation {p}, {effect}: nonfinite statistic.')
                maxima[effect][p] = max(maxima[effect][p], abs(value))
    np.save(SAVE_DIR / 'max_abs_t_across_parameters.npy', maxima)
    (SAVE_DIR / 'correction_family.json').write_text(json.dumps(
        dict(requested_parameters=PARAMETERS_OF_INTEREST, included_parameters=parameters,
             effects=EFFECTS_OF_INTEREST, correction='max_abs_t_across_parameters_per_effect',
             n_permutations=N_PERM), indent=2) + '\n')
    for parameter in parameters:
        stats = pd.read_csv(SAVE_DIR / parameter / 'observed_stats.tsv', sep='\t').set_index('Effect')
        stats['Corrected_p'] = np.nan
        stats['Corrected_sig'] = ''
        for effect in EFFECTS_OF_INTEREST:
            value = float(stats.loc[effect, 'T-stat'])
            if not np.isfinite(value):
                raise ValueError(f'{parameter}, {effect}: nonfinite observed statistic.')
            p_value = (np.count_nonzero(maxima[effect] >= abs(value)) + 1) / (N_PERM + 1)
            stats.loc[effect, 'Corrected_p'] = p_value
            stats.loc[effect, 'Corrected_sig'] = ('***' if p_value < .001 else '**' if p_value < .01
                                                  else '*' if p_value < .05 else '')
        stats.to_csv(SAVE_DIR / parameter / 'observed_stats_corrected_p.tsv', sep='\t')

def load_or_make_permutation_scheme(data):
    subjects = sorted(data['subject'].unique(), key=str)
    scheme_file = SAVE_DIR / 'permutation_scheme.npy'
    if scheme_file.exists() and not OVERWRITE:
        scheme = np.load(scheme_file, allow_pickle=True).item()
        if set(scheme) != set(range(N_PERM)):
            raise ValueError('Saved permutation count differs; use a new SAVE_DIR or OVERWRITE=True.')
        for swaps, ranks in scheme.values():
            if set(swaps) != set(subjects) or set(ranks) != set(subjects):
                raise ValueError('Saved scheme subjects differ; use a new SAVE_DIR or OVERWRITE=True.')
            if sorted(ranks.values()) != list(range(len(subjects))):
                raise ValueError('Saved scheme contains invalid donor ranks.')
        return scheme
    rng = np.random.default_rng(RNG_SEED)
    scheme, seen = {}, set()
    for p in range(N_PERM):
        swaps, ranks = make_permutation_scheme(data, rng=rng)
        signature = (tuple(swaps[s] for s in subjects), tuple(ranks[s] for s in subjects))
        if signature in seen:
            raise ValueError(f'Duplicate permutation at {p}; reduce N_PERM or inspect the subject set.')
        seen.add(signature)
        scheme[p] = (swaps, ranks)
    np.save(scheme_file, scheme)
    return scheme

def run_chunk(data, parameter, permutations, scheme):
    """Run permutations sequentially, keeping successes if another fit fails."""
    import traceback
    from submitit.core.utils import UncompletedJobError

    failed = []
    for p in permutations:
        try:
            # permute_target and _fit_lme copy their data before modifying it.
            run_permutation_test(data, parameter, p, scheme[p])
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


def send_to_cluster(data, parameter, missing,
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

def load_data(datafile):
    df = pd.read_csv(datafile)
    if 'phase' in df.columns:
        df.rename(columns={'phase': 'session'}, inplace=True)
    df["session"] = df["session"].astype("string").str.upper()

    if 'Age0' in df.columns and 'deltaAge' in df.columns:
        df.rename(columns={'Age0': 'A0', 'deltaAge': 'dA'}, inplace=True)

    # Remove Excluded subjects if specified
    if EXCLUDED_SUBJECTS:
        df = df[~df['subject'].isin(EXCLUDED_SUBJECTS)].copy()

    return df


if __name__ == "__main__":
    main()
