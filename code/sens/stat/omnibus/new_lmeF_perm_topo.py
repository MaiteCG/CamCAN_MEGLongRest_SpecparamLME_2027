"""Sensor LME model comparisons with channel-adjacency TFCE correction.

Compare A0 * dA * sex against sex (random subject intercept in both models),
using ML likelihood-ratio Chisq and Kenward-Roger F tests as in
source/new_lmeF_perm_parcels_beta.py. Preserve two-session subject blocks in
shared permutations. Correct F and Chisq using maximum statistics, and F using
positive-tail maximum TFCE, across channels and then channels plus parameters.
"""
import numpy as np
import matplotlib.pyplot as plt
import mne
import pandas as pd
from pathlib import Path
from pymer4.models import Lmer
from pymer4.stats import lrt
from pymer4.bridge import R2pandas
from rpy2 import robjects
import sys

CODE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CODE_DIR))

import maipy.mcgdirs as dirs
DATA_DIR = Path(dirs.mysandboxdatadir)

STATS_DIR = DATA_DIR / "BIDS_long_p5_rest_arm1" / "derivatives" / "aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm" / "stats"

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

POSTFIX = '' #'_peakminustotalnoise' if logdiff else ''

if ICSELECTION == 'ecg04eog08' and DOINTERPOLATION==True and IGNORENOISEPEAK==False and LOGDIFF==False and TORATIO=='':
    LOAD_FOLDER = f'lmeF_tfce_{FITTING_PARAM}{WITHKNEE}_{BANDSDIV}{WITHOFFSET_STR}{SINTERP}{SIGNORENOISEPEAKS}_{N_PERM}rand'
else:
    LOAD_FOLDER = f'lmeF_tfce_{FITTING_PARAM}{WITHKNEE}_{BANDSDIV}{WITHOFFSET_STR}{SINTERP}{SIGNORENOISEPEAKS}_{ICSELECTION}{TORATIO}{POSTFIX}_{N_PERM}rand'


# LOAD_DIR = STATS_DIR / LOAD_FOLDER
SAVE_DIR = STATS_DIR / 'topo' / LOAD_FOLDER

PROC = 'filt' + ICSELECTION #'sss' #'clean'

OVERWRITE = False # whether to overwrite existing files (True) or not (False)

RNG = np.random.default_rng(12345)

RUN_LOCAL = False # whether to run the permutation test locally (True) or send it to the cluster (False)
RUN_PERMUTATIONS = True # whether to run the permutation test (True) or not (False)

# Submit one parameter at a time, within the per-user memory and job limits.
CLUSTER_MEM_GB_PER_JOB = 3
CLUSTER_TOTAL_MEM_GB = 840
CLUSTER_MAX_ACTIVE_JOBS = 128
CLUSTER_MAX_QUEUED_JOBS = 128
CLUSTER_MAX_TIMEOUT_HOURS = 168
CLUSTER_SECS_PER_PERM = 600  # Timeout estimate; adjust after measuring cluster runtimes.
CLUSTER_TIMEOUT_SAFETY_FACTOR = 1.5
CLUSTER_TIMEOUT_OVERHEAD_MIN = 10

PARAMETERS_OF_INTEREST = ['low_alpha_band_power','low_alpha_peak_freq', 'high_alpha_band_power','high_alpha_peak_freq', 'low_beta_band_power','low_beta_peak_freq', 'high_beta_band_power','high_beta_peak_freq', 'exponent', 'alpha_band_power', 'alpha_peak_freq', 'beta_band_power','beta_peak_freq', ] #, ] #[ ] #, 'gamma_band_power'] #'theta_band_power', 'theta_peak_freq', 'gamma_band_power'

MEGTYPE = 'grad'

COVARIATES_FILE = DATA_DIR / 'meglong_covariates.tsv'
COVARIATES = ['sex']
MIN_SUBJECTS = 70
THRESHOLD_TFCE = dict(start=0, step=0.5)
STAT_COLUMNS = {'f': 'stat', 'chisq': 'Chisq'}

def main():
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    adjacency, adjacency_names = get_channel_adjacency()
    completed = []
    analysed_channels = {}

    for parameter in PARAMETERS_OF_INTEREST:
        datafile = STATS_DIR / f'aperiodic_stier_{PROC}_{FITTING_PARAM}_{MEGTYPE}{parameter}_{BANDSDIV}.tsv'
        if not datafile.exists():
            print(f"Data file {datafile} does not exist. Skipping {parameter}.")
            continue

        data = load_data(datafile)
        data, channels = combine_gradiometers(data, get_channels_names(data), MEGTYPE)
        ch_adjacency = align_channel_adjacency(channels, adjacency, adjacency_names)
        data = add_covariates(data)
        data = data[['subject', 'session', 'A0', 'dA'] + COVARIATES + channels]
        # Use the same complete model rows for observed and permuted fits.
        data = data.dropna(subset=['subject', 'session', 'A0', 'dA'] + COVARIATES)
        run_observed_stats(data, parameter, channels, COVARIATES)
        plot_topography(parameter, channels)
        analysed_channels[parameter] = channels
        np.save(SAVE_DIR / parameter / 'channels.npy', np.asarray(channels))

        if not RUN_PERMUTATIONS:
            continue
        scheme = load_or_make_permutation_scheme(data)
        subjects = set(data['subject'].unique())
        if set(scheme) != set(range(N_PERM)) or any(
            not subjects.issubset(swaps) or not subjects.issubset(ranks)
            for swaps, ranks in scheme.values()
        ):
            raise ValueError("Saved permutation scheme does not cover these subjects/permutations.")
        missing = list(range(N_PERM)) if OVERWRITE else find_missing_permutations(parameter)
        print(f"{parameter}: {len(missing)} missing permutations")
        if RUN_LOCAL:
            for p in sorted(missing):
                run_permutation_test(data, parameter, channels, COVARIATES, p, scheme[p])
        else:
            missing = sorted(missing)
            max_workers, max_per_chunk = cluster_job_limits(
                CLUSTER_MEM_GB_PER_JOB, CLUSTER_SECS_PER_PERM
            )
            # Wait for each array before submitting another, including when a
            # very large run needs multiple arrays to fit the walltime limit.
            array_capacity = max_workers * max_per_chunk
            for start in range(0, len(missing), array_capacity):
                jobs = send_to_cluster(
                    data, parameter, channels, COVARIATES,
                    missing[start:start + array_capacity], scheme,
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
        if find_missing_permutations(parameter):
            raise RuntimeError(f"{parameter}: permutations are still missing.")
        compute_max_stats(parameter, channels)
        compute_tfce(parameter, channels, ch_adjacency)
        completed.append(parameter)

    if RUN_PERMUTATIONS and completed:
        # Require the full requested family for correction across parameters.
        if len(completed) == len(PARAMETERS_OF_INTEREST):
            correct_across_parameters(completed, analysed_channels)
        else:
            print("Skipping correction across parameters: some requested input files are missing.")
    print("Sensor model-comparison analysis completed.")


def align_channel_adjacency(channels, adjacency, adjacency_names):
    """Subset and reorder adjacency to the exact statistic-vector order.

    Combined planar gradiometers (MEG...X) share the corresponding
    magnetometer's sensor location (MEG...1), as in the original script.
    """
    names = [name.replace(' ', '') for name in adjacency_names]
    mapped = [name.replace(' ', '') for name in channels]
    if MEGTYPE == 'grad':
        mapped = [name[:-1] + '1' if name.endswith('X') else name for name in mapped]
    if not mapped or len(set(mapped)) != len(mapped):
        raise ValueError("Channel names must be nonempty and map to unique sensor locations.")
    missing = set(mapped) - set(names)
    if missing:
        raise ValueError(f"Channels absent from adjacency: {sorted(missing)}")
    indices = [names.index(name) for name in mapped]
    return adjacency.tocsr()[indices][:, indices]


def add_covariates(data):
    data = data.copy()
    data['session'] = data['session'].astype(str).str.upper()
    missing = [name for name in COVARIATES if name not in data]
    if missing:
        covariates = pd.read_csv(COVARIATES_FILE, sep='\t')
        covariates.rename(columns={'phase': 'session'}, inplace=True)
        covariates['session'] = covariates['session'].astype(str).str.upper()
        data = data.merge(covariates[['subject', 'session'] + missing],
                          on=['subject', 'session'], how='left', validate='many_to_one')
    sex = data['sex'].astype('string').str.strip().str.strip("'").str.upper()
    encoded = sex.map({'M': 'Male', 'F': 'Female', 'MALE': 'Male', 'FEMALE': 'Female'})
    unknown = data.loc[data['sex'].notna() & encoded.isna(), 'sex'].unique()
    if len(unknown):
        raise ValueError(f"Unrecognised sex values: {unknown}")
    data['sex'] = encoded
    return data


def load_observed_stats(parameter, stat_type='f'):
    stats = pd.read_csv(SAVE_DIR / parameter / f'observed_{stat_type}_stats.tsv', sep='\t')
    if stat_type == 'f':
        stats = stats.loc[stats['Test'] == 'Ftest'].copy()
    elif stat_type == 'chisq':
        stats = stats.dropna(subset=['Chisq', 'P-val']).copy()
    else:
        raise ValueError(f"Unknown statistic: {stat_type}")
    stats = stats.set_index('channel', verify_integrity=True)
    return stats


def identity_stat_fun(data):
    return data[0, :]


def run_mne_tfce(stat_map, adj_matrix, threshold_tfce):
    """Use MNE only for TFCE; external subject-block permutations supply the null."""
    stat_map = np.asarray(stat_map, dtype=float)
    if stat_map.ndim != 1 or adj_matrix.shape != (stat_map.size, stat_map.size):
        raise ValueError("Statistic map and channel adjacency dimensions do not match.")
    if not np.isfinite(stat_map).all() or (stat_map < 0).any():
        raise ValueError("Positive-tail TFCE requires finite, nonnegative statistics.")
    if not np.any(stat_map):
        return np.zeros_like(stat_map)
    tfce_map, _, _, _ = mne.stats.spatio_temporal_cluster_1samp_test(
        stat_map[np.newaxis, np.newaxis, :], threshold=threshold_tfce,
        tail=1, adjacency=adj_matrix, stat_fun=identity_stat_fun,
        n_permutations=1, verbose='WARNING')
    return np.asarray(tfce_map).reshape(-1)


def checked_array(values, shape, description):
    values = np.asarray(values, dtype=float)
    if values.shape != shape or not np.isfinite(values).all():
        raise ValueError(f"{description}: expected finite values of shape {shape}, got {values.shape}")
    return values


def corrected_p_values(observed, null_maxima):
    return np.asarray([(np.sum(null_maxima >= value) + 1) / (len(null_maxima) + 1)
                       for value in observed])


def save_corrected_stats(parameter, stat_type, stats, observed, null_maxima,
                         allparams=False, correction_type="tfce"):
    stats = stats.copy()
    eligible = stats['n_subjects'].to_numpy() >= MIN_SUBJECTS
    p_values = corrected_p_values(observed, null_maxima)
    p_values[~eligible] = np.nan
    if correction_type == 'tfce':
        stats['observed_tfce'] = observed
    stats['Corrected_p'] = p_values
    stats['Corrected_sig'] = [
        '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
        for p in p_values]
    suffix = '_allparams' if allparams else ''
    parameter_dir = SAVE_DIR / parameter
    np.save(parameter_dir / f'corrected_{correction_type}_{stat_type}_p_values{suffix}.npy', p_values)
    stats.to_csv(parameter_dir / f'corrected_{correction_type}_{stat_type}_stats{suffix}.tsv', sep='\t')
    plot_corrected_topography(parameter, stat_type, stats, correction_type, allparams)


def compute_max_stats(parameter, channels):
    """Build per-permutation channel maxima for raw F and Chisq statistics."""
    parameter_dir = SAVE_DIR / parameter
    stats = {kind: load_observed_stats(parameter, kind).loc[channels]
             for kind in STAT_COLUMNS}
    eligible = {kind: table['n_subjects'].to_numpy() >= MIN_SUBJECTS
                for kind, table in stats.items()}
    if any(not mask.any() for mask in eligible.values()):
        raise ValueError(f"{parameter}: no channels meet MIN_SUBJECTS={MIN_SUBJECTS}.")
    null_file = parameter_dir / 'max_null_stats.npy'
    if null_file.exists() and not OVERWRITE:
        saved = np.load(null_file, allow_pickle=True).item()
        maxima = {kind: checked_array(saved[f'max_{kind}'], (N_PERM,),
                                      f'{parameter}: max {kind}')
                  for kind in STAT_COLUMNS}
    else:
        maxima = {kind: np.empty(N_PERM) for kind in STAT_COLUMNS}
        for p in range(N_PERM):
            perm_file = parameter_dir / 'permutations' / f'perm_{p:05d}.npy'
            permutation = np.load(perm_file, allow_pickle=True).item()
            if list(permutation['channels']) != list(channels):
                raise ValueError(f"Channel order mismatch in {perm_file}")
            for kind in STAT_COLUMNS:
                values = np.asarray(permutation[kind], dtype=float)
                if values.shape != (len(channels),):
                    raise ValueError(f"Statistic shape mismatch in {perm_file}")
                retained = checked_array(values[eligible[kind]],
                                         (int(eligible[kind].sum()),), str(perm_file))
                maxima[kind][p] = retained.max()
        np.save(null_file, {f'max_{kind}': values for kind, values in maxima.items()})
    for kind, column in STAT_COLUMNS.items():
        save_corrected_stats(parameter, kind, stats[kind],
                             stats[kind][column].to_numpy(dtype=float),
                             maxima[kind], correction_type='max')


def compute_tfce(parameter, channels, adjacency):
    parameter_dir = SAVE_DIR / parameter
    for stat_type in ('f',):
        column = STAT_COLUMNS[stat_type]
        stats = load_observed_stats(parameter, stat_type).loc[channels].copy()
        eligible = stats['n_subjects'].to_numpy() >= MIN_SUBJECTS
        if not eligible.any():
            raise ValueError(f"{parameter}: no channels meet MIN_SUBJECTS={MIN_SUBJECTS}.")
        observed_file = parameter_dir / f'observed_tfce_{stat_type}_clusters.npy'
        null_file = parameter_dir / f'max_null_tfce_{stat_type}_clusters.npy'
        if observed_file.exists() and null_file.exists() and not OVERWRITE:
            observed_tfce = checked_array(np.load(observed_file), (len(channels),), str(observed_file))
            null_maxima = checked_array(np.load(null_file), (N_PERM,), str(null_file))
        else:
            observed = stats[column].to_numpy(dtype=float, copy=True)
            observed[~eligible] = 0
            observed_tfce = run_mne_tfce(observed, adjacency, THRESHOLD_TFCE)
            null_maxima = np.empty(N_PERM)
            print(f"Computing {stat_type} TFCE for {parameter}...")
            for p in range(N_PERM):
                perm_file = parameter_dir / 'permutations' / f'perm_{p:05d}.npy'
                permutation = np.load(perm_file, allow_pickle=True).item()
                if list(permutation['channels']) != list(channels):
                    raise ValueError(f"Channel order mismatch in {perm_file}")
                values = np.asarray(permutation[stat_type], dtype=float).copy()
                if values.shape != (len(channels),):
                    raise ValueError(f"Statistic shape mismatch in {perm_file}")
                values[~eligible] = 0
                null_maxima[p] = run_mne_tfce(values, adjacency, THRESHOLD_TFCE).max()
            np.save(observed_file, observed_tfce)
            np.save(null_file, null_maxima)
        save_corrected_stats(parameter, stat_type, stats, observed_tfce, null_maxima)


def correct_across_parameters(parameters, analysed_channels):
    """Use matched permutation maxima across the complete parameter family."""
    max_stats = {parameter: np.load(SAVE_DIR / parameter / 'max_null_stats.npy',
                                    allow_pickle=True).item()
                 for parameter in parameters}
    global_max_stats = {}
    for correction_type, stat_type in (('max', 'f'), ('max', 'chisq'), ('tfce', 'f')):
        null_maxima = np.maximum.reduce([
            checked_array(
                max_stats[parameter][f'max_{stat_type}'] if correction_type == 'max'
                else np.load(SAVE_DIR / parameter / f'max_null_tfce_{stat_type}_clusters.npy'),
                (N_PERM,), f'{parameter}: {correction_type} {stat_type} null maxima')
            for parameter in parameters])
        if correction_type == 'max':
            global_max_stats[stat_type] = null_maxima
        else:
            np.save(SAVE_DIR / f'max_tfce_{stat_type}_across_parameters.npy', null_maxima)
        for parameter in parameters:
            channels = analysed_channels[parameter]
            stats = load_observed_stats(parameter, stat_type).loc[channels]
            if correction_type == 'tfce':
                observed = checked_array(
                    np.load(SAVE_DIR / parameter / f'observed_tfce_{stat_type}_clusters.npy'),
                    (len(channels),), f'{parameter}: observed TFCE')
            else:
                observed = stats[STAT_COLUMNS[stat_type]].to_numpy(dtype=float)
            save_corrected_stats(parameter, stat_type, stats, observed, null_maxima,
                                 allparams=True, correction_type=correction_type)
    np.save(SAVE_DIR / 'max_stats_across_parameters.npy', global_max_stats)


def channel_positions(channels):
    layout = mne.channels.read_layout('Vectorview-mag', scale=True)
    layout_names = [name.replace(' ', '') for name in layout.names]
    sensor_names = [name.replace(' ', '') for name in channels]
    if MEGTYPE == 'grad':
        sensor_names = [name[:-1] + '1' if name.endswith('X') else name for name in sensor_names]
    indices = [layout_names.index(name) for name in sensor_names]
    pos = layout.pos[indices, :2].copy() * 0.21
    return pos - np.array([0.1, 0.09])


def plot_corrected_topography(parameter, stat_type, stats, correction_type, allparams=False):
    """Show statistics only at eligible channels with corrected p < .05."""
    suffix = '_allparams' if allparams else ''
    figure_file = SAVE_DIR / parameter / f'{parameter}_corrected_{correction_type}_{stat_type}_topo_significant{suffix}.png'
    stats_file = SAVE_DIR / parameter / f'corrected_{correction_type}_{stat_type}_stats{suffix}.tsv'
    # A changed correction family can update statistics with OVERWRITE=False.
    if (figure_file.exists() and not OVERWRITE
            and figure_file.stat().st_mtime_ns > stats_file.stat().st_mtime_ns):
        return
    column = 'observed_tfce' if correction_type == 'tfce' else STAT_COLUMNS[stat_type]
    values = stats[column].to_numpy(dtype=float, copy=True)
    eligible = stats['n_subjects'].to_numpy() >= MIN_SUBJECTS
    p_values = stats['Corrected_p'].to_numpy(dtype=float)
    mask = eligible & np.isfinite(p_values) & (p_values < 0.05) & np.isfinite(values)
    # Zero is white in Reds. Nearest-sensor shading prevents interpolation
    # from spreading significant values into nonsignificant sensor regions.
    values[~mask] = 0
    fig, ax = plt.subplots(figsize=(6, 5))
    im, _ = mne.viz.plot_topomap(
        values, channel_positions(stats.index), ch_type='mag', cmap='Reds',
        contours=0, axes=ax, show=False, image_interp='nearest', mask=mask,
        mask_params=dict(marker='o', markerfacecolor='none', markeredgecolor='black',
                         linewidth=0, markeredgewidth=1.5, markersize=7))
    im.set_clim(0, values.max() if mask.any() else 1)
    if not mask.any():
        ax.text(0.5, 0.5, 'No significant sensors', transform=ax.transAxes,
                ha='center', va='center', fontsize=11)
    stat_label = 'F' if stat_type == 'f' else 'Chisq'
    correction_label = 'max TFCE' if correction_type == 'tfce' else 'max statistic'
    family = 'channels + parameters' if allparams else 'channels within parameter'
    ax.set_title(f'{parameter} - {stat_label}, {correction_label} correction\n{family} (only corrected p < 0.05 shown)',
                 fontsize=10)
    fig.colorbar(im, ax=ax, label=f'TFCE {stat_label}' if correction_type == 'tfce' else stat_label)
    fig.savefig(figure_file, bbox_inches='tight')
    plt.close(fig)


def plot_topography(parameter, channels):
    figure_file = SAVE_DIR / parameter / f'{parameter}_age_topo.png'
    stats_files = [SAVE_DIR / parameter / f'observed_{kind}_stats.tsv'
                   for kind in STAT_COLUMNS]
    if (figure_file.exists() and not OVERWRITE
            and figure_file.stat().st_mtime_ns > max(
                path.stat().st_mtime_ns for path in stats_files)):
        return
    pos = channel_positions(channels)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for ax, (stat_type, column) in zip(axes, STAT_COLUMNS.items()):
        values = load_observed_stats(parameter, stat_type).loc[channels, column].to_numpy(dtype=float)
        im, _ = mne.viz.plot_topomap(values, pos, ch_type='mag', cmap='Reds',
                                    contours=0, axes=ax, show=False, image_interp='linear')
        ax.set_title('F' if stat_type == 'f' else 'Chisq')
        fig.colorbar(im, ax=ax)
    fig.suptitle(f'{parameter} - Age model comparison')
    fig.savefig(figure_file)
    plt.close(fig)


def combine_gradiometers(df, channels, megtype):
    """Average planar pairs and append the combined columns in one batch."""
    if megtype == 'grad':
        combined = {}
        for ch in channels:
            if ch.endswith('2'):
                pair_ch = ch[:-1] + '3'
                if pair_ch in channels:
                    combined_name = f'{ch[:-1]}X'  # Remove the last character to get the base name
                    combined[combined_name] = df[[ch, pair_ch]].mean(axis=1)
        # Build all combined columns together to avoid repeated frame inserts.
        combined_df = pd.DataFrame(combined, index=df.index)
        original_channels = [ch for ch in channels if ch.endswith('2') or ch.endswith('3')]
        retained = df.drop(columns=original_channels + [ch for ch in combined if ch in df.columns])
        df = pd.concat([retained, combined_df], axis=1)
        return df, list(combined)
    else:
        return df, channels

def get_channel_adjacency():
    """
    Get the channel adjacency matrix for the specified MEG type.
    """
    #neighbor_name = mne.channels.get_builtin_ch_adjacencies(descriptions=False)
    #print(neighbor_name)
    # NOTE: Use 'neuromag306cmb' for combined gradiometers, or 'neuromag306mag' for magnetometers only, or 'neuromag306planar' for separated gradiometers only.
    neighbor_name = 'neuromag306mag'
    ch_adjacency, ch_names = mne.channels.read_ch_adjacency(neighbor_name)
    return ch_adjacency, ch_names

def load_data(datafile):
    df = pd.read_csv(datafile, sep='\t', index_col=0)
    df.drop(columns=['task', 'row'], inplace=True, errors='ignore')  # Drop 'task' and 'row' columns if they exist
    if 'phase' in df.columns:
        df.rename(columns={'phase': 'session'}, inplace=True)

    if 'Age0' in df.columns and 'deltaAge' in df.columns:
        df.rename(columns={'Age0': 'A0', 'deltaAge': 'dA'}, inplace=True)
    return df

def get_channels_names(df):
    # Get the list of channel names from the dataframe columns, excluding 'subject', 'session', 'A0', and 'dA'
    channels = [col for col in df.columns if (col not in ['subject', 'session', 'A0', 'dA'] and 'MEG' in col)]
    return channels

def find_missing_permutations(parameter):
    """Identify missing, unreadable, or incomplete permutation results."""
    permutations_dir = SAVE_DIR / parameter / "permutations"
    if not permutations_dir.exists():
        return list(range(N_PERM))

    channels = np.load(SAVE_DIR / parameter / 'channels.npy').tolist()
    missing = []
    for p in range(N_PERM):
        perm_file = permutations_dir / f"perm_{p:05d}.npy"
        if not perm_file.exists():
            missing.append(p)
            continue
        try:
            result = np.load(perm_file, allow_pickle=True).item()
            if result['channels'] != channels:
                raise ValueError("Channel order does not match this analysis.")
            for stat in ('chisq', 'chisq_p', 'f', 'f_p'):
                values = np.asarray(result[stat], dtype=float)
                if values.shape != (len(channels),):
                    raise ValueError(f"Incomplete {stat} array.")
                if stat in ('chisq', 'f') and not np.isfinite(values).all():
                    raise ValueError(f"Nonfinite {stat} statistics.")
        except Exception as exc:
            print(f"Invalid permutation result {perm_file}: {exc}; scheduling again.")
            missing.append(p)
    return missing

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

def _fit_lme(
    data: pd.DataFrame,
    parameter: str,
    covariates: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare age-by-sex and sex-only random-intercept models."""

    model_columns = ["subject", parameter, "A0", "dA"]
    if covariates is not None:
        model_columns.extend(covariates)

    model_data = data[model_columns].copy()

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
    channel: str,
    covariates: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit both model comparisons and label the sensor channel."""

    print(f"Fitting observed model for {channel!r}...")

    chisq_stats, f_stats = _fit_lme(
        df, channel, covariates
    )

    # Add the name of the channel to the results for clarity
    chisq_stats.insert(0, 'channel', channel)
    f_stats.insert(0, 'channel', channel)

    return chisq_stats, f_stats

def run_observed_stats(df, parameter, channels, covariates):
    """
    Compute the observed statistics for each parameter using the original data.
    """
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
    for channel in channels:
        param_df = df[['subject', 'session', 'A0', 'dA', channel] + covariates].copy().dropna()
        complete_subjects = get_complete_subjects(param_df, channel, subject_col="subject", n_sessions=2)

        param_df = param_df[param_df['subject'].isin(complete_subjects)]

        n_subjects = param_df['subject'].nunique()
        n_observations = len(param_df)

        print(f"Computing observed statistics for {channel}...")
        chisq_stats, f_stats = lme_age(param_df, channel, covariates)

        chisq_stats.insert(0, 'Model', chisq_stats.index.astype(str))
        f_stats.insert(0, 'Test', f_stats.index.astype(str))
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

def run_permutation_test(df, parameter, channels, covariates, i_perm, permutation_scheme):
    """
    Run the permutation test for the specified channels and number of permutations.
    """

    swap_flags, permutation_rank = permutation_scheme

    
    stats_this_perm = {
        stat: np.empty(len(channels)) for stat in ['chisq', 'chisq_p', 'f', 'f_p']        
        }
    
    stats_this_perm['channels'] = list(channels)

    for idx, channel in enumerate(channels):

        df_perm = permute_target(
            df,
            target=channel,
            swap_flags=swap_flags,
            permutation_rank=permutation_rank,
            subject_col="subject",
            session_col="session",
        )

        chisq_stats, f_stats = _fit_lme(
            df_perm,
            channel,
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

    # Save channel-wise model-comparison statistics for TFCE postprocessing.
    perm_file = SAVE_DIR / parameter / "permutations" / f"perm_{i_perm:05d}.npy"
    perm_file.parent.mkdir(parents=True, exist_ok=True)
    # Publish only complete files; an interrupted write stays under a temporary name.
    import os
    import tempfile
    with tempfile.NamedTemporaryFile(
        dir=perm_file.parent, prefix=f'.{perm_file.stem}_', suffix='.tmp', delete=False
    ) as handle:
        temporary_file = Path(handle.name)
        try:
            np.save(handle, stats_this_perm)
        except BaseException:
            temporary_file.unlink(missing_ok=True)
            raise
    try:
        os.replace(temporary_file, perm_file)
    finally:
        temporary_file.unlink(missing_ok=True)


def run_chunk(data, parameter, channels, covariates, permutations, scheme):
    """Run permutations sequentially, keeping successes if another fit fails."""
    import traceback
    from submitit.core.utils import UncompletedJobError

    failed = []
    for p in permutations:
        try:
            # permute_target and _fit_lme copy their data before modifying it.
            run_permutation_test(data, parameter, channels, covariates, p, scheme[p])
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


def send_to_cluster(data: pd.DataFrame, parameter, channels, covariates, missing,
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
                    channels,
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


if __name__ == "__main__":
    main()
