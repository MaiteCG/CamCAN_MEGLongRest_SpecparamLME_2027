"""Export topographies and bar-plot data for Supplementary Figure S08.

Derived from sens/supp_figure07_R1_script.py. Display age-related results for
combined planar gradiometers: exponent, alpha power/frequency and beta
power/frequency. Retain the saved correction families, significant-sensor
selection, F-weighted residualised model outcomes and complete participant pairs.
Restore raw baseline age from averaged_data.tsv and preserve per-parameter
age tertiles. Both session bars use SEM(P5 - P2), with sample SD (ddof=1).

Export sensor statistics/positions, paired outcomes/age groups, bar summaries
and corrected age-effect statistics to data/figure_source_data/supplementary/.
No models, permutations or corrections are rerun. Existing exports are replaced.

Run from the repository root:
    python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s08_source_data.py
Use --topo-dir, --average-dir or --output-dir to override the configured paths.
"""

import argparse
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy import stats


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
STATS_DIR = Path(
    "/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/"
    "aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm/stats"
)
TOPO_DIR = STATS_DIR / "topo/lmeF_tfce_finley_2betas_10000rand"
BARPLOT_ANALYSIS_DIR = (
    STATS_DIR / "topoavg/lme_sexint_resid_maxT_finley_2betas_10000rand"
    / "mcc_tfce_f_stats_allpar_p0.05_f_w"
)
OUTPUT_DIR = REPOSITORY_ROOT / "data/figure_source_data/supplementary"
PARAMETERS = ("exponent", "alpha_band_power", "alpha_peak_freq",
              "beta_band_power", "beta_peak_freq")
AGE_GROUPS = ("Young", "Middle", "Old")
SESSIONS = ("P2", "P5")
AGE_EFFECTS = ("A0", "dA", "A0:dA")
MIN_SUBJECTS, P_THRESHOLD = 70, 0.05
TOPO_STATS_FILE = "corrected_tfce_f_stats_allparams.tsv"


def f_to_z(f_stat, dfn, dfd, two_tailed=True):
    """Match Figure 04: z = norm.isf(F.sf(F, ndf, ddf) / 2)."""
    p_value = stats.f.sf(f_stat, dfn, dfd)
    tail_p = p_value / 2 if two_tailed else p_value
    return stats.norm.isf(np.maximum(tail_p, np.finfo(float).tiny))


def load_topography(parameter, topo_dir=TOPO_DIR):
    """Read omnibus sensor results and retain the original F-to-Z and TFCE mask."""
    path = Path(topo_dir) / parameter / TOPO_STATS_FILE
    table = pd.read_csv(path, sep='\t', float_precision='round_trip').set_index('channel', verify_integrity=True)
    if table.index.hasnans or table.empty:
        raise ValueError(f'{path}: missing channel labels or empty statistics')
    for column in ('stat', 'ndf', 'ddf', 'Corrected_p', 'n_subjects'):
        table[column] = pd.to_numeric(table[column], errors='raise')
    if not np.isfinite(table['stat']).all() or (table['stat'] < 0).any():
        raise ValueError(f'{path}: F statistics must be finite and nonnegative')
    if (not np.isfinite(table[['ndf', 'ddf']]).all().all()
            or (table[['ndf', 'ddf']] <= 0).any().any()):
        raise ValueError(f'{path}: F degrees of freedom must be finite and positive')
    table['z_stat'] = f_to_z(table['stat'], table['ndf'], table['ddf'])
    p_values = table['Corrected_p'].dropna()
    if not np.isfinite(p_values).all() or not p_values.between(0, 1).all():
        raise ValueError(f'{path}: invalid corrected p-values')
    mask = (table['n_subjects'] >= MIN_SUBJECTS) & (table['Corrected_p'] < P_THRESHOLD)
    return table, mask


def channel_positions(channels):
    """Use the same combined-planar sensor positions as new_lmeF_perm_topo.py."""
    layout = mne.channels.read_layout('Vectorview-mag', scale=True)
    names = [name.replace(' ', '') for name in layout.names]
    mapped = [name.replace(' ', '') for name in channels]
    mapped = [name[:-1] + '1' if name.endswith('X') else name for name in mapped]
    if len(set(mapped)) != len(mapped) or set(mapped) - set(names):
        raise ValueError('Topography channels must map uniquely to Vectorview sensors')
    if any(not name.endswith('X') for name in channels):
        raise ValueError('Figure S08 requires combined gradiometers (MEG...X)')
    positions = layout.pos[[names.index(name) for name in mapped], :2].copy() * 0.21
    return positions - np.array([0.1, 0.09])


def load_plot_data(parameter, topography, mask, analysis_dir=BARPLOT_ANALYSIS_DIR):
    """Load saved model outcomes, restore uncentred ages, and check sensor masks."""
    directory = Path(analysis_dir) / parameter
    selected = pd.read_csv(directory / 'selected_channels.tsv', sep='\t')
    if selected['channel'].isna().any() or selected['channel'].duplicated().any():
        raise ValueError(f'{directory}: missing or duplicate selected sensor labels')
    if set(selected['channel']) != set(topography.index[mask]):
        raise ValueError(f'{parameter}: saved averages use a different sensor mask; '
                         'regenerate the topoavg analysis for the current TFCE results')
    keys = ['subject', 'session']
    outcomes = pd.read_csv(directory / 'lme_input_data.tsv', sep='\t', dtype={'subject': str}, float_precision='round_trip')
    ages = pd.read_csv(directory / 'averaged_data.tsv', sep='\t', dtype={'subject': str}, float_precision='round_trip')
    for frame in (outcomes, ages):
        frame['session'] = frame['session'].astype('string').str.upper()
        if frame[keys].isna().any().any() or frame.duplicated(keys).any():
            raise ValueError(f'{directory}: missing or duplicate subject/session keys')
    if not outcomes['session'].isin(SESSIONS).all():
        raise ValueError(f'{directory}: unexpected model sessions')
    data = outcomes[keys + ['sex', 'sensor_average']].merge(
        ages[keys + ['A0']], on=keys, how='left', validate='one_to_one')
    if data[['subject', 'session', 'sex', 'A0', 'sensor_average']].isna().any().any():
        raise ValueError(f'{directory}: missing model outcome, age, or sex')
    if not np.isfinite(data[['A0', 'sensor_average']].to_numpy(dtype=float)).all():
        raise ValueError(f'{directory}: nonfinite outcome or age')
    if (data.groupby('subject')[['A0', 'sex']].nunique() != 1).any().any():
        raise ValueError(f'{directory}: inconsistent baseline age or sex across sessions')
    if not data.groupby('subject')['session'].agg(set).map(lambda s: s == set(SESSIONS)).all():
        raise ValueError(f'{directory}: model input must contain complete P2/P5 pairs')
    subjects = data.drop_duplicates('subject').set_index('subject')
    subjects['age_group'], boundaries = pd.qcut(
        subjects['A0'], q=3, labels=list(AGE_GROUPS), retbins=True)
    data['age_group'] = data['subject'].map(subjects['age_group'])
    data.attrs['age_boundaries'] = boundaries
    data.attrs['statistics_file'] = directory / 'observed_stats_corrected_p.tsv'
    return data


def significant_age_effects(statistics_file):
    """Format age-effect annotations using saved max-absolute-T p-values."""
    table = pd.read_csv(statistics_file, sep='\t', float_precision='round_trip').set_index('Effect', verify_integrity=True)
    lines = []
    for effect in ('A0', 'dA', 'A0:dA'):
        p_value = float(table.loc[effect, 'Corrected_p'])
        if pd.isna(p_value):
            continue
        if not np.isfinite(p_value) or not 0 <= p_value <= 1:
            raise ValueError(f'{statistics_file}: invalid corrected p for {effect}')
        if p_value >= P_THRESHOLD:
            continue
        t_stat = float(table.loc[effect, 'T-stat'])
        if not np.isfinite(t_stat):
            raise ValueError(f'{statistics_file}: nonfinite T for {effect}')
        if p_value < 0.0001:
            p_label = r'p < $\mathregular{10^{-4}}$'
        elif p_value < 0.001:
            p_label = 'p < .001'
        elif p_value < 0.01:
            p_label = 'p < .01'
        else:
            p_label = 'p < .05'
        lines.append(f'{effect}: T = {t_stat:.2f}, {p_label}')
    return '\n'.join(lines)


def paired_difference_sem(data):
    """Return SEM(P5-P2) within each age tertile using sample SD (ddof=1)."""
    paired = data.pivot(index=['subject', 'age_group'], columns='session',
                        values='sensor_average').reindex(columns=list(SESSIONS))
    paired = paired.replace([np.inf, -np.inf], np.nan).dropna(subset=list(SESSIONS))
    differences = paired[SESSIONS[1]] - paired[SESSIONS[0]]
    return differences.groupby(level='age_group', observed=True).sem(ddof=1).reindex(AGE_GROUPS)


def export_parameter(parameter, topo_dir, average_dir):
    """Return the four source tables while retaining the original paired sample."""
    topography, mask = load_topography(parameter, topo_dir)
    data = load_plot_data(parameter, topography, mask, average_dir)
    directory = Path(average_dir) / parameter
    statistics_file = data.attrs['statistics_file']
    annotations = significant_age_effects(statistics_file)
    effects = pd.read_csv(statistics_file, sep="\t", float_precision="round_trip")
    effects = effects.loc[effects["Effect"].isin(AGE_EFFECTS)].copy()
    if effects["Effect"].duplicated().any() or set(effects["Effect"]) != set(AGE_EFFECTS):
        raise ValueError(f"{statistics_file}: expected one row per age effect")
    effects = effects.set_index("Effect").loc[list(AGE_EFFECTS)].reset_index()
    if not effects["parameter"].eq(parameter).all():
        raise ValueError(f"{statistics_file}: unexpected parameter")
    effects["annotation"] = [
        next((line for line in annotations.splitlines() if line.startswith(effect + ":")), "")
        for effect in effects["Effect"]
    ]
    effects["source_file"] = str(statistics_file)
    positions = channel_positions(topography.index)
    topography["pos_x"], topography["pos_y"] = positions.T
    topography["significant"] = mask
    topography.insert(0, "parameter", parameter)
    topography["source_file"] = str(Path(topo_dir) / parameter / TOPO_STATS_FILE)
    topography = topography.reset_index()
    boundaries = data.attrs["age_boundaries"]
    data = data.copy()
    data.attrs = {}
    data.insert(0, "parameter", parameter)
    for suffix, values in (("lower", boundaries[:-1]), ("upper", boundaries[1:])):
        data[f"age_group_{suffix}"] = data["age_group"].map(dict(zip(AGE_GROUPS, values))).astype(float)
    data["source_file"] = str(directory / "lme_input_data.tsv")
    data["age_source_file"] = str(directory / "averaged_data.tsv")
    means = data.groupby(["age_group", "session"], observed=True)["sensor_average"].mean()
    errors = paired_difference_sem(data)
    summary = []
    for group in AGE_GROUPS:
        n_pairs = data.loc[data["age_group"] == group, "subject"].nunique()
        for session in SESSIONS:
            summary.append({"parameter": parameter, "age_group": group, "session": session,
                            "mean": means.get((group, session), np.nan),
                            "paired_difference_sem": errors.loc[group], "n_pairs": n_pairs})
    print(f"{parameter}: {int(mask.sum())} significant sensors; "
          f"{data['subject'].nunique()} paired subjects")
    return topography, data, pd.DataFrame(summary), effects


def main():
    """Validate all parameters before exporting the four complete source tables."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--topo-dir", type=Path, default=TOPO_DIR)
    parser.add_argument("--average-dir", type=Path, default=BARPLOT_ANALYSIS_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()
    tables = [export_parameter(parameter, args.topo_dir, args.average_dir)
              for parameter in PARAMETERS]
    filenames = ("sensor_statistics", "sensor_averages", "bar_summaries", "age_effect_statistics")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for index, name in enumerate(filenames):
        table = pd.concat([parts[index] for parts in tables], ignore_index=True)
        path = args.output_dir / f"figure_s08_{name}.tsv"
        table.to_csv(path, sep="\t", index=False)
        print(f"Saved {len(table)} rows to {path}")


if __name__ == "__main__":
    main()
