"""
Script for generating Figure 4 with source-level age effects from F-statistics and barplots of the parameters means by age group and session.

Author: Maité Crespo García
Affiliation: MRC Cognition and Brain Sciences Unit, Cambridge, UK
Date: 02-11-2026 (last modified)

"""
from matplotlib import pyplot as plt
from matplotlib.gridspec import GridSpec
from pathlib import Path
import csv
import math
import re
import pandas as pd
import numpy as np
from mne.viz import Brain
import scipy.stats as stats
import sys

# General figure settings
plt.rcParams.update({'font.size': 10})
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
# Render exponents using scaled regular glyphs; Nimbus Sans may lack U+207B.
plt.rcParams.update({
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Nimbus Sans',
    'mathtext.sf': 'Nimbus Sans',
    'mathtext.cal': 'Nimbus Sans',
    'mathtext.it': 'Nimbus Sans:italic',
    'mathtext.bf': 'Nimbus Sans:bold',
})

CODE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CODE_DIR))

RESIDUAL_STATS_FILE = (CODE_DIR / 'source' / 'tables_parcelsavg' / 'age'
                       / 'supp_table14_control_residualized.tsv')

import maipy.mcgdirs as dirs
DATA_DIR = Path(dirs.mysandboxdatadir)

STATS_DIR = DATA_DIR / "BIDS_long_p5_rest_arm1" / "derivatives" / "aperiodic_filt0.1-145Hz_fs300Hz" / "stats" #_trans_z44mm

DERIV_DIR = DATA_DIR / "BIDS_test" / "derivatives"

SAVE_DIR = STATS_DIR / 'parcels' / 'lmeF_clusmass_finley_2betas_10000rand'
FREESURFER_DIR = DERIV_DIR / "freesurf_long"

PARAMETERS = ['exponent', 'alpha_band_power', 'alpha_peak_frequency', 'beta_band_power', 'beta_peak_frequency']


# Match the Main Analysis bar plots in results_lme_parcels.py. Include the
# correction subfolder here if more than one matches the requested parameter.
BARPLOT_ANALYSIS_DIR = (STATS_DIR / 'parcelsavg'
                      / 'lme_sexint_maxT_finley_2betas_10000rand')
AGE_GROUPS = ('Young', 'Middle', 'Old')
SESSIONS = ('P2', 'P5')

WIDTH_FRACTIONS = (0.55, 0.45)  # left panel, right panel
HEIGHT = 5.8
PANEL_VERTICAL_PAD = 0.06  # Equal top/bottom outer padding, in inches.
RIGHT_PANEL_RIGHT_PAD = 0.08  # Additional outer right margin, in inches.
RIGHT_PANEL_TOP_PAD = 0.15  # Additional top margin, in inches.
RIGHT_PANEL_BOTTOM_PAD = 0.08  # Additional bottom margin, in inches.
LEFT_PANEL_BOTTOM = 0.03  # Lower the final brain row towards the Age Group labels.


def main():
    plot_left_panel()
    plot_right_panel()
    combine_both_panels()


def combine_both_panels(left_file='Figure04_R1_left.png',
                        right_file='Figure04_R1_right.png',
                        output_file='Figure04_R1.png', *, show=True):
    """Fit equal-height, undistorted images using WIDTH_FRACTIONS and HEIGHT.

    Newly generated panels retain their full configured canvases,
    so combining them preserves the physical font sizes (including 10-pt titles).
    Legacy tight-cropped inputs are padded to avoid distortion; regenerate both
    panels with this script to ensure the intended final font sizes.
    """
    images = [plt.imread(left_file), plt.imread(right_file)]
    figure_width, figure_height = 7.2, HEIGHT
    width_fractions = WIDTH_FRACTIONS
    slot_widths = [figure_width * fraction for fraction in width_fractions]
    aspect_ratios = [image.shape[1] / image.shape[0] for image in images]
    # A single displayed height must fit both allotted widths and the canvas.
    image_height = min(figure_height, *(width / aspect for width, aspect in
                                        zip(slot_widths, aspect_ratios)))
    bottom = (figure_height - image_height) / 2

    fig = plt.figure(figsize=(figure_width, figure_height),
                     facecolor='white', layout='none')
    try:
        left = 0
        for image, fraction, slot_width, aspect in zip(
                images, width_fractions, slot_widths, aspect_ratios):
            ax = fig.add_axes([left, 0, fraction, 1])
            image_width = image_height * aspect
            padding = (slot_width - image_width) / 2
            ax.imshow(image, aspect='equal', interpolation='none', origin='upper',
                      extent=(padding, padding + image_width,
                              bottom, bottom + image_height))
            ax.set_xlim(0, slot_width)
            ax.set_ylim(0, figure_height)
            ax.set_axis_off()
            left += fraction
        fig.savefig(output_file, dpi=300, bbox_inches=None, facecolor='white')
        if show:
            plt.show()
    finally:
        plt.close(fig)


def load_plot_data(parameter: str) -> pd.DataFrame | None:
    """Join model outcomes to uncentred A0 and assign subject-level tertiles."""
    analysis_dir = BARPLOT_ANALYSIS_DIR
    filename = "lme_input_data.tsv"
    direct = analysis_dir / parameter / filename
    candidates = [direct] if direct.is_file() else sorted(
        analysis_dir.glob(f"*/{parameter}/{filename}")
    )
    if not candidates:
        print(f"Plot input not found for {parameter} under {analysis_dir}.")
        return None
    if len(candidates) > 1:
        raise ValueError(f"Multiple plot inputs for {parameter}; select a correction folder.")
    age_file = candidates[0].with_name("averaged_data.tsv")
    if not age_file.is_file():
        print(f"Age data not found: {age_file}.")
        return None
    keys = ["subject", "session"]
    outcomes = pd.read_csv(candidates[0], sep="\t", dtype={"subject": str})
    ages = pd.read_csv(age_file, sep="\t", dtype={"subject": str})
    outcomes = outcomes.loc[outcomes["session"].isin(SESSIONS), keys + ["sex", "parcel_average"]]
    ages = ages.loc[ages["session"].isin(SESSIONS), keys + ["A0"]]
    data = outcomes.merge(ages, on=keys, how="left", validate="one_to_one")
    if data[keys + ["A0", "sex"]].isna().any().any():
        raise ValueError(f"Missing subject/session, age or sex for {parameter} plot data.")
    if (data.groupby("subject")[["A0", "sex"]].nunique() > 1).any().any():
        raise ValueError(f"Inconsistent baseline age or sex across sessions for {parameter}.")
    subjects = data.drop_duplicates("subject").set_index("subject")
    subjects["age_group"], boundaries = pd.qcut(
        subjects["A0"], q=3, labels=list(AGE_GROUPS), retbins=True,
    )
    data["age_group"] = data["subject"].map(subjects["age_group"])
    data.attrs["age_boundaries"] = boundaries
    return data



def significant_age_effects(parameter, statistics_file=RESIDUAL_STATS_FILE):
    """Annotate significant age effects from the residualized control table.

    The TSV groups effect rows under parameter headings and stores corrected
    p-values in parentheses. Its rounded statistics are used as reported.
    """
    parameter_label = parameter.replace('_', ' ').title()
    rows = {}
    current_parameter = None
    with Path(statistics_file).open(newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            effect = row['Parameter / Effect'].strip()
            if not row['T-statistic (df)'].strip():
                current_parameter = effect
            elif current_parameter == parameter_label:
                if effect in rows:
                    raise ValueError(f'{statistics_file}: duplicate {parameter_label}/{effect}.')
                rows[effect] = row
    lines = []
    for effect in ('A0', 'dA', 'A0:dA'):
        if effect not in rows:
            raise ValueError(f'{statistics_file}: missing {parameter_label}/{effect}.')
        row = rows[effect]
        match = re.fullmatch(r'.*\(([^()]*)\)\s*', row['P-value uncorrected (corrected)'])
        if match is None:
            raise ValueError(f'{statistics_file}: missing corrected p for {parameter_label}/{effect}.')
        p_value = float(match.group(1))
        if not math.isfinite(p_value) or not 0 <= p_value <= 1:
            raise ValueError(f'{statistics_file}: invalid corrected p for {parameter_label}/{effect}.')
        if p_value >= 0.05:
            continue
        t_stat = float(row['T-statistic (df)'].split('(', 1)[0])
        if not math.isfinite(t_stat):
            raise ValueError(f'{statistics_file}: nonfinite T statistic for {parameter_label}/{effect}.')
        thresholds = (0.05, 0.01, 0.001, 0.0001, 0.00001, 0.000001)
        threshold = min(value for value in thresholds if p_value < value)
        threshold_label = r'$\mathregular{10^{-4}}$' if threshold == 0.0001 else f'{threshold:.6f}'.rstrip('0')
        lines.append(f'{effect}: T = {t_stat:.2f}, p < {threshold_label}')
    return '\n'.join(lines)


def paired_difference_sem(data):
    """Return SEM(P5 - P2) across complete subject pairs within each age group.

    Use the sample standard deviation (ddof=1) divided by sqrt(n_pairs).
    Groups with fewer than two complete pairs have undefined SEM (NaN).
    """
    paired = data.pivot(
        index=['subject', 'age_group'], columns='session', values='parcel_average',
    ).reindex(columns=list(SESSIONS))
    paired = paired.replace([np.inf, -np.inf], np.nan).dropna(subset=list(SESSIONS))
    differences = paired[SESSIONS[1]] - paired[SESSIONS[0]]
    return differences.groupby(level='age_group', observed=True).sem(ddof=1).reindex(AGE_GROUPS)


def plot_right_panel():
    """Plot observed parcel-average means by baseline-age tertile and session."""
    fig = plt.figure(figsize=(7.2 * WIDTH_FRACTIONS[1], HEIGHT), constrained_layout=True)
    fig.get_layout_engine().set(
        w_pad=0.02, h_pad=PANEL_VERTICAL_PAD, wspace=0.01,
        rect=(0, RIGHT_PANEL_BOTTOM_PAD / HEIGHT,
              1 - RIGHT_PANEL_RIGHT_PAD / fig.get_figwidth(),
              1 - (RIGHT_PANEL_TOP_PAD + RIGHT_PANEL_BOTTOM_PAD) / HEIGHT),
    )
    # A shared grid keeps column widths identical across all three plot rows.
    grid = fig.add_gridspec(5, 2, height_ratios=[1, 0.15, 1, 0.15, 1])
    axs = np.asarray([[fig.add_subplot(grid[row, col]) for col in range(2)]
                      for row in (0, 2, 4)])
    for row, title in ((1, 'Alpha (8-12 Hz)'), (3, 'Beta (12-30 Hz)')):
        title_ax = fig.add_subplot(grid[row, :])
        title_ax.set_axis_off()
        title_ax.annotate(title, xy=(0.5, 0.5),
                          xycoords=('figure fraction', 'axes fraction'),
                          ha='center', va='center', fontsize=10, fontweight='bold')
    positions = np.arange(len(AGE_GROUPS))
    width = 0.35
    age_group_colors = {
        'Young': 'dimgray',
        'Middle': 'dodgerblue',
        'Old': 'darkorange',
    }
    session_labels = {'P2': 'Phase 2', 'P5': 'Phase 5'}
    alpha_data = None
    legend_handles = None
    # Exponent occupies the top left; power/frequency share each band row.
    panel_positions = {
        'exponent': (0, 0),
        'alpha_band_power': (1, 0),
        'alpha_peak_frequency': (1, 1),
        'beta_band_power': (2, 0),
        'beta_peak_frequency': (2, 1),
    }
    axs[0, 1].set_axis_off()
    for parameter in PARAMETERS:
        ax = axs[panel_positions[parameter]]
        data = load_plot_data(parameter)
        if parameter == 'exponent':
            ax.set_title('Exponent', fontsize=10, fontweight='bold')
        if data is None or data.empty:
            ax.text(0.5, 0.5, 'No plot data', ha='center', va='center',
                    transform=ax.transAxes, fontsize=7)
            ax.set_axis_off()
            continue
        means = data.groupby(['age_group', 'session'], observed=True)['parcel_average'].mean()
        # Both session bars use the age group's SEM of within-subject change.
        errors = paired_difference_sem(data).to_numpy()
        for index, session in enumerate(SESSIONS):
            heights = [means.get((group, session), np.nan) for group in AGE_GROUPS]
            ax.bar(positions + (index - 0.5) * width, heights, width,
                   label=[f'{group} — {session_labels[session]}' for group in AGE_GROUPS],
                   color=[age_group_colors[group] for group in AGE_GROUPS],
                   alpha=0.5 if index == 0 else 1.0,
                   yerr=errors, capsize=2, error_kw={'elinewidth': 0.8, 'capthick': 0.8})
        # Align sessions by subject so each line connects one individual's values.
        for group_index, group in enumerate(AGE_GROUPS):
            paired = data.loc[data['age_group'] == group].pivot(
                index='subject', columns='session', values='parcel_average',
            ).reindex(columns=list(SESSIONS))
            paired = paired.replace([np.inf, -np.inf], np.nan).dropna(subset=list(SESSIONS))
            x = positions[group_index] + (np.arange(len(SESSIONS)) - 0.5) * width
            ax.plot(x, paired.to_numpy().T, color='black', marker=None,
                    linewidth=0.6, alpha=0.2, zorder=3, label='_nolegend_')
        ax.set(xticks=positions, xticklabels=AGE_GROUPS)
        ax.set_xlabel('Age Group' if panel_positions[parameter][0] == 2 else '', fontsize=9)
        ylabel = ('Exponent (a.u.)' if parameter == 'exponent' else
                  'Frequency (Hz)' if 'frequency' in parameter else 'Power (a.u.)')
        ax.set_ylabel(ylabel, fontsize=9)
        if parameter == 'alpha_peak_frequency':
            ax.set_ylim(bottom=8)
        elif parameter == 'beta_peak_frequency':
            ax.set_ylim(bottom=12)
        annotation = significant_age_effects(parameter)
        if annotation:
            # Reserve space above the data for a borderless in-panel text box.
            bottom, top = ax.get_ylim()
            ax.set_ylim(top=top + 0.18 * len(annotation.splitlines()) * (top - bottom))
            # One output pixel at 300 dpi equals 72 / 300 typographic points.
            ax.annotate(annotation, xy=(0.03, 0.97), xycoords='axes fraction',
                        xytext=(72 / 300, -72 / 300), textcoords='offset points',
                        ha='left', va='top', fontsize=6, zorder=5,
                        bbox={'facecolor': 'white', 'edgecolor': 'none', 'alpha': 0.85, 'pad': 2})
        ax.tick_params(axis='both', labelsize=8)
        plt.setp(ax.get_xticklabels(), rotation=0, ha='center')
        legend_handles = ax.get_legend_handles_labels()
        if parameter == 'alpha_peak_frequency':
            alpha_data = data
    if legend_handles is not None:
        axs[0, 1].legend(*legend_handles, loc='center', ncol=1,
                         fontsize=7, frameon=False, handlelength=1.2)
    # Preserve the panel's physical size so 10-point titles remain 10-point
    # when combined at 55%/45% of the 7.2-inch-wide final canvas.
    fig.savefig('Figure04_R1_right.png', dpi=300, bbox_inches=None)
    plt.close(fig)
    if alpha_data is not None:
        plot_alpha_frequency_by_sex(alpha_data)


def plot_alpha_frequency_by_sex(data):
    """Average P2/P5 within subjects, then show sex-specific age-group means."""
    subject_means = data.groupby(
        ['subject', 'age_group', 'sex'], observed=True,
    )['parcel_average'].mean().reset_index()
    means = subject_means.groupby(
        ['age_group', 'sex'], observed=True,
    )['parcel_average'].mean()
    sexes = sorted(data['sex'].unique())
    colors = {'Male': 'lightblue', 'Female': 'pink'}
    positions = np.arange(len(AGE_GROUPS))
    width = 0.35
    fig, ax = plt.subplots(figsize=(4, 3), constrained_layout=True)
    for index, sex in enumerate(sexes):
        heights = [means.get((group, sex), np.nan) for group in AGE_GROUPS]
        x = positions + (index - (len(sexes) - 1) / 2) * width
        bars = ax.bar(x, heights, width=width, color=colors[sex], label=sex)
        for bar, value in zip(bars, heights):
            if np.isfinite(value):
                ax.text(bar.get_x() + bar.get_width() / 2, value / 2,
                        f'{value:.2f}', ha='center', va='center', fontsize=7)
    ax.set(xticks=positions, xticklabels=AGE_GROUPS, xlabel='Baseline age group',
           ylabel='Mean alpha peak frequency (Hz)',
           title='Alpha peak frequency: mean of P2 and P5')
    ax.legend(title='Sex')
    fig.savefig('Figure04_R1_alpha_frequency_by_sex.png', dpi=300, bbox_inches='tight')
    plt.close(fig)


def plot_left_panel():
    # Create Figure 4 Left panel: Source-level age effects from F-statistics
    # Fixed equal cells prevent long row titles from shrinking individual views.
    fig = plt.figure(figsize=(7.2*WIDTH_FRACTIONS[0], HEIGHT), layout='none')
    gs = fig.add_gridspec(5, 4, width_ratios=[1, 1, 1, 1],
                          left=0.05, right=0.95, bottom=LEFT_PANEL_BOTTOM, top=0.94,
                          wspace=0, hspace=0.2)

    axs_dict = {
        parameter: {
            'brain_left_medial': [],
            'brain_left_lateral': [],
            'brain_right_medial': [],
            'brain_right_lateral': [],
            'barplot': []
        } for parameter in PARAMETERS
    }

    for i, parameter in enumerate(PARAMETERS):
        axs_dict[parameter]['brain_left_medial'] = fig.add_subplot(gs[i, 0])
        axs_dict[parameter]['brain_left_lateral'] = fig.add_subplot(gs[i, 1])
        axs_dict[parameter]['brain_right_lateral'] = fig.add_subplot(gs[i, 2])
        axs_dict[parameter]['brain_right_medial'] = fig.add_subplot(gs[i, 3])


    for parameter in PARAMETERS:
        plot_clusters_on_brain(parameter, SAVE_DIR, FREESURFER_DIR, correction_type='tfce', allparams=True, axs_dict=axs_dict[parameter])
        title = f"{parameter.replace('_', ' ').replace('_band', '').title()}"
        if parameter != 'exponent':
            f_band = '8-12 Hz' if 'alpha' in parameter else '12-30 Hz'
            title += f" ({f_band})"
        axs_dict[parameter]['brain_left_medial'].set_title(title, fontsize=10, fontweight='bold', loc='left') 

    # Preserve the panel's physical size so 10-point titles remain 10-point
    # when combined at 55%/45% of the 7.2-inch-wide final canvas.
    fig.savefig('Figure04_R1_left.png', dpi=300, bbox_inches=None)
    plt.close(fig)

# ==============================================================================
def get_stat_data(hemi, freesurfer_dir, stat_df, tcolname, pcolname):
    import nibabel as nib
    # Read the annotation file for the specified hemisphere (fsaverage)
    aparc_file = freesurfer_dir / 'fsaverage' / 'label' / f'{hemi}.aparc_sub.annot'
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

    vtx_data = roi_data[labels]
    vtx_data[labels == -1] = 0

    if np.all(vtx_data == 0):
        vtx_min = 0
    else:
        vtx_min = np.min(vtx_data[np.nonzero(vtx_data)])
    return vtx_data, vtx_min


def f_to_z(f_stat, dfn, dfd, two_tailed=True):
    # 1. Calculate the p-value from the F-distribution
    # sf (survival function) is equivalent to 1 - cdf, which yields the right-tail p-value
    p_value = stats.f.sf(f_stat, dfn, dfd)
    tail_p = p_value / 2 if two_tailed else p_value
    
    # Avoid infinite Z if the tail probability underflows to zero.
    tail_p = np.maximum(tail_p, np.finfo(float).tiny)
    return stats.norm.isf(tail_p)


def plot_clusters_on_brain(parameter, save_dir, freesurfer_dir, correction_type='tfce', allparams=True, axs_dict=None):
    """
    Plot the clusters on brain plots for a given parameter and effect.
    """

    if axs_dict is None:
        raise ValueError("axs_dict must be provided for plotting.")

    if allparams:
        allparams_str = "_allparams"
    else:
        allparams_str = ""

    corrected_observed_stats_file = save_dir / parameter / f"corrected_{correction_type}_f_stats{allparams_str}.tsv"
    stats_df = pd.read_csv(corrected_observed_stats_file, sep='\t')
    
    # Replace '_' with '-' in the parcel names to match the annotation files
    stats_df['parcel'] = stats_df['parcel'].str.replace('_l', '-l').str.replace('_r', '-r')  

    # Compute z-statistics from the F-statistics
    stats_df['z_stat'] = stats_df.apply(lambda row: f_to_z(row['stat'], row['ndf'], row['ddf']), axis=1)
    
    vtx_data_lh, _ = get_stat_data('lh', freesurfer_dir, stats_df, 'z_stat', 'Corrected_p')
    vtx_data_rh, _ = get_stat_data('rh', freesurfer_dir, stats_df, 'z_stat', 'Corrected_p')

    img_left_lateral, img_left_medial, img_right_lateral, img_right_medial = add_vtx_data(vtx_data_lh, vtx_data_rh, freesurfer_dir)

    axs_dict['brain_left_medial'].imshow(img_left_medial)
    tmp=axs_dict['brain_left_medial'].axis('off')

    axs_dict['brain_left_lateral'].imshow(img_left_lateral)
    tmp=axs_dict['brain_left_lateral'].axis('off')

    axs_dict['brain_right_lateral'].imshow(img_right_lateral)
    tmp=axs_dict['brain_right_lateral'].axis('off')

    axs_dict['brain_right_medial'].imshow(img_right_medial)
    tmp=axs_dict['brain_right_medial'].axis('off')


def add_vtx_data(vtx_data_lh, vtx_data_rh, freesurfer_dir):

    if np.all(vtx_data_lh == 0):
        vtx_min_lh = 0
        vtx_max_lh = 0
    else:
        mask = (vtx_data_lh != 0) & np.isfinite(vtx_data_lh)
        vtx_min_lh = np.min(vtx_data_lh[mask]) if mask.any() else np.nan
        vtx_max_lh = np.max(vtx_data_lh[mask]) if mask.any() else np.nan

    if np.all(vtx_data_rh == 0):
        vtx_min_rh = 0
        vtx_max_rh = 0
    else:
        mask = (vtx_data_rh != 0) & np.isfinite(vtx_data_rh)
        vtx_min_rh = np.min(vtx_data_rh[mask]) if mask.any() else np.nan
        vtx_max_rh = np.max(vtx_data_rh[mask]) if mask.any() else np.nan

    height = 0.2
    colorbar_kwargs = dict(
        label_font_size=int(8/height), 
        font_family='arial',
        title='z-statistic', 
        bold=True,
        title_font_size=int(8/height), 
        height=height, 
        n_labels=3,
        fmt='%.1f',
        position_y=-0.02,
        unconstrained_font_size=True)

    for hemi in ['lh', 'rh']:
        if hemi == 'lh':
            vtx_data = vtx_data_lh
            vtx_min = vtx_min_lh
            vtx_max = vtx_max_lh
        else:
            vtx_data = vtx_data_rh
            vtx_min = vtx_min_rh
            vtx_max = vtx_max_rh

        vtx_min = min([vtx_min_lh, vtx_min_rh])
        vtx_max = max(vtx_max_lh, vtx_max_rh)

        for view in ['lateral', 'medial']:
            if hemi == 'rh' and view == 'medial':
                colorbar = True
            else:
                colorbar = False

            brain = Brain('fsaverage', hemi, 'inflated', subjects_dir=freesurfer_dir, cortex='low_contrast', background='white', views=view)
            if vtx_min < 0 and vtx_max > 0:
                brain.add_data(vtx_data, colormap='coolwarm', alpha=1, fmid=0, colorbar=colorbar)
            elif vtx_min >= 0 and vtx_max > 0:
                print(f"vtx_min: {vtx_min}, vtx_max: {vtx_max}")
                brain.add_data(vtx_data, colormap='Reds', alpha=1, fmin=vtx_min,
                fmid=(vtx_min + vtx_max) / 2, fmax=vtx_max, colorbar=colorbar, colorbar_kwargs=colorbar_kwargs)

            elif vtx_min < 0 and vtx_max <= 0:
                brain.add_data(vtx_data, colormap='Blues_r', alpha=1, fmax=vtx_max, colorbar=colorbar)
            
            img = brain.screenshot()
            brain.close()
            if hemi == 'lh' and view == 'lateral':
                img_left_lateral = img
            elif hemi == 'lh' and view == 'medial':
                img_left_medial = img
            elif hemi == 'rh' and view == 'lateral':
                img_right_lateral = img
            elif hemi == 'rh' and view == 'medial':
                img_right_medial = img
    
    return img_left_lateral, img_left_medial, img_right_lateral, img_right_medial


if __name__ == "__main__":
    main()