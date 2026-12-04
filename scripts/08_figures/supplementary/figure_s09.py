"""Render Supplementary Figure S09 from local source data and fsaverage assets.

Derived from source/supp_figure09_script.py using Figure 04's local-data workflow.
Show low-alpha power/frequency, low-beta power, high-beta power/frequency.
Read three figure_s09_*.tsv files in data/figure_source_data/supplementary/ and
shared fsaverage assets in data/freesurfer_files/fsaverage/. Preserve the reference
brain-map masks, F-derived Z values, age tertiles, observed model outcomes,
paired trajectories and sample-SD SEM of within-participant change. Annotations
use the full-precision corrected statistics saved with the residualised model
inputs; annotation thresholds are selected before rounding.
No external analysis files, model fits or corrections are accessed or rerun.

Run from the repository root:
    python scripts/08_figures/supplementary/figure_s09.py

Save results/figures/supplementary/Figure_S09.png at 300 dpi using Nimbus Sans.
Panel PNGs are temporary. Rendering requires MNE's 3D backend, nibabel, NumPy,
pandas and Matplotlib; a display or a headless 3D rendering setup is needed.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from functools import lru_cache
from tempfile import TemporaryDirectory
import pandas as pd
import numpy as np
from mne.viz import Brain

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

REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_DATA_DIR = REPOSITORY_ROOT / "data/figure_source_data/supplementary"
FREESURFER_DIR = REPOSITORY_ROOT / "data/freesurfer_files"
FIGURE_PATH = REPOSITORY_ROOT / "results/figures/supplementary/Figure_S09.png"
PARAMETERS = [
    'low_alpha_band_power', 'low_alpha_peak_frequency', 'low_beta_band_power',
    'high_beta_band_power', 'high_beta_peak_frequency',
]
BAND_LABELS = {
    'low_alpha': 'Low Alpha (8-10 Hz)',
    'low_beta': 'Low Beta (12-20 Hz)',
    'high_beta': 'High Beta (20-30 Hz)',
}
SOURCE_FILES = {
    "parcels": ("figure_s09_parcel_statistics.tsv",
                ("parameter", "parcel", "hemisphere", "z_stat", "corrected_p")),
    "averages": ("figure_s09_parcel_averages.tsv",
                 ("parameter", "subject", "session", "sex", "A0", "age_group", "parcel_average")),
    "effects": ("figure_s09_age_effect_statistics.tsv",
                ("parameter", "effect", "t_stat", "corrected_p", "annotation")),
}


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
    """Validate local inputs, render both panels and save the combined figure."""
    for kind in SOURCE_FILES:
        load_source_table(kind)
    for hemi in ("lh", "rh"):
        for relative in (f"surf/{hemi}.inflated", f"surf/{hemi}.curv",
                         f"label/{hemi}.aparc_sub.annot"):
            path = FREESURFER_DIR / "fsaverage" / relative
            if not path.is_file():
                raise FileNotFoundError(path)
    FIGURE_PATH.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="camcan_figure_s09_") as temporary:
        left = Path(temporary) / "left.png"
        right = Path(temporary) / "right.png"
        plot_left_panel(left)
        plot_right_panel(right)
        combine_both_panels(left, right, FIGURE_PATH, show=False)
    print(f"Saved {FIGURE_PATH}")
    return FIGURE_PATH


def combine_both_panels(left_file, right_file, output_file=FIGURE_PATH, *, show=False):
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


@lru_cache(maxsize=3)
def load_source_table(kind):
    """Read and validate a prepared table without using recorded external paths."""
    filename, required = SOURCE_FILES[kind]
    path = SOURCE_DATA_DIR / filename
    table = pd.read_csv(path, sep="\t", dtype={"subject": str})
    missing = set(required).difference(table.columns)
    if missing or table.empty:
        raise ValueError(f"{path}: empty table or missing columns {sorted(missing)}")
    if not set(PARAMETERS).issubset(table["parameter"].dropna().unique()):
        raise ValueError(f"{path}: missing one or more Figure S09 parameters")
    return table


def load_plot_data(parameter):
    """Use saved model outcomes and age groups; do not recompute tertiles."""
    table = load_source_table("averages")
    data = table.loc[table["parameter"] == parameter].copy()
    keys = ["subject", "session"]
    if data[keys + ["A0", "sex", "age_group"]].isna().any().any():
        raise ValueError(f"{parameter}: missing identifiers, baseline age, sex or age group")
    if data.duplicated(keys).any() or not data["session"].isin(SESSIONS).all():
        raise ValueError(f"{parameter}: duplicate observations or unexpected sessions")
    if not data["age_group"].isin(AGE_GROUPS).all():
        raise ValueError(f"{parameter}: unexpected age-group labels")
    if (data.groupby("subject")[["A0", "sex", "age_group"]].nunique() > 1).any().any():
        raise ValueError(f"{parameter}: inconsistent participant-level information")
    data["age_group"] = pd.Categorical(data["age_group"], categories=AGE_GROUPS, ordered=True)
    return data



def significant_age_effects(parameter):
    """Read annotations derived from the full-precision saved residualised statistics."""
    table = load_source_table("effects")
    data = table.loc[table["parameter"] == parameter].copy()
    effects = ("A0", "dA", "A0:dA")
    if data["effect"].duplicated().any() or set(data["effect"]) != set(effects):
        raise ValueError(f"{parameter}: expected exactly one row for each age effect")
    data = data.set_index("effect").loc[list(effects)]
    if (not np.isfinite(data[["t_stat", "corrected_p"]].to_numpy()).all()
            or not data["corrected_p"].between(0, 1).all()):
        raise ValueError(f"{parameter}: invalid age-effect statistics")
    selected = data.loc[data["corrected_p"] < 0.05, "annotation"].fillna("")
    if selected.str.strip().eq("").any():
        raise ValueError(f"{parameter}: missing annotation for a significant age effect")
    return "\n".join(selected)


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


def plot_right_panel(output_path):
    """Plot observed parcel-average means by baseline-age tertile and session."""
    fig = plt.figure(figsize=(7.2 * WIDTH_FRACTIONS[1], HEIGHT), constrained_layout=True)
    fig.get_layout_engine().set(
        w_pad=0.02, h_pad=PANEL_VERTICAL_PAD, wspace=0.01,
        rect=(0, RIGHT_PANEL_BOTTOM_PAD / HEIGHT,
              1 - RIGHT_PANEL_RIGHT_PAD / fig.get_figwidth(),
              1 - (RIGHT_PANEL_TOP_PAD + RIGHT_PANEL_BOTTOM_PAD) / HEIGHT),
    )
    # Each subband has a title row followed by its power/frequency plots.
    grid = fig.add_gridspec(6, 2, height_ratios=[0.15, 1, 0.15, 1, 0.15, 1])
    axs = np.asarray([[fig.add_subplot(grid[row, col]) for col in range(2)]
                      for row in (1, 3, 5)])
    for row, title in ((0, BAND_LABELS['low_alpha']),
                       (2, BAND_LABELS['low_beta']),
                       (4, BAND_LABELS['high_beta'])):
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
    legend_handles = None
    panel_positions = {
        'low_alpha_band_power': (0, 0),
        'low_alpha_peak_frequency': (0, 1),
        'low_beta_band_power': (1, 0),
        'high_beta_band_power': (2, 0),
        'high_beta_peak_frequency': (2, 1),
    }
    # Low-beta peak frequency is omitted; use its slot for the legend.
    axs[1, 1].set_axis_off()
    for parameter in PARAMETERS:
        ax = axs[panel_positions[parameter]]
        data = load_plot_data(parameter)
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
        ylabel = 'Frequency (Hz)' if 'frequency' in parameter else 'Power (a.u.)'
        ax.set_ylabel(ylabel, fontsize=9)
        if parameter == 'low_alpha_peak_frequency':
            ax.set_ylim(bottom=8)
        elif parameter == 'high_beta_peak_frequency':
            ax.set_ylim(bottom=20)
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
    if legend_handles is not None:
        axs[1, 1].legend(*legend_handles, loc='center', ncol=1,
                         fontsize=7, frameon=False, handlelength=1.2)
    # Preserve the panel's physical size so 10-point titles remain 10-point
    # when combined at 55%/45% of the 7.2-inch-wide final canvas.
    fig.savefig(output_path, dpi=300, bbox_inches=None)
    plt.close(fig)






def plot_left_panel(output_path):
    # Create Supplementary Figure 9 left panel: Source-level age effects from F-statistics
    # Fixed equal cells prevent long row titles from shrinking individual views.
    fig = plt.figure(figsize=(7.2*WIDTH_FRACTIONS[0], HEIGHT), layout='none')
    gs = fig.add_gridspec(len(PARAMETERS), 4, width_ratios=[1, 1, 1, 1],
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
        plot_clusters_on_brain(parameter, FREESURFER_DIR, axs_dict=axs_dict[parameter])
        band = parameter.rsplit('_band_power', 1)[0] if parameter.endswith('_band_power') else parameter.rsplit('_peak_frequency', 1)[0]
        measure = 'Power' if parameter.endswith('_band_power') else 'Peak Frequency'
        band_name, frequency_range = BAND_LABELS[band].split(' (', 1)
        title = f'{band_name} {measure} ({frequency_range}'
        axs_dict[parameter]['brain_left_medial'].set_title(title, fontsize=10, fontweight='bold', loc='left') 

    # Preserve the panel's physical size so 10-point titles remain 10-point
    # when combined at 55%/45% of the 7.2-inch-wide final canvas.
    fig.savefig(output_path, dpi=300, bbox_inches=None)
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





def plot_clusters_on_brain(parameter, freesurfer_dir, axs_dict=None):
    """Map saved unmasked Z statistics using the original corrected-p threshold."""
    if axs_dict is None:
        raise ValueError("axs_dict must be provided for plotting.")
    table = load_source_table("parcels")
    stats_df = table.loc[table["parameter"] == parameter].copy()
    if stats_df["parcel"].isna().any() or stats_df["parcel"].duplicated().any():
        raise ValueError(f"{parameter}: missing or duplicate parcel labels")
    if not np.isfinite(stats_df["z_stat"]).all():
        raise ValueError(f"{parameter}: nonfinite saved Z statistics")
    p = stats_df["corrected_p"].dropna()
    if not np.isfinite(p).all() or not p.between(0, 1).all():
        raise ValueError(f"{parameter}: invalid corrected parcel p-values")
    vtx_data_lh, _ = get_stat_data('lh', freesurfer_dir, stats_df, 'z_stat', 'corrected_p')
    vtx_data_rh, _ = get_stat_data('rh', freesurfer_dir, stats_df, 'z_stat', 'corrected_p')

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
