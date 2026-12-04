"""Plot Supplementary Figure S08 from repository source data only.

Derived from sens/supp_figure07_R1_script.py: topographies and bar plots of
age-related results for combined gradiometers, showing exponent, alpha
power/frequency and beta power/frequency. Retain the original two-panel layout,
saved F-derived Z values and TFCE significance masks, F-weighted model outcomes,
per-parameter age tertiles, paired trajectories, session means and SEM(P5-P2).
Age-effect annotations use saved max-absolute-T-corrected p-values.

Read the four figure_s08_*.tsv exports in data/figure_source_data/supplementary/.
No external analysis files are accessed; models and corrections are not rerun.
Save results/figures/supplementary/Figure_S08.png at 300 dpi. Panel PNGs are
temporary. Requires Matplotlib, MNE, NumPy and pandas.

Run from the repository root:
    python scripts/08_figures/supplementary/figure_s08.py
Use --source-dir or --output-dir to override repository defaults.
"""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import mne
import numpy as np
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_DIR = REPOSITORY_ROOT / "data/figure_source_data/supplementary"
OUTPUT_DIR = REPOSITORY_ROOT / "results/figures/supplementary"
PARAMETERS = ['exponent', 'alpha_band_power', 'alpha_peak_freq',
              'beta_band_power', 'beta_peak_freq']
PANEL_POSITIONS = {
    'exponent': (0, 0), 'alpha_band_power': (1, 0), 'alpha_peak_freq': (1, 1),
    'beta_band_power': (2, 0), 'beta_peak_freq': (2, 1),
}
PARAMETER_LABELS = {
    'exponent': 'Exponent', 'alpha_band_power': 'Alpha power\n(8-12 Hz)',
    'alpha_peak_freq': 'Alpha frequency\n(8-12 Hz)',
    'beta_band_power': 'Beta power\n(12-30 Hz)',
    'beta_peak_freq': 'Beta frequency\n(12-30 Hz)',
}
AGE_GROUPS = ('Young', 'Middle', 'Old')
SESSIONS = ('P2', 'P5')
AGE_COLORS = {'Young': 'dimgray', 'Middle': 'dodgerblue', 'Old': 'darkorange'}
WIDTH_FRACTIONS = (0.55, 0.45)
FIGURE_WIDTH, HEIGHT, DPI = 7.2, 5.8, 300
MIN_SUBJECTS, P_THRESHOLD = 70, 0.05
LEFT_FILENAME = 'Figure_S08_left.png'
RIGHT_FILENAME = 'Figure_S08_right.png'
FIGURE_FILENAME = 'Figure_S08.png'

plt.rcParams.update({
    'font.size': 10,
    # Use scaled regular glyphs for scientific notation, as in Figure 04.
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Nimbus Sans',
    'mathtext.sf': 'Nimbus Sans',
    'mathtext.cal': 'Nimbus Sans',
    'mathtext.it': 'Nimbus Sans:italic',
    'mathtext.bf': 'Nimbus Sans:bold',
})


plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]


def load_source_tables(source_dir):
    """Load self-contained source tables and reject incomplete parameter sets."""
    columns = {
        "sensor_statistics": {"parameter", "channel", "pos_x", "pos_y", "z_stat", "Corrected_p", "n_subjects", "significant"},
        "sensor_averages": {"parameter", "subject", "session", "sex", "A0", "age_group", "sensor_average"},
        "bar_summaries": {"parameter", "age_group", "session", "mean", "paired_difference_sem", "n_pairs"},
        "age_effect_statistics": {"parameter", "Effect", "T-stat", "Corrected_p", "annotation"},
    }
    tables = {}
    for name, required in columns.items():
        path = Path(source_dir) / f"figure_s08_{name}.tsv"
        table = pd.read_csv(path, sep="\t", dtype={"subject": str}, float_precision="round_trip")
        missing = required.difference(table.columns)
        if missing or table.empty:
            raise ValueError(f"{path}: empty data or missing columns {sorted(missing)}")
        if set(table["parameter"]) != set(PARAMETERS):
            raise ValueError(f"{path}: unexpected parameter set")
        tables[name] = table
    return tables


def load_topography(parameter, tables):
    """Read saved positions, Z values and the original corrected significance mask."""
    table = tables["sensor_statistics"]
    table = table.loc[table["parameter"] == parameter].set_index("channel", verify_integrity=True)
    if table.index.hasnans or any(not name.endswith("X") for name in table.index):
        raise ValueError(f"{parameter}: expected combined gradiometer labels")
    if not np.isfinite(table[["pos_x", "pos_y", "z_stat"]]).all().all():
        raise ValueError(f"{parameter}: invalid positions or Z statistics")
    if table["significant"].dtype != bool:
        raise ValueError(f"{parameter}: significant must be boolean")
    mask = table["significant"]
    expected = (table["n_subjects"] >= MIN_SUBJECTS) & (table["Corrected_p"] < P_THRESHOLD)
    if not mask.equals(expected):
        raise ValueError(f"{parameter}: saved mask conflicts with corrected p-values")
    return table, mask


def load_plot_data(parameter, tables):
    """Read prepared participant pairs without recomputing their age groups."""
    data = tables["sensor_averages"]
    data = data.loc[data["parameter"] == parameter].copy()
    keys = ["subject", "session"]
    if data[keys + ["sex", "A0", "age_group", "sensor_average"]].isna().any().any():
        raise ValueError(f"{parameter}: missing paired data")
    if data.duplicated(keys).any() or not data["session"].isin(SESSIONS).all():
        raise ValueError(f"{parameter}: duplicate pairs or unexpected sessions")
    if not data["age_group"].isin(AGE_GROUPS).all():
        raise ValueError(f"{parameter}: unexpected age groups")
    if not np.isfinite(data[["A0", "sensor_average"]]).all().all():
        raise ValueError(f"{parameter}: nonfinite data")
    if (data.groupby("subject")[["A0", "sex", "age_group"]].nunique() != 1).any().any():
        raise ValueError(f"{parameter}: inconsistent participant information")
    if not data.groupby("subject")["session"].agg(set).map(lambda s: s == set(SESSIONS)).all():
        raise ValueError(f"{parameter}: incomplete P2/P5 pairs")
    data["age_group"] = pd.Categorical(data["age_group"], categories=AGE_GROUPS, ordered=True)
    return data


def significant_age_effects(parameter, tables):
    """Use prepared annotation strings and the saved corrected age-effect p-values."""
    table = tables["age_effect_statistics"]
    table = table.loc[table["parameter"] == parameter].set_index("Effect", verify_integrity=True)
    effects = ("A0", "dA", "A0:dA")
    if set(table.index) != set(effects):
        raise ValueError(f"{parameter}: expected three age effects")
    table = table.loc[list(effects)]
    if not np.isfinite(table[["T-stat", "Corrected_p"]]).all().all() or not table["Corrected_p"].between(0, 1).all():
        raise ValueError(f"{parameter}: invalid age-effect statistics")
    selected = table.loc[table["Corrected_p"] < P_THRESHOLD, "annotation"].fillna("")
    if selected.str.strip().eq("").any():
        raise ValueError(f"{parameter}: missing significant age-effect annotation")
    return "\n".join(selected)


def load_bar_summary(parameter, tables):
    """Read session means and the common paired-change SEM for both bars."""
    table = tables["bar_summaries"]
    table = table.loc[table["parameter"] == parameter].copy()
    if table.duplicated(["age_group", "session"]).any():
        raise ValueError(f"{parameter}: duplicate bar summaries")
    expected = {(group, session) for group in AGE_GROUPS for session in SESSIONS}
    if set(zip(table["age_group"], table["session"])) != expected:
        raise ValueError(f"{parameter}: missing or unexpected bars")
    if not np.isfinite(table[["mean", "paired_difference_sem"]]).all().all():
        raise ValueError(f"{parameter}: invalid means or SEM")
    if (table["paired_difference_sem"] < 0).any() or (table["n_pairs"] < 2).any():
        raise ValueError(f"{parameter}: invalid SEM or pair counts")
    if (table.groupby("age_group")[["paired_difference_sem", "n_pairs"]].nunique() != 1).any().any():
        raise ValueError(f"{parameter}: sessions must share paired-change SEM and counts")
    return table


def plot_left_panel(topographies, output_file):
    """Display F-derived z, retaining the saved TFCE significance mask."""
    fig = plt.figure(figsize=(FIGURE_WIDTH * WIDTH_FRACTIONS[0], HEIGHT), layout='none')
    grid = fig.add_gridspec(3, 2, left=0.04, right=0.92, bottom=0.06, top=0.91,
                            wspace=0.40, hspace=0.55)
    fig.text(0.04, 0.97, 'A', fontweight='bold', fontsize=12)
    fig.text(0.53, 0.97, 'TFCE-corrected z statistics', ha='center', fontsize=10)
    note_ax = fig.add_subplot(grid[0, 1])
    note_ax.set_axis_off()
    note_ax.text(0.5, 0.5, 'Combined gradiometers\n\nOnly corrected p < .05\n'
                 '(sensors + parameters)\n\nCircles: significant sensors',
                 ha='center', va='center', fontsize=8)
    for parameter in PARAMETERS:
        ax = fig.add_subplot(grid[PANEL_POSITIONS[parameter]])
        table, mask = topographies[parameter]
        values = table['z_stat'].where(mask, 0).to_numpy()
        vmax = float(values.max()) if mask.any() else 1.0
        image, _ = mne.viz.plot_topomap(
            values, table[["pos_x", "pos_y"]].to_numpy(), ch_type='mag', cmap='Reds',
            vlim=(0, vmax), contours=0, axes=ax, show=False, image_interp='nearest',
            mask=mask.to_numpy(), mask_params=dict(
                marker='o', markerfacecolor='none', markeredgecolor='black',
                linewidth=0, markeredgewidth=0.5, markersize=2.0))
        ax.set_title(PARAMETER_LABELS[parameter], fontsize=9, fontweight='bold', pad=8)
        colorbar = fig.colorbar(image, ax=ax, fraction=0.045, pad=0.04, shrink=0.8)
        colorbar.set_label('z-statistic', fontsize=8, labelpad=2)
        colorbar.locator = MaxNLocator(nbins=3)
        colorbar.update_ticks()
        colorbar.ax.tick_params(labelsize=7, length=2)
        if not mask.any():
            ax.text(0.5, -0.12, 'No significant sensors', transform=ax.transAxes,
                    ha='center', fontsize=7)
    fig.savefig(output_file, dpi=DPI, bbox_inches=None, facecolor='white')
    plt.close(fig)


def plot_right_panel(plot_data, tables, output_file):
    """Match the reference's grouped session means, paired lines and error bars."""
    fig = plt.figure(figsize=(FIGURE_WIDTH * WIDTH_FRACTIONS[1], HEIGHT),
                      constrained_layout=True)
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.06, wspace=0.01,
                                rect=(0, 0.02, 0.97, 0.90))
    fig.text(0.03, 0.97, 'B', fontweight='bold', fontsize=12)
    fig.text(0.55, 0.97, 'Significant-sensor averages', ha='center', fontsize=10)
    grid = fig.add_gridspec(5, 2, height_ratios=[1, 0.15, 1, 0.15, 1])
    axes = np.asarray([[fig.add_subplot(grid[row, col]) for col in range(2)]
                       for row in (0, 2, 4)])
    for row, title in ((1, 'Alpha (8-12 Hz)'), (3, 'Beta (12-30 Hz)')):
        title_ax = fig.add_subplot(grid[row, :])
        title_ax.set_axis_off()
        title_ax.text(0.5, 0.5, title, transform=title_ax.transAxes,
                      ha='center', va='center', fontsize=10, fontweight='bold')
    axes[0, 1].set_axis_off()
    handles = [Patch(facecolor=AGE_COLORS[group], alpha=0.5 if session == 'P2' else 1,
                      label=f'{group} — Phase {session[1:]}')
               for group in AGE_GROUPS for session in SESSIONS]
    axes[0, 1].legend(handles=handles, loc='center', fontsize=7,
                      frameon=False, handlelength=1.2)
    width = 0.35
    positions = np.arange(len(AGE_GROUPS))
    for parameter in PARAMETERS:
        ax = axes[PANEL_POSITIONS[parameter]]
        data = plot_data[parameter]
        summary = load_bar_summary(parameter, tables)
        means = summary.set_index(["age_group", "session"])["mean"]
        errors = summary.drop_duplicates("age_group").set_index("age_group")[
            "paired_difference_sem"].reindex(AGE_GROUPS).to_numpy()
        for index, session in enumerate(SESSIONS):
            heights = [means.get((group, session), np.nan) for group in AGE_GROUPS]
            ax.bar(positions + (index - 0.5) * width, heights, width,
                   color=[AGE_COLORS[group] for group in AGE_GROUPS],
                   alpha=0.5 if index == 0 else 1.0, yerr=errors, capsize=2,
                   error_kw={'elinewidth': 0.8, 'capthick': 0.8})
        for group_index, group in enumerate(AGE_GROUPS):
            paired = data.loc[data['age_group'] == group].pivot(
                index='subject', columns='session', values='sensor_average')
            paired = paired.reindex(columns=list(SESSIONS)).dropna()
            x = positions[group_index] + (np.arange(len(SESSIONS)) - 0.5) * width
            ax.plot(x, paired.to_numpy().T, color='black', linewidth=0.6, alpha=0.2,
                    zorder=3)
        ax.set(xticks=positions, xticklabels=AGE_GROUPS)
        ax.set_xlabel('Age Group' if PANEL_POSITIONS[parameter][0] == 2 else '', fontsize=9)
        ax.set_ylabel('Exponent (a.u.)' if parameter == 'exponent' else
                       'Frequency (Hz)' if 'freq' in parameter else 'Power (a.u.)', fontsize=9)
        if parameter == 'exponent':
            ax.set_title('Exponent', fontsize=10, fontweight='bold')
        if parameter == 'alpha_peak_freq':
            ax.set_ylim(bottom=8)
        elif parameter == 'beta_peak_freq':
            ax.set_ylim(bottom=13)
        annotation = significant_age_effects(parameter, tables)
        if annotation:
            bottom, top = ax.get_ylim()
            ax.set_ylim(top=top + 0.18 * len(annotation.splitlines()) * (top - bottom))
            ax.annotate(annotation, xy=(0.03, 0.97), xycoords='axes fraction',
                        ha='left', va='top', fontsize=6, fontfamily='Nimbus Sans', zorder=5,
                        bbox=dict(facecolor='white', edgecolor='none', alpha=0.85, pad=2))
        ax.tick_params(axis='both', labelsize=8)
    fig.savefig(output_file, dpi=DPI, bbox_inches=None, facecolor='white')
    plt.close(fig)


def combine_both_panels(left_file, right_file, output_file):
    """Combine fixed-size canvases at native aspect ratios, as in Figure 04."""
    fig = plt.figure(figsize=(FIGURE_WIDTH, HEIGHT), layout='none', facecolor='white')
    left = 0
    for path, fraction in zip((left_file, right_file), WIDTH_FRACTIONS):
        image = plt.imread(path)
        expected_ratio = FIGURE_WIDTH * fraction / HEIGHT
        if not np.isclose(image.shape[1] / image.shape[0], expected_ratio, atol=0.001):
            raise ValueError(f'{path}: panel dimensions do not match configured canvas')
        ax = fig.add_axes([left, 0, fraction, 1])
        ax.imshow(image, interpolation='none', aspect='equal')
        ax.set_axis_off()
        left += fraction
    fig.savefig(output_file, dpi=DPI, bbox_inches=None, facecolor='white')
    plt.close(fig)


def main():
    """Validate all local sources, render temporary panels and save Figure S08."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=SOURCE_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()
    tables = load_source_tables(args.source_dir)
    topographies, plot_data = {}, {}
    for parameter in PARAMETERS:
        topographies[parameter] = load_topography(parameter, tables)
        plot_data[parameter] = load_plot_data(parameter, tables)
        load_bar_summary(parameter, tables)
        significant_age_effects(parameter, tables)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="camcan_figure_s08_") as temporary:
        left = Path(temporary) / LEFT_FILENAME
        right = Path(temporary) / RIGHT_FILENAME
        plot_left_panel(topographies, left)
        plot_right_panel(plot_data, tables, right)
        output = args.output_dir / FIGURE_FILENAME
        combine_both_panels(left, right, output)
    print(f"Saved {output}")


if __name__ == "__main__":
    main()
