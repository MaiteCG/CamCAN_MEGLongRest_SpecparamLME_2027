"""Figure 2 R1: cross-sectional and longitudinal parcel-mean power spectra.

Derived from camcan_meglongrest_specparamlme_2026/results/figure02_script.ipynb.
Read interpolated total and log-adjusted TSV tables from this script's folder.
Use dataset.get_agefactors_df for baseline age (A0) and elapsed age (dA).

As in the notebook, left panels compare Young and Old baseline-age tertiles,
averaging P2/P5 within each subject. Right panels compare P2 and P5 across all
three age groups. These are descriptive curves, not fitted statistical effects.
Optionally normalize each subject/session's interpolated total spectrum by its
trapezoidal integral over the selected 2-40 Hz bins, before group/session averaging.
Adjusted power is
the supplied log10(total/aperiodic), with no additional log transform. Restrict display
to 2-40 Hz, retaining each component's own frequency bins.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CODE_DIR = Path(__file__).resolve().parents[1]
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

from source.dataset import get_agefactors_df
from maipy import mcgdirs as dirs

DATA_DIR = Path(dirs.mysandboxdatadir)
FIGURES_DATA_DIR = Path(__file__).resolve().parent
FIGURE_PATH = FIGURES_DATA_DIR / "Figure02_R1.png"
SESSIONS = ("P2", "P5")
AGE_GROUPS = ("Young", "Middle", "Old")
FREQUENCY_RANGE = (2.0, 40.0)
NORMALIZE_PSD = True  # Divide each total spectrum by its integrated power.

# General figure settings
plt.rcParams.update({'font.size': 10})
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]


def load_psd_table(path, *, total=False, normalize_psd=None):
    """Load the wide subject/session table, validating keys and numeric power."""
    table = pd.read_csv(path, sep="\t", dtype={"subject": str, "session": str})
    if table.empty or not {"subject", "session"}.issubset(table.columns):
        raise ValueError(f"Expected a nonempty subject/session PSD table: {path}")
    if table[["subject", "session"]].isna().any().any():
        raise ValueError(f"Missing subject/session identifiers: {path}")
    table["session"] = table["session"].str.upper()
    if not table["session"].isin(SESSIONS).all():
        raise ValueError(f"Expected only sessions {SESSIONS}: {path}")
    if table.duplicated(["subject", "session"]).any():
        raise ValueError(f"Duplicate subject/session rows: {path}")
    table = table.set_index(["subject", "session"]).sort_index()
    frequencies = table.columns.to_numpy(dtype=float)
    if (not np.isfinite(frequencies).all()
            or np.unique(frequencies).size != frequencies.size):
        raise ValueError(f"Expected unique finite frequency columns: {path}")
    order = np.argsort(frequencies)
    frequencies = frequencies[order]
    table = table.iloc[:, order].astype(float)
    mask = (frequencies >= FREQUENCY_RANGE[0]) & (frequencies <= FREQUENCY_RANGE[1])
    if not mask.any():
        raise ValueError(f"No frequency bins within {FREQUENCY_RANGE}: {path}")
    table, frequencies = table.iloc[:, mask], frequencies[mask]
    values = table.to_numpy()
    if not np.isfinite(values).all() or (total and (values <= 0).any()):
        raise ValueError(f"Expected finite PSDs (strictly positive for total power): {path}")
    if normalize_psd is None:
        normalize_psd = NORMALIZE_PSD
    if total and normalize_psd:
        if frequencies.size < 2:
            raise ValueError(f"Normalization requires at least two frequency bins: {path}")
        total_power = np.trapezoid(values, x=frequencies, axis=1)
        if not np.isfinite(total_power).all() or (total_power <= 0).any():
            raise ValueError(f"Normalization requires finite positive integrated power: {path}")
        table = table.div(total_power, axis=0)
    return table, frequencies


def load_figure_data(*, figures_data_dir=None, data_dir=None, normalize_psd=None):
    """Match the two PSD components and age factors without dropping datasets."""
    figures_data_dir = FIGURES_DATA_DIR if figures_data_dir is None else Path(figures_data_dir)
    data_dir = DATA_DIR if data_dir is None else Path(data_dir)
    total, total_freqs = load_psd_table(
        figures_data_dir / "total_interpolated_parcel_mean_psds.tsv",
        total=True, normalize_psd=normalize_psd,
    )
    adjusted, adjusted_freqs = load_psd_table(
        figures_data_dir / "aperiodic_adjusted_log_parcel_mean_psds.tsv"
    )
    if not total.index.equals(adjusted.index):
        raise ValueError("Total and adjusted PSD tables must contain the same subject/session rows.")
    subjects = total.index.get_level_values("subject").unique()
    expected = pd.MultiIndex.from_product([subjects, SESSIONS], names=["subject", "session"])
    if len(total) != len(expected) or not expected.isin(total.index).all():
        raise ValueError("Both P2 and P5 are required for every subject.")

    ages = get_agefactors_df(data_dir).copy()
    ages["subject"] = ages["subject"].astype(str)
    ages["session"] = ages["session"].str.upper()
    ages = ages.set_index(["subject", "session"])
    if not ages.index.is_unique:
        raise ValueError("Age factors contain duplicate subject/session rows.")
    if not total.index.isin(ages.index).all():
        raise ValueError("Age factors are missing for one or more PSD datasets.")
    ages = ages.loc[total.index, ["A0", "dA"]].astype(float)
    if not np.isfinite(ages.to_numpy()).all():
        raise ValueError("A0 and dA must be finite for every PSD dataset.")
    baseline = ages.xs("P2", level="session")["A0"].reindex(subjects)
    if not np.allclose(ages.xs("P5", level="session")["A0"].reindex(subjects), baseline):
        raise ValueError("Baseline age A0 must agree across sessions.")
    bins = np.percentile(baseline, [0, 100 / 3, 200 / 3, 100])
    if np.any(np.diff(bins) <= 0):
        raise ValueError("Baseline ages do not define three distinct percentile bins.")
    groups = pd.cut(baseline, bins=bins, labels=AGE_GROUPS, include_lowest=True)
    if groups.value_counts().eq(0).any():
        raise ValueError("Each baseline-age tertile must contain at least one subject.")
    return ((total, total_freqs), (adjusted, adjusted_freqs)), ages, groups


def plot_figure(components, groups):
    """Reproduce the notebook's four-panel layout using parcel mean spectra."""
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8})
    fig, axes = plt.subplots(
        2, 2, figsize=(7.2, 5), sharey="row",
        gridspec_kw={"wspace": 0.1, "hspace": 0.3, "left": 0.12,
                     "right": 0.97, "top": 0.91, "bottom": 0.11},
    )
    for row, (table, frequencies) in enumerate(components):
        cross, longitudinal = axes[row]
        # Each subject contributes one session-average curve on the left.
        subject_means = table.groupby(level="subject").mean()
        selected = groups.index[groups.isin(["Young", "Old"])]
        cross.plot(frequencies, subject_means.loc[selected].to_numpy().T,
                   color="dimgrey", linewidth=0.5, alpha=0.15)
        # All subject/session curves appear on the right, including Middle.
        longitudinal.plot(frequencies, table.to_numpy().T,
                          color="dimgrey", linewidth=0.5, alpha=0.05)
        for group, color in (("Young", "dimgrey"), ("Old", "darkorange")):
            members = groups.index[groups == group]
            cross.plot(frequencies, subject_means.loc[members].mean().to_numpy(),
                       label=group, color=color, linewidth=1)
        for session, color, label in (("P2", "royalblue", "Phase 2"),
                                      ("P5", "orange", "Phase 5")):
            mean = table.xs(session, level="session").mean().to_numpy()
            longitudinal.plot(frequencies, mean, label=label, color=color, linewidth=1)
        for ax in (cross, longitudinal):
            ax.set_xlim(0, FREQUENCY_RANGE[1])
            ax.set_xlabel("Frequency (Hz)", fontsize=9)
        if row == 0:
            cross.set_yscale("log")
            units = "normalized, a.u." if NORMALIZE_PSD else "a.u."
            cross.set_ylabel(f"Total Parcel Power\n({units})", fontsize=9)
        else:
            cross.set_ylabel("Periodic Parcel Power\n(log10[total/aperiodic])", fontsize=9)
            cross.legend(frameon=False, fontsize=8, loc="upper right")
            longitudinal.legend(frameon=False, fontsize=8, loc="upper right")
    axes[0, 0].set_title("Cross-sectional effect", fontsize=10, fontweight="bold")
    axes[0, 1].set_title("Longitudinal effect", fontsize=10, fontweight="bold")
    fig.align_ylabels(axes[:, 0])
    return fig


def main(show=True):
    components, ages, groups = load_figure_data()
    summary = ages.copy()
    summary["age"] = summary["A0"] + summary["dA"]
    summary["Age_group"] = summary.index.get_level_values("subject").map(groups)
    print(summary.reset_index().groupby(["Age_group", "session"], observed=True).agg(
        min_age=("age", "min"), max_age=("age", "max"), n_subjects=("subject", "nunique")
    ))
    fig = plot_figure(components, groups)
    FIGURE_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE_PATH, dpi=300, transparent=False)
    print(f"Saved {FIGURE_PATH}")
    if show:
        plt.show()
    else:
        plt.close(fig)
    return FIGURE_PATH


if __name__ == "__main__":
    main()
