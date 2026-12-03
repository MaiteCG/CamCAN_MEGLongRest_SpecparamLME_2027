"""Figure 3 R1: longitudinal parcel power spectra within baseline-age tertiles.

Derived from camcan_meglongrest_specparamlme_2026/results/figure03_script.ipynb.
Columns show Young, Middle, and Old groups; rows show interpolated total and
log10(total/aperiodic) parcel power. Inputs are the wide mean-PSD TSV tables
in this script's folder. Age factors come from dataset.get_agefactors_df
through the shared Figure 2 R1 loader, with the same paired cohort and tertiles.

Normalize total power separately per subject/session by its trapezoidal integral
over 2-40 Hz when NORMALIZE_PSD=True. Periodic log-ratio values are used directly.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt

CODE_DIR = Path(__file__).resolve().parents[1]
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

from source.figure02_R1_script import (
    AGE_GROUPS, DATA_DIR, FREQUENCY_RANGE, load_figure_data,
)

FIGURES_DATA_DIR = Path(__file__).resolve().parent
FIGURE_PATH = FIGURES_DATA_DIR / "Figure03_R1.png"
NORMALIZE_PSD = True
PHASES = (("P5", "orange", "Phase 5"), ("P2", "royalblue", "Phase 2"))


def plot_figure(components, groups):
    """Plot individual spectra and phase means within each baseline-age group."""
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8})
    fig, axes = plt.subplots(
        2, len(AGE_GROUPS), figsize=(7.2, 5), sharey="row",
        gridspec_kw={"wspace": 0.1, "hspace": 0.3, "left": 0.12,
                     "right": 0.97, "top": 0.91, "bottom": 0.11},
    )
    for column, group in enumerate(AGE_GROUPS):
        members = groups.index[groups == group]
        for row, (table, frequencies) in enumerate(components):
            ax = axes[row, column]
            group_table = table.loc[members]
            ax.plot(frequencies, group_table.to_numpy().T,
                    color="dimgrey", linewidth=0.5, alpha=0.15)
            for session, color, label in PHASES:
                mean = group_table.xs(session, level="session").mean().to_numpy()
                ax.plot(frequencies, mean, label=label, color=color, linewidth=1.2)
            ax.set_xlabel("Frequency (Hz)", fontsize=9)
            ax.set_xlim(0, FREQUENCY_RANGE[1])
            if row == 0:
                ax.set_title(f"{group} (n = {len(members)})", fontsize=10, fontweight="bold")
                ax.set_yscale("log")
    units = "normalized, a.u." if NORMALIZE_PSD else "a.u."
    axes[0, 0].set_ylabel(f"Total Parcel Power\n({units})", fontsize=9)
    axes[1, 0].set_ylabel("Periodic Parcel Power\n(log10[total/aperiodic])", fontsize=9)
    axes[1, -1].legend(frameon=False, fontsize=8, loc="upper right")
    fig.align_ylabels(axes[:, 0])
    return fig


def main(show=True):
    components, ages, groups = load_figure_data(
        figures_data_dir=FIGURES_DATA_DIR, data_dir=DATA_DIR,
        normalize_psd=NORMALIZE_PSD,
    )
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
