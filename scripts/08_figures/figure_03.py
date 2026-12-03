"""Plot Figure 3 from prepared total and periodic parcel-mean spectra.

Derived from figure03_R1_script.py. Reuse figure_02.load_figure_data to read
both spectra under data/figure_source_data/ and ages from
data/common/meglong_rest_age.tsv. Columns show Young, Middle and Old
baseline-age tertiles; rows show total and log10(total/aperiodic) power.
Total spectra are normalised over 2–40 Hz when NORMALIZE_PSD=True.

Run from the repository root:
    python scripts/08_figures/figure_03.py

Save results/figures/Figure_03.png at 300 dpi using Nimbus Sans.
"""

import matplotlib.pyplot as plt

from figure_02 import (
    AGE_GROUPS, DATA_DIR, FIGURES_DATA_DIR, FREQUENCY_RANGE, REPOSITORY_ROOT,
    load_figure_data,
)

FIGURE_PATH = REPOSITORY_ROOT / "results/figures/Figure_03.png"
NORMALIZE_PSD = True
PHASES = (("P5", "orange", "Phase 5"), ("P2", "royalblue", "Phase 2"))


def plot_figure(components, groups):
    """Plot individual spectra and phase means within each baseline-age group."""
    plt.rcParams.update({"font.size": 8})
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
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


def main(show=False):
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
