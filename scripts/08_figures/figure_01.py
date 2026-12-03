"""Plot baseline age, sex and follow-up lag from prepared demographics.

Derived from figure01_script.ipynb. Run from the repository root:
    python scripts/08_figures/figure_01.py

Read data/analysis_ready/demographics.tsv and save results/figures/Figure_01.png.
"""

from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
DEMOGRAPHICS_FILE = REPOSITORY_ROOT / "data/analysis_ready/demographics.tsv"
OUTPUT_FILE = REPOSITORY_ROOT / "results/figures/Figure_01.png"
COLOR_MALE = "#2E86AB"
COLOR_FEMALE = "palevioletred"


def create_figure(demographics):
    """Return the notebook's two-panel stacked-bar figure.

    Use one row per participant and ages in years. Preserve the notebook's
    left-closed bins: baseline ages 20–89, and one-year follow-up lag bins.
    Missing or out-of-bin values and sex values other than Female/Male are
    not counted, matching the notebook's categorical group counts.
    """
    required = {"subject", "age_p2", "age_p5", "sex"}
    missing = required.difference(demographics.columns)
    if missing:
        raise ValueError(f"Missing demographics columns: {sorted(missing)}")
    if demographics["subject"].isna().any() or demographics["subject"].duplicated().any():
        raise ValueError("Demographics must have one row per nonmissing subject.")

    age = demographics["age_p2"]
    lag = demographics["age_p5"] - age
    decade_bins = range(20, 100, 10)
    age_labels = [
        f"{decade_bins[i]}-{decade_bins[i + 1] - 1}"
        for i in range(len(decade_bins) - 1)
    ]
    lag_bins = range(int(lag.min()), int(lag.max() + 2), 1)
    lag_labels = [
        f"{lag_bins[i]}-{lag_bins[i + 1]}"
        for i in range(len(lag_bins) - 1)
    ]
    age_groups = pd.cut(age, bins=decade_bins, labels=age_labels, right=False)
    lag_groups = pd.cut(lag, bins=lag_bins, labels=lag_labels, right=False)

    plt.rcParams["font.size"] = 8
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
    fig, axes = plt.subplots(
        1, 2, figsize=(7.2, 5), sharey="row",
        gridspec_kw={
            "wspace": 0.1, "hspace": 0.3, "left": 0.10,
            "right": 0.97, "top": 0.90, "bottom": 0.15,
        },
    )
    panels = (
        (age_groups, age_labels, "Age Group (years)", "Demographics in Phase 2"),
        (lag_groups, lag_labels, "Age Lag (years)",
         "Age Lags between Phase 2 and Phase 5"),
    )
    for panel, (ax, (groups, labels, xlabel, title)) in enumerate(zip(axes, panels)):
        # Include every categorical bin, including bins with zero participants.
        females = groups[demographics["sex"] == "Female"].value_counts(
            sort=False
        ).reindex(labels, fill_value=0).to_numpy()
        males = groups[demographics["sex"] == "Male"].value_counts(
            sort=False
        ).reindex(labels, fill_value=0).to_numpy()
        x = np.arange(len(labels))
        ax.bar(x, females, 0.55, label="Female", color=COLOR_FEMALE,
               alpha=0.92, zorder=3)
        ax.bar(x, males, 0.55, bottom=females, label="Male", color=COLOR_MALE,
               alpha=0.92, zorder=3)
        for i, (female, male) in enumerate(zip(females, males)):
            ax.text(i, female / 2, str(female), ha="center", va="center",
                    fontsize=8, fontweight="bold", color="white")
            ax.text(i, female + male / 2, str(male), ha="center", va="center",
                    fontsize=8, fontweight="bold", color="white")
        totals = females + males
        for i, total in enumerate(totals):
            ax.text(i, total + 2, f"n={total}", ha="center", va="bottom",
                    fontsize=8, color="#444444")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8, rotation=45)
        ax.set_xlabel(xlabel, fontsize=9, labelpad=8)
        ax.set_title(title, fontsize=10, fontweight="bold", pad=14)
        ax.set_ylim(0, max(totals) * 1.12)
        ax.yaxis.grid(True, linestyle="--", alpha=0.5, zorder=0)
        ax.set_axisbelow(True)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        if panel == 0:
            ax.set_ylabel("Number of participants", fontsize=9, labelpad=8)
        else:
            ax.legend(handles=[
                mpatches.Patch(color=COLOR_FEMALE, alpha=0.92, label="Female"),
                mpatches.Patch(color=COLOR_MALE, alpha=0.92, label="Male"),
            ], fontsize=8, loc="upper left", framealpha=0)
    # Keep the explicit GridSpec margins and spacing; do not apply tight_layout.
    return fig


def main():
    """Read prepared demographics and save Figure 1 at 300 dpi."""
    demographics = pd.read_csv(DEMOGRAPHICS_FILE, sep="\t")
    fig = create_figure(demographics)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_FILE, dpi=300)
    plt.close(fig)
    print(f"Saved Figure 1 to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
