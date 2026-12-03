"""Plot Supplementary Figure S07 from prepared empty-room spectra.

Derived from camcan_meglongrest_specparamlme_2026/results/supp_figure08_script.ipynb.

Run from the repository root:
    python scripts/08_figures/supplementary/figure_s07.py

Save results/figures/supplementary/Figure_S07.png at 300 dpi.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_FILE = REPOSITORY_ROOT / "data/figure_source_data/supplementary/figure_s07_source_data.tsv"
OUTPUT_FILE = REPOSITORY_ROOT / "results/figures/supplementary/Figure_S07.png"


def load_source_data():
    """Read the saved phase means and paired-difference SEM without recomputing them."""
    table = pd.read_csv(SOURCE_FILE, sep="\t")
    required = {"freqs", "phase_2_spectrum", "phase_5_spectrum", "spectra_sem", "chan_units"}
    missing = required.difference(table.columns)
    if table.empty or missing:
        raise ValueError(f"{SOURCE_FILE}: empty table or missing columns {sorted(missing)}")
    if table["chan_units"].isna().any() or table["chan_units"].nunique() != 1:
        raise ValueError(f"{SOURCE_FILE}: expected one nonmissing power unit")
    return table


def create_figure(table):
    """Reproduce the phase curves and shared paired-difference SEM shading."""
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
    plt.rcParams["font.size"] = 8
    fig, ax = plt.subplots(
        1, 1, figsize=(7.2, 5),
        gridspec_kw={"wspace": 0.1, "hspace": 0.3, "left": 0.10,
                     "right": 0.97, "top": 0.91, "bottom": 0.11},
    )
    frequencies = table["freqs"].to_numpy()
    sem = table["spectra_sem"].to_numpy()
    for column, label, color in (
        ("phase_2_spectrum", "Phase 2", "royalblue"),
        ("phase_5_spectrum", "Phase 5", "orange"),
    ):
        spectrum = table[column].to_numpy()
        ax.plot(frequencies, spectrum, label=label, color=color, linewidth=1, alpha=1)
        ax.fill_between(frequencies, spectrum - sem, spectrum + sem, color=color, alpha=0.3)
    ax.set_title("Empty-room PSD", fontsize=10, fontweight="bold")
    ax.set_xlabel("Frequency (Hz)", fontsize=9)
    ax.set_ylabel(f"Total Power {table['chan_units'].iloc[0]}", fontsize=9)
    ax.set_xlim(0, 40)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    return fig


def main():
    """Save Figure S07 from repository source data without opening a window."""
    table = load_source_data()
    fig = create_figure(table)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_FILE, dpi=300, format="png", transparent=False)
    plt.close(fig)
    print(f"Saved {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
