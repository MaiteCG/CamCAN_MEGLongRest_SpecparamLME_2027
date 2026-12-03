"""Plot Supplementary Figure 5 from repository ECG-spectrum source CSVs.

Derived from camcan_meglongrest_specparamlme_2026/results/supp_figure06_script.ipynb.

Run from the repository root:
    python scripts/08_figures/supplementary/figure_s05.py

Save results/figures/supplementary/Figure_S05.png at 300 dpi.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
SOURCE_DIR = REPOSITORY_ROOT / "data/figure_source_data/supplementary"
OUTPUT_FILE = REPOSITORY_ROOT / "results/figures/supplementary/Figure_S05.png"
PHASES = {"p2": "Phase 2", "p5": "Phase 5"}
COMPONENTS = (
    ("aperiodic_fixed", "Aperiodic fixed", "brown"),
    ("aperiodic_knee", "Aperiodic knee", "teal"),
    ("total_fixed", "Total fixed", "black"),
)


def load_source_data():
    """Read both phase tables and check the notebook's required columns and units."""
    tables = {}
    for phase in PHASES:
        path = SOURCE_DIR / f"figure_s05_{phase}_source_data.csv"
        table = pd.read_csv(path, encoding="utf-8-sig")
        required = {"freqs", "units", *(component for component, _, _ in COMPONENTS)}
        missing = required.difference(table.columns)
        if missing or table.empty:
            raise ValueError(f"{path}: empty table or missing columns {sorted(missing)}")
        if table["units"].isna().any() or table["units"].nunique() != 1:
            raise ValueError(f"{path}: expected a single nonmissing power unit")
        tables[phase] = table
    return tables


def create_figure(tables):
    """Reproduce the notebook's phase rows and linear/log-log columns."""
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
    plt.rcParams["font.size"] = 8
    fig, axes = plt.subplots(
        2, 2, figsize=(7.2, 7),
        gridspec_kw={"wspace": 0.3, "hspace": 0.4, "left": 0.10,
                     "right": 0.97, "top": 0.90, "bottom": 0.15},
    )
    for row, (phase, label) in enumerate(PHASES.items()):
        table = tables[phase]
        frequencies = table["freqs"].to_numpy()
        linear, logarithmic = axes[row]
        for component, legend, color in COMPONENTS:
            values = table[component].to_numpy()
            linear.plot(frequencies, values, label=legend, color=color)
            logarithmic.loglog(frequencies, values, label=legend, color=color, subs="all")
        linear.set_title(f"{label} - Linear scale")
        linear.set_xlabel("Frequency (Hz)")
        linear.set_ylabel(f"Power {table['units'].iloc[0]}")
        logarithmic.set_title(f"{label} - Log-log scale")
        logarithmic.set_xlabel("Frequency (Hz)")
        logarithmic.set_ylabel("Log (Power)")
    axes[-1, -1].legend()
    return fig


def main():
    """Load prepared spectra and save the supplementary figure without a window."""
    tables = load_source_data()
    fig = create_figure(tables)
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_FILE, dpi=300)
    plt.close(fig)
    print(f"Saved {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
