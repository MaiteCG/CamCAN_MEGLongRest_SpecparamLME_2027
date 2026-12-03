"""Plot sensor and parcel peak counts for Supplementary Figure S06.

Derived from sens/supp_figureS06_script.py. Read repository supplementary
source-data tables and save results/figures/supplementary/Figure_S06.png.

Run from the repository root:
    python scripts/08_figures/supplementary/figure_s06.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, TextArea, VPacker
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = REPOSITORY_ROOT / 'data/figure_source_data/supplementary'
FIGURE_FILE = REPOSITORY_ROOT / 'results/figures/supplementary/Figure_S06.png'


def create_figure(data_dir=DATA_DIR):
    """Plot both tables using their existing per-channel/per-parcel counts."""
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
    plt.rcParams["font.size"] = 10
    fig, axes = plt.subplots(
        1, 2, figsize=(7.2, 4), sharey=True, layout='constrained',
    )
    fig.get_layout_engine().set(wspace=0.05)
    for ax, tag, title, units in zip(
        axes,
        ('grad', 'parcels'),
        ('Sensors', 'Parcels'),
        ('Gradiometer', 'Parcel'),
    ):
        table = pd.read_csv(
            Path(data_dir) / f'figure_s06_source_data_{tag}.tsv',
            sep='\t',
        ).sort_values('frequency_bin')
        ax.bar(table['frequency_bin'], table['count'], width=0.5, color='gray')
        for boundary, label in ((4, 'theta'), (8, 'alpha'), (12, 'beta'), (30, 'gamma')):
            ax.axvline(
                boundary, color='lightskyblue', linestyle='--',
                linewidth=0.8, alpha=0.8,
            )
            # Place band labels close to the frequency axis.
            ax.annotate(
                label, xy=(boundary, 0.05),
                xycoords=ax.get_xaxis_transform(),
                xytext=(3, 0), textcoords='offset points',
                rotation=90, color='black', fontsize=9,
                ha='left', va='bottom', zorder=4,
            )

        # Sum the normalized counts, with each bin assigned to one band.
        # The 30-Hz bin represents [30, 30.5), so it belongs to Gamma;
        # an exact >30-Hz cutoff cannot be recovered from binned counts.
        frequencies = table['frequency_bin']
        bands = (
            ('Theta', 4, 8),
            ('Alpha', 8, 12),
            ('Beta', 12, 30),
            ('Gamma', 30, float('inf')),
        )
        subbands = (
            ('Low-Alpha', 8, 10),
            ('High-Alpha', 10, 12),
            ('Low-Beta', 12, 20),
            ('High-Beta', 20, 30),
        )
        band_totals = []
        subband_totals = []
        for name, lower, upper in bands + subbands:
            mask = (frequencies >= lower) & (frequencies < upper)
            total = round(table.loc[mask, 'count'].sum())
            rows = band_totals if (name, lower, upper) in bands else subband_totals
            rows.append(f'{name}: {total}')

        divider = DrawingArea(55, 5)
        divider.add_artist(Line2D([0, 55], [2.5, 2.5], color='lightgray', linewidth=0.6))
        text_properties = dict(fontsize=8, linespacing=1.2, ha='right')
        heading = VPacker(
            children=[
                TextArea('Band totals', textprops={**text_properties, 'fontweight': 'bold'}),
                TextArea('\n'.join(band_totals), textprops=text_properties),
            ],
            align='right', pad=0, sep=6,
        )
        contents = VPacker(
            children=[
                heading,
                divider,
                TextArea('\n'.join(subband_totals), textprops=text_properties),
            ],
            align='right', pad=0, sep=2,
        )
        inset = AnchoredOffsetbox(
            loc='upper right', child=contents, pad=0.5, borderpad=0.6,
            frameon=True,
        )
        inset.patch.set(facecolor='white', edgecolor='lightgray', alpha=0.95)
        inset.patch.set_boxstyle('round,pad=0.3')
        ax.add_artist(inset)
        ax.set_xticks(range(0, 46, 5))
        ax.set_xlim(0, 45)
        ax.set_ylim(bottom=0)
        ax.set_xlabel('Frequency bin (Hz)')
        ax.set_ylabel(
            f'Mean counts of peaks detected per {units.lower()}\nacross 266 datasets'
        )
        ax.set_title(title)
        ax.tick_params(axis='y', labelleft=True)

    return fig, axes


def main():
    """Render the copied source tables and save the supplementary figure."""
    FIGURE_FILE.parent.mkdir(parents=True, exist_ok=True)
    fig, _ = create_figure()
    # Keep the specified physical width; tight bounding-box cropping changes it.
    fig.savefig(FIGURE_FILE, dpi=300)
    plt.close(fig)
    print(f'Figure saved to {FIGURE_FILE}')


if __name__ == '__main__':
    main()
