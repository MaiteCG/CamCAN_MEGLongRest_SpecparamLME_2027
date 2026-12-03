"""Prepare source data for Supplementary Figure S03.

Derived from camcan_meglongrest_specparamlme_2026/results/supp_figure04_source_data.ipynb.
Preserve the original scientific calculations and saved-source-data schema.

Run from the repository root:
    python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s03_source_data.py
"""

from pathlib import Path
import pandas as pd
import os


REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
SOURCE_DATA_DIR = REPOSITORY_ROOT / "data/figure_source_data/supplementary"
DATA_DIR = Path("/imaging/camcan/sandbox/mc06/data")
COMMON_DATA_DIR = REPOSITORY_ROOT / "data/common"





def main():
    """Run the notebook workflow using configured repository paths."""
    SOURCE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    datadir = str(SOURCE_DATA_DIR)

    print(f'Data directory: {datadir}')

    maindir = str(DATA_DIR)

    pipver = ''

    task = 'rest'

    phases = ['p2', 'p5']

    lfreq = 0.1

    hfreq = 145.0

    fsample = 300.0

    frange = f"{round(lfreq, 1)}-{int(hfreq)}Hz"

    trans = True

    zmm = 44

    icselection = 'ecg04eog08'

    proc = 'filt' + icselection

    deriv_folder = f'aperiodic_filt{frange}_fs{int(fsample)}Hz_trans_z{zmm}mm'

    taskref = 'rest'

    phaseref = 'p5'

    armref = 1

    bids_project_folder = f'BIDS_long_{phaseref}_{taskref}_arm{armref}'

    deriv_root = os.path.join(maindir, bids_project_folder,
                              'derivatives', deriv_folder)

    statsdir = os.path.join(deriv_root, 'stats')

    loaddir = statsdir

    fitting_param = 'finley'

    parameters = ['r_squared', 'theta_peak_freq', 'theta_band_power']

    megtype = 'grad'

    for p, parameter in enumerate(parameters):

        df_plot = pd.DataFrame(columns=[parameter, 'Aperiodic_mode', 'Counts'])

        for hasknee in [True, False]:
            withknee = 'knee' if hasknee else ''

            varfile = os.path.join(loaddir, f'aperiodic_stier_{proc}_{fitting_param}{withknee}_{megtype}{parameter}_2betas.tsv')

            df_vars = pd.read_csv(varfile, sep='\t').set_index(['row'])

            channels = [c for c in df_vars.columns if c.startswith('MEG') and (c.endswith('1') or c.endswith('2') or c.endswith('3'))]

            if df_plot.empty:
                df_plot = pd.DataFrame({parameter: df_vars[channels].mean(axis=1), 'Aperiodic_mode': ['Knee' if hasknee else 'Fixed']*df_vars.shape[0], 'Counts': df_vars[channels].notna().sum(axis=1)})

            else:
                df_plot = pd.concat([df_plot, pd.DataFrame({parameter: df_vars[channels].mean(axis=1), 'Aperiodic_mode': ['Knee' if hasknee else 'Fixed']*df_vars.shape[0], 'Counts': df_vars[channels].notna().sum(axis=1)})], ignore_index=True)

        df_plot.to_csv(os.path.join(datadir, f'figure_s03_{parameter}_source_data.csv'), index=False)


if __name__ == "__main__":
    main()
