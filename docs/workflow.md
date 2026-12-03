## Demographics preparation

Set `PARTICIPANTS_FILE` near the top of the script to the external Cam-CAN BIDS
participant file (default: `/imaging/camcan/ccrescan/BIDS/data/participants.tsv`).
Run from the repository root:

```bash
python scripts/05_prepare_analysis_data/prepare_demographics.py
```

The script left-joins `data/common/meglong_rest_subjects.tsv` to the selected
demographic columns in `participants.tsv`, retaining subject-list order and
columns. Use `--subjects-file` to supply a different subject-list path.
Recoding follows `scripts/09_tables/table01_source_data_and_script.py`.
Duplicate participant keys cause an error rather than multiplying rows.
The script writes only `data/analysis_ready/demographics.tsv` (replacing it
on subsequent runs); it does not generate the Table 1 summary.

## Table 1

After preparing `data/analysis_ready/demographics.tsv`, run:

```bash
python scripts/09_tables/table_01.py
```

This reads the prepared demographics and writes `results/tables/Table_01.tsv`,
replacing it on subsequent runs. Summary calculations, age-bin boundaries,
row/column labels and rounding follow the original
`scripts/09_tables/table01_source_data_and_script.py`. The script does not
read the external BIDS participant file or regenerate participant-level data.

## Figure 1

After preparing `data/analysis_ready/demographics.tsv`, run:

```bash
python scripts/08_figures/figure_01.py
```

This saves `results/figures/Figure_01.png` at 300 dpi using the plotting choices
in `scripts/08_figures/figure01_script.ipynb`. The two panels show baseline age
and follow-up lag (`age_p5 - age_p2`) by sex using the prepared `Female`/`Male`
labels. The original baseline bins span 20–89 years; lag bins are one year wide.
Missing/out-of-bin values and other sex labels are not counted. The script
requires pandas, NumPy and Matplotlib and saves without opening a plot window.

## Figures 2 and 3 source spectra

Set `DATA_DIR` in the script to the external root containing the
`BIDS_long_{session}_rest_arm{arm}` datasets, then run:

```bash
python scripts/07_prepare_source_data/figures/prepare_figure02_03_source_data.py
```

The participant/arm list comes from `data/common/meglong_rest_subjects.tsv`.
For P2 and P5, the script reads the exported Finley interpolated-total and
log-adjusted parcel spectra under `derivatives/after_enigma/fooof_results/`.
It averages across parcels using the original source-data preparation rules,
without rerunning interpolation/fitting, restricting frequencies or normalising.
It saves only these two wide tables under `data/figure_source_data/`:

- `figures_02_03_total_parcel_power.tsv`
- `figures_02_3_periodic_parcel_power.tsv`

Both components are assembled and validated before writing outputs. Existing
outputs are replaced on subsequent runs. The historical `figure02_R1_script.py`
and `figure03_R1_script.py` retain their earlier filenames and locations; the
new Figure 2 and Figure 3 entry points below use the prepared files.

## Figure 2

After preparing the source spectra, run:

```bash
python scripts/08_figures/figure_02.py
```

This reads both files listed above from `data/figure_source_data/`, plus
`data/common/meglong_rest_age.tsv` through `scripts/common/dataset.py` for
age factors and baseline-age tertiles. It saves `results/figures/Figure_02.png`
at 300 dpi with Nimbus Sans, without opening a plot window. Both phases must
be present for every participant, with matching rows in the two spectra tables.

The plotting calculations match `figure02_R1_script.py`: select 2–40 Hz,
normalise each total spectrum by its trapezoidal integral over those bins when
`NORMALIZE_PSD=True` (the default), and leave the stored periodic log ratios
unchanged. Left panels compare Young and Old tertiles after within-participant
session averaging; right panels compare P2 and P5 across all three tertiles.

## Figure 3

After preparing the same source spectra, run:

```bash
python scripts/08_figures/figure_03.py
```

This reuses `figure_02.py`'s loader for the two prepared spectral TSVs in
`data/figure_source_data/` and `data/common/meglong_rest_age.tsv`. It preserves
`figure03_R1_script.py`'s six-panel layout: Young, Middle and Old baseline-age
tertiles in columns, total and periodic power in rows, and P2/P5 mean curves
within each group. Frequency selection and normalisation follow Figure 2;
`NORMALIZE_PSD=True` is also configurable in `figure_03.py`.

The script saves `results/figures/Figure_03.png` at 300 dpi with Nimbus Sans,
without opening a plot window.

## Figure 4 source data

Run after the omnibus and residualised parcel-average analyses have finished:

```bash
python scripts/07_prepare_source_data/figures/prepare_figure_04_source_data.py
```

Edit the script's external data/analysis roots if needed. Omnibus inputs are
`parcels/lmeF_clusmass_finley_2betas_10000rand/{parameter}/corrected_tfce_f_stats_allparams.tsv`.
The bar-plot root is `parcelsavg/lme_sexint_resid_maxT_finley_2betas_10000rand`;
the exporter selects the direct parameter folder or one unambiguous correction
subfolder. Each selected folder must contain `lme_input_data.tsv`,
`averaged_data.tsv` and `observed_stats_corrected_p.tsv`.

The exporter writes three TSVs to `data/figure_source_data/`:

- `figure_04_parcel_statistics.tsv`
- `figure_04_parcel_averages.tsv`
- `figure_04_age_effect_statistics.tsv`

It preserves the omnibus F-to-Z conversion, corrected-p display mask and
parameter-specific baseline-age tertiles. Annotation statistics now come from
the full-precision residualised results rather than the old formatted
supplementary table. It also copies `lh`/`rh` inflated surfaces and curvature
files into `data/freesurfer_files/fsaverage/surf/`, and both `aparc_sub`
annotations into `data/freesurfer_files/fsaverage/label/`. Source assets come
from `BIDS_test/derivatives/freesurf_long/fsaverage/` under the external data root.
Existing exports/assets are replaced on subsequent runs. No analyses or plots
are run. This prepares inputs for `figure_04.py`; the historical
`figure04_R1_script.py` is not updated by this exporter.

## Figure 4

After preparing the Figure 4 tables and copying fsaverage assets, run:

```bash
python scripts/08_figures/figure_04.py
```

The script reads the three `figure_04_*.tsv` tables in
`data/figure_source_data/` and the template under
`data/freesurfer_files/fsaverage/`. Recorded external paths in the tables are
provenance only and are not opened. It uses the saved Z values, corrected
p-values, parameter-specific age groups and annotation text. It retains the
original layout, parcel-to-vertex mapping, observed group/session means,
paired trajectories and SEM(P5−P2) error bars.

The final output is `results/figures/Figure_04.png` at 300 dpi. Intermediate
left/right panel images are temporary; the separate diagnostic alpha-frequency
plot from the historical script is not generated. Matplotlib text uses Nimbus
Sans throughout saving. The MNE/VTK colourbar retains the original renderer's
Arial setting. Rendering needs NumPy, pandas, Matplotlib, nibabel, MNE and a
working MNE 3D backend/display configuration; it has not been validated in the
minimal system Python environment.
