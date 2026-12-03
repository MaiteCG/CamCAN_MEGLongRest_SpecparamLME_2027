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

## Tables 2, 3 and 4 source statistics

```bash
python scripts/07_prepare_source_data/tables/prepare_table_02_03_04_source_data.py
```

This copies `observed_stats_corrected_p.tsv` for `exponent`, `alpha_band_power`,
`alpha_peak_frequency`, `beta_band_power` and `beta_peak_frequency` from the
configured residualised-analysis correction folder
`lme_sexint_resid_maxT_finley_2betas_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w`.
Each unchanged file is saved directly under `data/tables_source_data/` as
`table_02_exponent_basic.tsv`, `table_03_alpha_power_basic.tsv`,
`table_03_alpha_frequency_basic.tsv`, `table_04_beta_power_basic.tsv` or
`table_04_beta_frequency_basic.tsv`, respectively.
`MODEL_SOURCE_DIRS` also configures the same five parameters for `emptyroom`,
`cardiac` and `sixcovariate`, using these analysis folders under `parcelsavg/`:

- `emptyroom`: `lme_sexint_1cov_emptyroom_maxT_finley_2betas_10000rand_resid`
- `cardiac`: `lme_sexint_1cov_ecg_maxT_finley_2betas_10000rand_resid`
- `sixcovariate`: `lme_sexint_allcov_maxT_finley_2betas_10000rand_resid`

All use the `mcc_tfce_f_stats_allpar_p0.05_f_w` correction subfolder and save
the same filenames with `_emptyroom`, `_cardiac` or `_sixcovariate` in place of
`_basic`. There are 20 outputs in total. Set a model path to `None` to skip it.
All inputs for configured models must exist before
copying starts. Existing copies are replaced.
The script uses only the Python standard library and performs no analysis or
publication-table formatting.

## Table 2

After preparing the four exponent model source files, run:

```bash
python scripts/09_tables/table_02.py
```

This reads `data/tables_source_data/table_02_exponent_{model}.tsv` for
`basic`, `emptyroom`, `cardiac` and `sixcovariate`, then saves
`results/tables/Table_02.tsv`. The table has an Aperiodic Exponent title,
four columns and four model sections, each containing `A0`, `dA`, `A0:dA`.
Cells contain estimate (SE), T-statistic (df), and uncorrected p (corrected p).
Estimates, SEs and p-values use two significant digits (scientific notation
below 0.0001); T uses two decimal places and df one. Corrected p-values below
0.05 have `**...**` markers for Markdown-aware readers; these are literal text
in spreadsheets because TSV cannot store bold font styling. All statistics
come from the saved results, and the original source TSVs are unchanged.

## Table 3

```bash
python scripts/09_tables/table_03.py
```

This reads eight `data/tables_source_data/table_03_alpha_{power,frequency}_{model}.tsv`
files for `basic`, `emptyroom`, `cardiac` and `sixcovariate`, then writes
`results/tables/Table_03.tsv`. The seven-column table places Alpha Power and
Alpha Frequency side by side, each with estimate (SE), T (df) and p (corrected p)
columns. The four model blocks each contain `A0`, `dA` and `A0:dA`.
Units are a.u. p.a. for power and Hz p.a. for frequency, as in the supplied
layout. Number formatting, corrected-p significance markers and source
validation are shared with `table_02.py`; no statistics are recomputed.

## Table 4

```bash
python scripts/09_tables/table_04.py
```

This reads eight `data/tables_source_data/table_04_beta_{power,frequency}_{model}.tsv`
files for `basic`, `emptyroom`, `cardiac` and `sixcovariate`, then writes
`results/tables/Table_04.tsv`. The seven-column layout places Beta Power and
Beta Frequency side by side, with the same model order, age-effect rows, units
and numerical formatting as Table 3. It shares the source validation and cell
formatting from Tables 2 and 3, including `**...**` markers around significant
corrected p-values. No source statistics are changed or recomputed.
