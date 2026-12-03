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
- `figures_02_03_periodic_parcel_power.tsv`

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

## Supplementary Figure S02

The preparation and plotting scripts are in their respective figure folders:

```bash
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s02_source_data.py
python scripts/08_figures/supplementary/figure_s02.py
```

The preparation script adapts `sens/supp_figure03_source_data.ipynb`. Set its
`DATA_DIR` to the external derivative root. It uses the repository subject/arm
list and reads existing gradiometer Finley fixed-aperiodic, knee-aperiodic and
total NPY spectra for P2/P5. It also reads the first participant's phase-specific
MNE Spectrum HDF5 for power units. Defaults preserve 0.1–145 Hz preprocessing,
300 Hz sampling, z=44 mm head transformation, ECG/EOG removal, and the
532-second / 2-second Welch description in the notebook's input filenames.
No fitting or interpolation is rerun.

Channels are averaged within each participant, then participants within each
phase. Normalisation is disabled as in the notebook; ordinary means preserve
NaNs rather than silently omitting missing values. The two exported CSV files are
`data/figure_source_data/supplementary/figure_s02_{p2,p5}_source_data.csv`.

The plotting script adapts `sens/supp_figure03_script.ipynb` and reads only those
two CSVs. It preserves phase rows, linear/log-log columns, colours and legend,
and saves `results/figures/supplementary/Figure_S02.png` at 300 dpi with
Nimbus Sans. Preparation requires NumPy, pandas and MNE; plotting requires
pandas and Matplotlib. Numerical reproduction/rendering have not been validated
in the minimal system Python environment.

## Supplementary Figure S05

The original references are the 2026 repository's
`results/supp_figure06_source_data.ipynb` and `results/supp_figure06_script.ipynb`.
S06 in those notebooks corresponds to S05 in this repository.

The existing 2026 `data/supp_figure06_{p2,p5}_source_data.csv` files were copied
unchanged to `data/figure_source_data/supplementary/figure_s05_{p2,p5}_source_data.csv`.
The source-data script was not run during this migration. To plot those copies:

```bash
python scripts/08_figures/supplementary/figure_s05.py
```

This saves `results/figures/supplementary/Figure_S05.png` at 300 dpi with Nimbus
Sans, preserving the original linear/log-log layout and fixed/knee/total curves.

For future regeneration from the external ECG derivatives, configure `DATA_DIR`
and run:

```bash
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s05_source_data.py
```

Preparation uses the repository subject/arm list, `sssECG` processing,
`mne-bids-pipeline_stier_filt0.1-145Hz_fs300Hz` Spectrum HDF5 files for units,
and `aperiodic_filt0.1-145Hz_fs300Hz` NPY spectra with the Finley profile.
Unlike S02 sensor filenames, ECG NPY filenames have no channel-type tag between
`dur532sepo2sWL` and `finley`, and the derivative folders have no head-transform
suffix. Channel means are averaged across participants per phase; normalisation
is disabled. Regeneration replaces both CSVs. Preparation requires NumPy, pandas
and MNE; plotting requires pandas and Matplotlib.

## Supplementary Figures S03 and S04

The 2026 references are renumbered as follows:

| 2026 notebooks | Current scripts/output |
| --- | --- |
| `results/supp_figure04_{source_data,script}.ipynb` | S03: fixed/knee fit quality and theta peaks |
| `results/supp_figure05_{source_data,script}.ipynb` | S04: fixed/knee exponent group summaries and topographies |

The three original S04 CSVs and seven original S05 TSVs were copied byte-for-byte
into `data/figure_source_data/supplementary/`, replacing the `supp_figure04_`
prefix with `figure_s03_` and `supp_figure05_` with `figure_s04_`.
Plot from those copies using:

```bash
python scripts/08_figures/supplementary/figure_s03.py
python scripts/08_figures/supplementary/figure_s04.py
```

Outputs are `results/figures/supplementary/Figure_S03.png` and `Figure_S04.png`,
at 300 dpi with Nimbus Sans. S03 retains the boxplots/swarmplots of R², theta
peak frequency, theta band power and available-channel counts. S04 retains the
fixed/knee exponent bars, paired lines, supplied SEMs, corrected-p annotations
and topographic positions from the original notebook. The plotting scripts
read repository source data, not external analysis results.

For future regeneration, configure external paths and run:

```bash
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s03_source_data.py
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s04_source_data.py
```

Both use the external sensor statistics under
`BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm/stats`.
S03 averages available sensor estimates and counts nonmissing channels for fixed
and knee fits. S04 additionally reads common subject/age inputs, fixed/knee
`lme_maxT_finley{knee}_2betas_10000rand` results and saved permutation corrections;
it does not fit models or rerun permutations. It replaces LME `P` values with
the saved corrected values, as in the notebook. Topography regeneration requires
the original `neuromag306mag.lay` FieldTrip layout; the repository copy at
`data/fieldtrip/template/layout/neuromag306mag.lay` is configured in
`FIELDTRIP_LAYOUT_FILE`. Existing source
data are replaced if preparation is run.

The preparation workflows were not run during copying. S03 requires pandas;
S04 requires pandas, NumPy and MNE. Plotting additionally uses Matplotlib and
seaborn; the S04 notebook's annotation helper also imports starbars. Rendering
has not been verified in the minimal system Python environment.

## Supplementary Figure S06

The original `sens/supp_figureS06_source_data_{grad,parcels}.tsv` files were
copied unchanged to
`data/figure_source_data/supplementary/figure_s06_source_data_{grad,parcels}.tsv`.
Plot from those files using:

```bash
python scripts/08_figures/supplementary/figure_s06.py
```

The output is `results/figures/supplementary/Figure_S06.png` at 300 dpi,
7.2 inches wide, with Nimbus Sans. Sensor/parcel panels, 0.5-Hz bars, band
boundaries and rounded band/subband inset totals follow the original script.
The inherited y-axis label refers to 266 datasets.

For future regeneration:

```bash
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s06_source_data.py
```

Preparation reads `data/common/meglong_rest_subjects.tsv` and the repository
Finley JSON in `scripts/04_spectral_parameterisation/sens/`. Configure its
external `DATA_DIR` for the BIDS derivatives. Sensor input TSVs come from
`aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm/sub-{subject}/meg/`; parcel raw-result
CSVs come from `after_enigma/fooof_results/sub-{subject}/ses-{session}/`.
It counts numbered `cf_*` peaks in [bin, bin+0.5), divides each dataset's counts
by all channel/parcel rows, then sums across available datasets. Missing files
are skipped and logged, and the number processed is printed. Existing exports
are skipped by default (`OVERWRITE=False`). No fitting or permutations are run.
The copied TSVs were not regenerated during migration. Preparation needs
NumPy/pandas; plotting needs pandas/Matplotlib.

## Supplementary Figure S07

The 2026 `results/supp_figure08_source_data.ipynb` and
`results/supp_figure08_script.ipynb` correspond to S07 in this repository.
The existing `data/supp_figure08_source_data.tsv` was copied unchanged as
`data/figure_source_data/supplementary/figure_s07_source_data.tsv`.
Plot from that copy with:

```bash
python scripts/08_figures/supplementary/figure_s07.py
```

This saves `results/figures/supplementary/Figure_S07.png` at 300 dpi with Nimbus
Sans, reproducing the empty-room phase means and shared paired-difference SEM
shading. For future source regeneration, configure external `DATA_DIR` and run:

```bash
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s07_source_data.py
```

Preparation reads the repository subject/arm list and each phase's
`mne-bids-pipeline_erm_filt0.1-145Hz_fs300Hz/sub-{subject}/meg/`
`sub-{subject}_task-noise_proc-filt_desc-dur50sepo2sWL_psd.hdf5` under the
external BIDS derivative roots. It selects gradiometers and 1–40 Hz, averages
epochs, interpolates 21.9–23.9 Hz, averages channels, then averages participants
within phase. Normalisation is disabled. It preserves the notebook's paired
P5−P2 SEM using NumPy `std(ddof=0)/sqrt(n_subjects)`; this differs from a sample
SD convention and is intentionally unchanged. Regeneration replaces the TSV.
Preparation needs MNE, NumPy, pandas and specparam; plotting needs pandas and
Matplotlib. Neither workflow was run during migration.

## Supplementary Table S02

Two scripts are prepared for empty-room parameter age-effect statistics:

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s02_source_data.py
python scripts/09_tables/supplementary/table_s02.py
```

The preparation script reads the combined empty-room `corrected_stats.tsv` from
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/new/lme_maxT_finley_2betas_filt_emptyroom_10000rand_resid/`.
It selects gradiometers (`MEGTYPE="grad"`) and only `A0`, `dA` and `A0:dA`
effects, excluding intercept, sex and sex-by-age interaction rows. All original
statistical columns are retained. It adds a
canonical `parameter` column, mapping sensor `*_peak_freq_grad` names to
`*_peak_frequency` for compatibility with the table formatter. Statistical
values remain unchanged, including both `Corrected_p` and `Corrected_p_megtype`.

The exporter saves one 51-row file to
`data/tables_source_data/supplementary/table_s02_source_data.tsv`: exponent, plus power
and peak frequency for theta, alpha, beta and gamma, including low/high alpha
and low/high beta subbands. Every parameter subset is checked before writing.
The formatter writes `results/tables/supplementary/Table_S02.tsv`, with parameter
sections and `A0`, `dA`, `A0:dA` rows. It reuses the numerical precision for
estimates/SE, T/df and p-values from Tables 2 and 3, with plain-text cells.
To match the supplied gradiometer reference, the formatter explicitly selects
`CORRECTED_P_COLUMN="Corrected_p_megtype"`, the correction across parameters
within channel type, separately for each effect. The source file also retains
`Corrected_p`, the correction across parameters and both channel types; it is
not displayed in this table. No correction is recomputed. Output headings,
parameter order and plain-text p-values follow the supplied reference, without
model labels or significance markers. All 51 age-effect rows were compared
against the reference values when generating `Table_S02.tsv`.
