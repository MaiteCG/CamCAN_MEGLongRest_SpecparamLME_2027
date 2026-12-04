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
python scripts/07_prepare_source_data/figures/prepare_figure_02_03_source_data.py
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


**Note — VS Code terminal:** With the analysis Python environment active, run
from the repository root (`camcan_meglongrest_specparamlme_2027/`). For headless
brain rendering, use:

```sh
env MNE_3D_BACKEND=pyvistaqt PYVISTA_OFF_SCREEN=true QT_QPA_PLATFORM=xcb xvfb-run -a python scripts/08_figures/figure_04.py
```

The `env` prefix works in Bash and csh/tcsh, avoiding the
`MNE_3D_BACKEND=pyvistaqt: Command not found` error caused by Bash-style variable
assignments in csh/tcsh. The command uses the active environment's `python` and
requires PyVistaQt and `xvfb-run`. The same setup applies to Figure S09 below.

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
Finley JSON in `scripts/04_spectral_parameterisation/`. Configure its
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
The formatter writes `results/tables/supplementary/Table_S02.tsv` and
`Table_S02.png`, with parameter sections and `A0`, `dA`, `A0:dA` rows. It reuses the numerical precision for
estimates/SE, T/df and p-values from Tables 2 and 3, with plain-text cells.
To match the supplied gradiometer reference, the formatter explicitly selects
`CORRECTED_P_COLUMN="Corrected_p_megtype"`, the correction across parameters
within channel type, separately for each effect. The source file also retains
`Corrected_p`, the correction across parameters and both channel types; it is
not displayed in this table. No correction is recomputed. Output headings,
parameter order and plain-text TSV p-values follow the supplied reference,
without model labels or TSV significance markers. The PNG uses the shared table
style and bolds significant corrected p-values. All 51 age-effect rows were compared
against the reference values when generating `Table_S02.tsv`.


## Supplementary Table S03

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s03_source_data.py
python scripts/09_tables/supplementary/table_s03.py
```

The exporter reads `corrected_stats.tsv` from
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/new/lme_maxT_finley_2betas_ECGlikemeg_10000rand_resid/`.
It selects `A0`, `dA` and `A0:dA` for `exponent_ECG`, `theta_peak_freq_ECG`
and `theta_band_power_ECG`, retaining every source column and adding a canonical
`parameter` column. It saves nine rows without numerical conversion to
`data/tables_source_data/supplementary/table_s03_source_data.tsv`.
No model fitting or correction is repeated.

The formatter saves `results/tables/supplementary/Table_S03.tsv` and
`Table_S03.png`, with exponent, theta peak frequency and theta band power sections.
It displays the saved `Corrected_p` column and uses Table 2 numerical precision.
Corrected p-values below 0.05 are bold in the PNG and marked with `**` in the TSV.
PNG rendering requires Matplotlib and uses Nimbus Sans at 300 dpi. Regeneration
replaces these S03 outputs. The nine formatted rows match the supplied reference.


## Shared manuscript table PNG style

All table entry points under `scripts/09_tables/` (Tables 1–4 and S02–S15)
write a same-basename PNG alongside their existing TSV. Run the existing table
commands to generate both formats; no additional source preparation is required.
The shared `table_style.py::save_table_png` renderer uses the approved S03 style:
Nimbus Sans at 11 points, bold headings and row labels, grey section backgrounds,
a thin heading rule, white background and 300-dpi output. Figure height scales
with row count and wrapped headings. Tables 3, 4, S11 and S14 use wider seven-column layouts.
Scientific notation is typeset with superscript exponents. Significant corrected
p-values are bold in the PNG using each table's existing saved correction column;
S02 retains plain-text p-values in its TSV. Existing calculations, numerical
precision and TSV layouts are preserved. Rendering requires Matplotlib; Table 1
also requires pandas. Future table scripts must reuse this shared renderer, as
specified in `AGENTS.md`.


## Supplementary Table S04

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s04_source_data.py
python scripts/09_tables/supplementary/table_s04.py
```

The exporter reads `observed_stats_corrected_p.tsv` from parameter subfolders of
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm/stats/topoavg/lme_sexint_resid_maxT_finley_2betas_allbutecg04_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/`.
Use `--source-dir` to override this root. Only exponent, alpha peak frequency,
alpha band power, beta peak frequency, beta band power, low beta band power,
high beta peak frequency and high beta band power are read, in that order.
These match the saved correction metadata's eight included parameters.

Preparation selects the three age effects (`A0`, `dA`, `A0:dA`) and retains every
source column and numerical string, saving 24 rows to
`data/tables_source_data/supplementary/table_s04_source_data.tsv`. All inputs are
validated before writing. No model fitting or correction is repeated; the saved
`Corrected_p` is the max-absolute-T correction across included parameters per effect.
The formatter writes `results/tables/supplementary/Table_S04.tsv` and
`Table_S04.png` using the shared PNG style and Table 2 precision. Bold corrected
p-values use the unrounded saved value (< 0.05), even if rounding displays 0.05.
Regeneration replaces only these S04 outputs.


## Supplementary Table S05

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s05_source_data.py
python scripts/09_tables/supplementary/table_s05.py
```

The saved analysis summary is
`/imaging/camcan/sandbox/mc06/data/meglong_covariates_LME_age_results.tsv`.
This is the default data/output directory of
`scripts/06_statistical_analyses/covariates/meglong_covariates_LME_age_updated.py`
using `maipy/mcgdirs.py::mysandboxdatadir`. No analysis is rerun.
Use the exporter's `--source-file` option to select another saved summary.

The exporter validates and preserves the 13 original rows and every source
column in `data/tables_source_data/supplementary/table_s05_source_data.tsv`.
Head position (x, y, z) and movement each have three age effects; time-invariant
TIV has only A0. The formatter writes `results/tables/supplementary/Table_S05.tsv`
and `Table_S05.png` in the shared style. It explicitly displays the saved
`p-val_Bonferroni` column, which matches the reference, without recomputing it.
The footnote specifies five tests for A0 and four each for dA and A0:dA.
Significant corrected p-values are bold. The reference's TIV estimate/SE are
rounded to integers, T-statistics omit trailing zeros, and scientific corrected
p-values use three significant digits. All 13 rows match the reference.
Regeneration replaces only the S05 source export and formatted outputs.


## Supplementary Table S06

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s06_source_data.py
python scripts/09_tables/supplementary/table_s06.py
```

Table S06 uses the basic model on parcel-averaged MEG parameters with peaks
between 22 and 24.4 Hz ignored in the analysis input. The exporter reads
`observed_stats_corrected_p.tsv` from the ten specified parameter folders under
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/lme_sexint_resid_maxT_finley_2betas_nonoisepeaks_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/`.
Use `--source-dir` to override this parameter-folder root.

It selects exponent, alpha peak frequency/power, beta peak frequency/power,
low alpha peak frequency/power, low beta power and high beta peak frequency/power,
in that order. These match the ten included parameters in `correction_family.json`;
low beta peak frequency is not exported. Only A0, dA and A0:dA are retained.
Preparation saves 30 rows with every original column and numerical string to
`data/tables_source_data/supplementary/table_s06_source_data.tsv`.
The formatter saves `results/tables/supplementary/Table_S06.tsv` and
`Table_S06.png`, using the shared PNG style and existing numerical precision.
It displays saved `Corrected_p` (max-absolute-T across parameters per effect),
bolding values below 0.05. No fitting, peak exclusion or p-value correction is
rerun by these scripts. All 30 rows match the supplied reference. Regeneration
replaces only the S06 source export and formatted outputs.


## Supplementary Table S07

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s07_source_data.py
python scripts/09_tables/supplementary/table_s07.py
```

Table S07 uses basic-model parcel-averaged MEG statistics after excluding the
three participants with low MMSE and ACE-R scores. The exporter reads
`observed_stats_corrected_p.tsv` from the ten specified parameter folders under
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/lme_sexint_resid_mmse_maxT_finley_2betas_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/`.
Use `--source-dir` to override this parameter-folder root.

The parameter order is exponent, alpha peak frequency/power, beta peak
frequency/power, low alpha peak frequency/power, low beta power and high beta
peak frequency/power. These are the ten included parameters recorded in
`correction_family.json`; low beta peak frequency is excluded.
Preparation preserves every source column and numerical string for the 30
A0, dA and A0:dA rows in
`data/tables_source_data/supplementary/table_s07_source_data.tsv`.
The formatter writes `results/tables/supplementary/Table_S07.tsv` and
`Table_S07.png` with the shared PNG style. It displays the saved `Corrected_p`
(max-absolute-T across parameters separately for each effect), bolding values
below 0.05. All 30 rows match the reference. Neither participant exclusion,
model fitting nor correction is rerun; regeneration replaces only S07 outputs.


## Supplementary Table S08

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s08_source_data.py
python scripts/09_tables/supplementary/table_s08.py
```

Table S08 uses basic-model parcel-averaged MEG statistics after excluding the
five participants identified as having fallen asleep or showing marked sleepiness.
The exporter reads `observed_stats_corrected_p.tsv` from the ten parameter folders
under
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/lme_sexint_resid_sleep_maxT_finley_2betas_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/`.
Use `--source-dir` to override this parameter-folder root.

Parameter order is exponent, alpha peak frequency/power, beta peak frequency/power,
low alpha peak frequency/power, low beta power and high beta peak frequency/power.
These match the ten included parameters in `correction_family.json`; low beta
peak frequency is not exported. Preparation preserves every source column and
numerical string for the 30 A0, dA and A0:dA rows in
`data/tables_source_data/supplementary/table_s08_source_data.tsv`.
The formatter saves `results/tables/supplementary/Table_S08.tsv` and
`Table_S08.png` using the shared PNG style and existing numerical precision.
Saved `Corrected_p` values use max-absolute-T across parameters per effect;
values below 0.05 are bold. All 30 rows match the reference. No participant
exclusion, model fitting or correction is rerun; regeneration replaces S08 outputs.


## Supplementary Figure S08: gradiometer topographies and age-group bars

```bash
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s08_source_data.py
python scripts/08_figures/supplementary/figure_s08.py
```

Both scripts derive from `sens/supp_figure07_R1_script.py` in the original code
workspace. The five displayed parameters are exponent, alpha band power,
alpha peak frequency, beta band power and beta peak frequency. Input sensor
labels are combined planar gradiometers (`MEG...X`), whose positions use the
original Vectorview-mag mapping and coordinate transformation.

The external statistics root is
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm/stats/`.
Topographies read `topo/lmeF_tfce_finley_2betas_10000rand/{parameter}/corrected_tfce_f_stats_allparams.tsv`.
Bars use `topoavg/lme_sexint_resid_maxT_finley_2betas_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/{parameter}/`.
Override these roots with preparation options `--topo-dir` and `--average-dir`.

Preparation preserves the original F-to-Z transformation
`norm.isf(max(F.sf(F, ndf, ddf)/2, float_tiny))` and significance criteria
(`n_subjects >= 70` and saved `Corrected_p < 0.05`). It verifies that each
`selected_channels.tsv` exactly matches the significant topography sensors.
Model outcomes come from `lme_input_data.tsv`, while raw baseline ages come
from `averaged_data.tsv`; centred model ages are not used for age tertiles.
Each parameter retains complete P2/P5 pairs, participant sex, original outcomes,
and parameter-specific `qcut` baseline-age tertiles. Session labels are normalised
explicitly from p2/p5 or P2/P5 to P2/P5.

Four TSVs are exported to `data/figure_source_data/supplementary/`:

- `figure_s08_sensor_statistics.tsv`: 510 rows, with original sensor statistics,
  saved correction, F-derived Z, significance mask and display coordinates.
- `figure_s08_sensor_averages.tsv`: 1,330 paired observation rows, with raw A0,
  sex, saved F-weighted model outcome, age group and its numerical boundaries.
- `figure_s08_bar_summaries.tsv`: 30 means with SEM(P5-P2), sample SD ddof=1,
  and complete-pair counts. Both session bars use the same change SEM.
- `figure_s08_age_effect_statistics.tsv`: 15 saved age-effect coefficient rows,
  with max-absolute-T-corrected p-values and original annotation strings.

The saved spatial and averaged-response correction families are unchanged;
they are not reduced to the five displayed parameters. No models, permutations,
sensor averaging or p-value corrections are rerun. All five parameters currently
retain 133 paired participants; significant sensor counts are 63, 63, 94, 89 and
39 in displayed order. These masks, samples, age groups, outcomes, means, SEM
and annotations were compared with the original script (numeric tolerance
rtol=1e-12, atol=1e-14; masks, pairing and annotations match exactly).

Plotting reads only these four local TSVs, including saved positions, bar
summaries and annotations, and writes
`results/figures/supplementary/Figure_S08.png` at 300 dpi using Nimbus Sans.
The two original panel layouts and physical canvas sizes are retained; panel
PNGs are temporary. Plotting supports `--source-dir` and `--output-dir`.
Preparation requires MNE, SciPy, NumPy and pandas; plotting requires MNE,
NumPy, pandas and Matplotlib. Regeneration replaces the S08 exports and PNG.
Paired-observation exports contain participant-level derived data and must not
be uploaded or committed without the applicable data-sharing authorisation.


## Supplementary Table S09: basic-model sensor-average age effects

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s09_source_data.py
python scripts/09_tables/supplementary/table_s09.py
```

Table S09 reports age effects on sensor-averaged spectral parameters
(gradiometers, basic LME model), corresponding to the five Figure S08 parameters.
The exporter reads `observed_stats_corrected_p.tsv` from parameter folders under
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm/stats/topoavg/lme_sexint_resid_maxT_finley_2betas_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/`.
Use `--source-dir` to override this parameter-folder root.

It exports only A0, dA and A0:dA for exponent, alpha power, alpha peak frequency,
beta power and beta peak frequency, in that order. Every source column and
numerical string is retained in the 15-row
`data/tables_source_data/supplementary/table_s09_source_data.tsv`.
The formatter saves `results/tables/supplementary/Table_S09.tsv` and
`Table_S09.png`, using the shared PNG style and existing numerical precision.
It displays saved `Corrected_p` and bolds values below 0.05. The saved correction
family includes ten parameters per effect, as recorded in `correction_family.json`;
it is not reduced to the five displayed parameters. All 15 formatted rows and
significance markers match the reference. No models, sensor averages or p-value
corrections are recomputed. Regeneration replaces only the S09 outputs.


## Supplementary Table S10: alpha peak-frequency sex effects across models

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s10_source_data.py
python scripts/09_tables/supplementary/table_s10.py
```

S10 uses the same four external `MODEL_SOURCE_DIRS` as
`prepare_table_02_03_04_source_data.py`, under
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/`:

- Basic: `lme_sexint_resid_maxT_finley_2betas_10000rand`.
- Empty-room: `lme_sexint_1cov_emptyroom_maxT_finley_2betas_10000rand_resid`.
- Cardiac: `lme_sexint_1cov_ecg_maxT_finley_2betas_10000rand_resid`.
- 6-covariate: `lme_sexint_allcov_maxT_finley_2betas_10000rand_resid`.

Each input is in
`mcc_tfce_f_stats_allpar_p0.05_f_w/alpha_peak_frequency/observed_stats_corrected_p.tsv`.
Use `--stats-root` to override the parcelsavg root. The exporter selects only
`sex1`, `SexByA0_r`, `SexBydA_r` and `SexByA0dA_r`, preserving all original columns
and numerical strings while adding `model` and `source_file` provenance.
It validates all four inputs before saving 16 rows to
`data/tables_source_data/supplementary/table_s10_source_data.tsv`.

The formatter saves `results/tables/supplementary/Table_S10.tsv` and
`Table_S10.png`, using the shared style, Table 03 model order and numerical
formatting. Each model's saved `Corrected_p` is displayed; values below 0.05
are bold. The saved per-effect correction families, residualisation and sex
contrast coding remain unchanged. No model fitting or corrections are rerun.
All 16 rows match the reference; regeneration replaces only the S10 outputs.


## Supplementary Figure S09: subband brain maps and paired bar plots

```bash
python scripts/07_prepare_source_data/figures/supplementary/prepare_figure_s09_source_data.py
python scripts/08_figures/supplementary/figure_s09.py
```

The scripts derive from the original workspace's `source/supp_figure09_script.py`
and the repository's Figure 04 source-data/rendering implementation. They include
low-alpha power/frequency (8–10 Hz), low-beta power (12–20 Hz), and high-beta
power/frequency (20–30 Hz). High-alpha parameters and low-beta frequency are omitted.
The bar layout retains three subband rows and places the legend in the unused
low-beta-frequency slot; brain maps retain five rows of four hemisphere views.

The external statistics root is
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/`.
Brain maps use `parcels/lmeF_clusmass_finley_2betas_10000rand/{parameter}/corrected_tfce_f_stats_allparams.tsv`.
Bar outcomes, raw baseline ages and corrected age-effect statistics now all use
`parcelsavg/lme_sexint_resid_maxT_finley_2betas_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/{parameter}/`.
The model outcomes come from `lme_input_data.tsv`, raw baseline ages from
`averaged_data.tsv`, and annotations from `observed_stats_corrected_p.tsv`.
All three inputs are available for each of the five parameters; no fallback
source is used. This replaces the original script's non-residualised outcome
path and rounded residualised control-table annotations at the user's request.
Preparation accepts `--parcel-stats-dir`, `--average-dir`, `--output-dir` and
`--freesurfer-source` to override defaults. The former `--annotation-file`
option is removed because statistics are read alongside the model inputs.

Three local exports are written under `data/figure_source_data/supplementary/`:

- `figure_s09_parcel_statistics.tsv`: 2,240 omnibus parcel-statistic rows with
  F-derived Z, saved corrected p-values, hemisphere and significance mask.
- `figure_s09_parcel_averages.tsv`: 1,288 observation rows retaining model outcomes,
  participant pairing, raw A0, sex, per-parameter age tertiles and boundaries.
- `figure_s09_age_effect_statistics.tsv`: 15 full-precision saved coefficient
  rows with corrected p-values, annotation strings and input provenance.

Spatial masks retain corrected p <= 0.05 and the reference F-to-Z conversion.
Both session bars use the SEM of within-participant P5-P2 change, with sample
SD (ddof=1). Participant counts are 114 for low-alpha power, 131 for low-alpha
frequency and 133 for each beta parameter. The updated exports were checked
against each residualised model's saved inputs and corrected statistics
(rtol=1e-12, atol=1e-14). Participant pairing, outcomes, age groups and change SEM
agree with the previous export; the brain-map source TSV is byte-for-byte
unchanged. Annotations now select significance and p-value thresholds using
full-precision saved corrected p-values. Values of 0.00009999000099990002
therefore show p < 10^-4, rather than the previous rounded-table p < 0.001.
No models, corrections, residualisation or averaging analyses are rerun.

Plotting reads only the three TSVs and shared fsaverage assets, reusing local
inflated surfaces, curvature and parcel annotations. Preparation copies missing
template assets without replacing existing files. The final output is
`results/figures/supplementary/Figure_S09.png`, a 7.2 × 5.8 inch canvas at 300 dpi;
intermediate panels are temporary. Matplotlib text uses Nimbus Sans, and the
inherited MNE/VTK scalar-bar font setting is retained. Preparation needs NumPy,
pandas and SciPy; rendering additionally needs Matplotlib, MNE, nibabel and a
working 3D backend/display.

**Note — VS Code terminal:** Activate the analysis Python environment and run
from the repository root (`camcan_meglongrest_specparamlme_2027/`), after preparing
the source data and fsaverage assets:

```sh
env MNE_3D_BACKEND=pyvistaqt PYVISTA_OFF_SCREEN=true QT_QPA_PLATFORM=xcb xvfb-run -a python scripts/08_figures/supplementary/figure_s09.py
```

Use the `env` prefix in Bash or csh/tcsh; it avoids the
`MNE_3D_BACKEND=pyvistaqt: Command not found` error in csh/tcsh terminals.
The command uses the active environment's `python` and requires PyVistaQt and
`xvfb-run`. Figure 04 uses the same setup with `scripts/08_figures/figure_04.py`.

Regeneration replaces the S09 source TSVs and PNG. Observation exports contain
participant-level derived data and require the applicable authorisation before
public sharing or committing.


## Supplementary Table S11: low-alpha power/frequency across four models

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s11_source_data.py
python scripts/09_tables/supplementary/table_s11.py
```

S11 reports age effects on parcel-averaged low-alpha (8–10 Hz) power and peak
frequency. It uses the same four `MODEL_SOURCE_DIRS` as Tables 03 and 04:
Basic, Empty-room, Cardiac and 6-covariate residualised LME analyses under
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/`.
For each model, inputs are
`mcc_tfce_f_stats_allpar_p0.05_f_w/{low_alpha_band_power,low_alpha_peak_frequency}/observed_stats_corrected_p.tsv`.
Use `--stats-root` to override the parcelsavg root.

The exporter selects A0, dA and A0:dA, preserving all original columns and
numerical strings, and adding `model` and `source_file` provenance. All eight
inputs are validated before saving the 24-row
`data/tables_source_data/supplementary/table_s11_source_data.tsv`.
The formatter writes `results/tables/supplementary/Table_S11.tsv` and
`Table_S11.png` with the same seven-column, two-parameter/four-model layout,
precision and shared PNG style as Tables 03 and 04. Corrected p-values below
0.05 are bold. The original correction column and families are retained for
each model; corrections are not restricted to the two displayed parameters.
All 24 coefficient rows match the supplied reference. No models or corrections
are rerun. Regeneration replaces only the S11 source export and formatted outputs.


## Supplementary Table S12: basic-model sensor-average subband age effects

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s12_source_data.py
python scripts/09_tables/supplementary/table_s12.py
```

S12 reports age effects on sensor-averaged low-alpha, low-beta and high-beta
parameters (gradiometers, basic LME model). It uses the same external source
directory as S09:
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz_trans_z44mm/stats/topoavg/lme_sexint_resid_maxT_finley_2betas_10000rand/mcc_tfce_f_stats_allpar_p0.05_f_w/`.
The inputs are `observed_stats_corrected_p.tsv` for `low_alpha_band_power`,
`low_alpha_peak_freq`, `low_beta_band_power`, `high_beta_band_power` and
`high_beta_peak_freq`, in that order. Use `--source-dir` to override the root.

The exporter selects A0, dA and A0:dA, preserving every original column and
numerical string in the 15-row
`data/tables_source_data/supplementary/table_s12_source_data.tsv`.
The formatter saves `results/tables/supplementary/Table_S12.tsv` and
`Table_S12.png`, using the shared PNG style and S09 layout/precision.
It displays saved `Corrected_p`, bolding values below 0.05. The saved correction
family across ten included parameters per effect is retained; it is not reduced
to the five displayed subband parameters. All 15 rows match the reference.
No models, sensor averages or p-value corrections are recomputed. Regeneration
replaces only the S12 source export and formatted outputs.


## Supplementary Table S13: low-beta power across four models

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s13_source_data.py
python scripts/09_tables/supplementary/table_s13.py
```

S13 reports age effects on parcel-averaged low-beta (12–20 Hz) power. It uses
the same four `MODEL_SOURCE_DIRS` as S11 (Basic, Empty-room, Cardiac and
6-covariate). For each model, the input is
`mcc_tfce_f_stats_allpar_p0.05_f_w/low_beta_band_power/observed_stats_corrected_p.tsv`
under its analysis directory in
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/`.
Use `--stats-root` to override the parcelsavg root.

The exporter selects A0, dA and A0:dA, preserving every source column and
numerical string and adding model/file provenance to the 12-row
`data/tables_source_data/supplementary/table_s13_source_data.tsv`.
The formatter writes `results/tables/supplementary/Table_S13.tsv` and
`Table_S13.png` with the shared single-parameter/four-model style. It reuses
Table 03 numerical formatting and displays each model's saved `Corrected_p`,
bolding values below 0.05. All 12 rows and significance markers match the
reference. No models or corrections are rerun; each original correction family
is preserved. Regeneration replaces only S13 outputs.


## Supplementary Table S14: high-beta power/frequency across four models

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s14_source_data.py
python scripts/09_tables/supplementary/table_s14.py
```

S14 reports age effects on parcel-averaged high-beta (20–30 Hz) power and peak
frequency. It uses the same four `MODEL_SOURCE_DIRS` as S11 and S13: Basic,
Empty-room, Cardiac and 6-covariate residualised LME analyses under
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/`.
For each model, inputs are
`mcc_tfce_f_stats_allpar_p0.05_f_w/{high_beta_band_power,high_beta_peak_frequency}/observed_stats_corrected_p.tsv`.
Use `--stats-root` to override the parcelsavg root.

The exporter selects A0, dA and A0:dA, preserving every source column and
numerical string and adding model/file provenance. All eight inputs are
validated before writing the 24-row
`data/tables_source_data/supplementary/table_s14_source_data.tsv`.
The formatter saves `results/tables/supplementary/Table_S14.tsv` and
`Table_S14.png` with the shared seven-column, two-parameter/four-model layout
and numerical precision from Tables 03, 04 and S11. It displays each model's
saved `Corrected_p` and bolds values below 0.05. Original correction families
are preserved; they are not restricted to the two displayed parameters.
All 24 coefficient rows match the reference. No models or corrections are
rerun. Regeneration replaces only S14 outputs.


## Supplementary Table S15: high-beta power sex effects across four models

```bash
python scripts/07_prepare_source_data/tables/supplementary/prepare_table_s15_source_data.py
python scripts/09_tables/supplementary/table_s15.py
```

S15 reports sex effects on parcel-averaged high-beta (20–30 Hz) power. The
scripts derive from S10 and use its same four `MODEL_SOURCE_DIRS`: Basic,
Empty-room, Cardiac and 6-covariate. Each input is
`mcc_tfce_f_stats_allpar_p0.05_f_w/high_beta_band_power/observed_stats_corrected_p.tsv`
under the model directory in
`/imaging/camcan/sandbox/mc06/data/BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/parcelsavg/`.
Use `--stats-root` to override the parcelsavg root.

The exporter selects only sex1, SexByA0_r, SexBydA_r and SexByA0dA_r, preserving
all original columns and numerical strings while adding model/file provenance.
All four inputs are validated before writing the 16-row
`data/tables_source_data/supplementary/table_s15_source_data.tsv`.
The formatter saves `results/tables/supplementary/Table_S15.tsv` and
`Table_S15.png`, using S10's single-parameter/four-model layout, shared PNG style
and numerical precision. It displays each model's saved `Corrected_p`, bolding
values below 0.05. All 16 rows match the reference. Sex coding, residualised
interactions and original correction families are unchanged; no analyses or
corrections are rerun. Regeneration replaces only S15 outputs.


## Prepare the common covariates table

`scripts/05_prepare_analysis_data/covariates/meglong_covariates_createtsv.py`
reads participants from `data/common/meglong_rest_subjects.tsv` and sex from
`data/analysis_ready/demographics.tsv`, retaining the covariate table's `M`/`F`
coding. Head-position and movement TSVs are read from
`data/derivatives/covariates/` by default. TIV retains its original external
volume-table input; `--tiv-file` overrides that path. Heart rate is not generated.

The intermediate generators are in the same stage 05 covariates directory:

- `headcenter_createtsv.py` fits sphere-centre coordinates in head/device
  space and radius in millimetres from the selected FIF metadata. Age columns
  and the original exclusion list are retained. `--input-source raw` (default)
  reads `rawdata/` and writes `headpos_rest_longit_raw.tsv`;
  `--input-source derivatives` reads the preprocessing directory without
  `trans_z44mm` and writes `headpos_rest_longit.tsv`.
  `--processing` selects `sss` (default), `filt` or `filtecg04eog08` for
  derivative files. Only measurement metadata are read. The script uses the
  stored head-to-device transform; it does not apply another transformation.
  The two source branches have distinct output names to avoid mixing them.
  Transformed derivative inputs are deliberately unsupported because these
  covariates should represent the original head position. The builder defaults
  to `headpos_rest_longit.tsv`; use `--headpos-file` for a raw-derived table.
- `headmov_createtsv.py` reads the existing preprocessing
  `*_headpos.txt` files and saves `meglong_rest_headmov.tsv`. The covariate is
  the population SD (`numpy.std`, ddof=0) of distances from the coordinate-wise
  median head position, in millimetres. Original calculations use all available
  timestamps without resampling. Historical `*_mm_per_s` diagnostic columns
  retain their original per-interval displacement calculation; irregular time
  intervals are not explicitly divided out.

For the normal intermediate location, run from the repository root:

```bash
python scripts/05_prepare_analysis_data/covariates/headcenter_createtsv.py --data-dir /imaging/camcan/sandbox/mc06/data --input-source derivatives
python scripts/05_prepare_analysis_data/covariates/headmov_createtsv.py --data-dir /imaging/camcan/sandbox/mc06/data
```

Both use the repository participant list; the head-centre script also uses the
repository age table. `--subjects-file`, `--age-file` (head centre only), and
`--output-dir` override these locations. Existing intermediate files are skipped
unless `--overwrite` is supplied. Raw recordings, preprocessing derivatives and
original scripts remain external and unchanged.

For a fully temporary review run, use a fresh folder:

```bash
covariate_workdir=$(mktemp -d /tmp/camcan_covariates.XXXXXX)
python scripts/05_prepare_analysis_data/covariates/headcenter_createtsv.py --data-dir /imaging/camcan/sandbox/mc06/data --input-source derivatives --output-dir "$covariate_workdir"
python scripts/05_prepare_analysis_data/covariates/headmov_createtsv.py --data-dir /imaging/camcan/sandbox/mc06/data --output-dir "$covariate_workdir"
python scripts/05_prepare_analysis_data/covariates/meglong_covariates_createtsv.py --intermediate-dir "$covariate_workdir" --output-file "$covariate_workdir/meglong_covariates.tsv"
```

Validation of this migration checked all 266 movement rows against the existing
source table (maximum difference below 1e-14 mm) and four head-position rows
(one participant from each arm, both phases). The regenerated head-position
coordinates differed from the saved source table by up to 1.231 mm in device
space when using raw inputs, despite retaining the original fitting expression. The cause has not been
established; review this discrepancy before replacing existing head-position
covariates. A full temporary assembly using the existing full head-position
table plus regenerated movement matched the common reference within 5e-9 mm
for these covariates, with identical row order, sex and TIV. The existing common
file was not modified.

An earlier diagnostic input-branch comparison used two participants (one per arm) at
both phases, with derivative processing tag `sss`. Relative to the saved common
covariate head positions, maximum absolute differences in device x/y/z were
7.6713/17.4432/17.0312 mm for `derivatives-trans` and
0.4153/0.3847/1.2307 mm for `derivatives`. Neither branch reproduced the saved
values in this subset. Selecting the transformed directory therefore does not
by itself resolve the provenance discrepancy. The transformed-input option was subsequently removed. Saved covariates were
unchanged; no replacement was made. Metadata-only `read_info` fitting was verified against
`read_raw_fif(..., preload=False).info` on a transformed recording and produced
exactly identical sphere-fit results.

The builder also accepts `--headpos-file` and `--headmov-file` to read existing
legacy tables directly. There is no automatic fallback to external versions of
these tables, so a missing intermediate cannot silently select older data.

The default output is `data/common/meglong_covariates.tsv`. Existing covariate
columns are skipped. To rebuild independently without modifying that file,
use a fresh temporary output path, for example from the repository root:

```bash
python scripts/05_prepare_analysis_data/covariates/meglong_covariates_createtsv.py --output-file /tmp/camcan_covariates_check/meglong_covariates.tsv
```

The default selection adds sex, head position, head movement and TIV, in that
order. Use `--covariates` to select a subset. Missing P5 TIV is copied from
the same participant's P2 TIV; existing P5 estimates are retained. Other missing
source matches remain missing. The existing common table is not used to fill
missing values.


## Source parcel table and analysis directories

The current source-data chain is:

1. `scripts/05_prepare_analysis_data/sources/rest_band_tables.py` writes
   dataset-by-parcel CSVs such as `beta_power_aslongpaper.csv`,
   `beta_peak_frequency_aslongpaper.csv` and `exponent_aslongpaper.csv`.
2. `scripts/06_statistical_analyses/source/omnibus/lmeF_perm_parcels_rest.py`
   reads those CSVs and writes parcel-wise model comparisons and corrections.
3. The basic, one-covariate and all-covariate scripts in
   `scripts/06_statistical_analyses/source/parcelsavg/` read the same CSV
   directory plus the omnibus selection and F-weight statistics.

All these scripts currently use the following external directory, relative to
`dirs.mysandboxdatadir`:

```text
BIDS_long_p5_rest_arm1/derivatives/aperiodic_filt0.1-145Hz_fs300Hz/stats/
├── parcels/
│   ├── <measure>_aslongpaper.csv
│   └── lmeF_clusmass_finley_2betas_10000rand/
│       └── <parameter>/             # Observed and corrected omnibus statistics
└── parcelsavg/                     # Averaged-response analysis results
```

This source chain uses the directory without `trans_z44mm`. Sensor analyses
retain their separately configured transformed-data directories. The omnibus
currently requests 14 parameters, while each parcel-average script requests 11;
their configured correction families remain separate. The omnibus performs a
70-complete-subject eligibility check before processing a parameter. Its
across-parameter correction uses the eligible parameter set.

The shared Finley settings are at
`scripts/04_spectral_parameterisation/aperiodic_fitting_params_finley.json`.
Stage 04 fits, stage 05 sensor/control group-table exporters and the S06 source
exporter resolve this file relative to their own locations. Other external
inputs and legacy helper imports still require the setup described in the
README; this directory review did not execute fitting or permutation analyses.


## Phase 5 sleepiness and age

`scripts/06_statistical_analyses/sleepiness.py` adapts the original
`preprocessing/stier/sleepiness.py`. It reads the repository age table and an
external sleepiness/time CSV; the latter is not copied into the repository.
From the repository root:

```bash
python scripts/06_statistical_analyses/sleepiness.py --sleepiness-file /path/to/MEGSleepResults_time.csv
```

Optional `--age-file` and `--output-dir` arguments override the default
`data/common/meglong_rest_age.tsv` and `results/statistical_results/sleepiness/`
paths. Coefficient tables are saved as `sleepiness_age_lme_results.tsv` and
`sleepiness_age_afternoon_lme_results.tsv`. Existing files are protected unless
`--overwrite` is supplied.

The script retains the original manual score/time amendments, participant inner
join, mean-centred Phase 5 age, sleepiness standardisation using the sample SD,
and afternoon definition (session hour >= 12). It retains both original formulas:
`score ~ age + (1|subject)` and `score ~ age * afternoon + (1|subject)`.
This is a Phase 5-only analysis, generally with one observation per participant,
so the participant random intercept requires methodological review before running
or interpreting these models. The available inputs reproduce 132 rows for 131
participants, including one duplicate participant row; this is preserved and its
count is printed for review. Migration preserves the formulas rather than silently replacing them.
No spectral-parameter models are fitted by this script.


## Shared parcel and epoch helpers

`scripts/common/parcels.py` and `scripts/common/rest_epoch_config.py` are copied
from the working source directory. Parcel annotation ordering, ROI definitions,
and epoch constants/selection filenames are preserved. The parcel helper no
longer imports or registers the external `source` package for serialization;
repository helpers are importable from the workers' configured script paths.

The following callers import from `common.parcels` or `common.rest_epoch_config`:

- `scripts/02_preprocessing_sources/bad_epochs_stier_4s.py`
- `scripts/03_power_spectra/lcmv_parcels_psd/run_enigma_rest.py`
- `scripts/03_power_spectra/lcmv_parcels_psd/enigma_rest/rest_process.py`
- `scripts/05_prepare_analysis_data/sources/rest_band_tables.py`
- `scripts/06_statistical_analyses/source/omnibus/lmeF_perm_parcels_rest.py`

Their import roots resolve relative to `__file__`, and the STIER/ENIGMA worker
paths include the repository's `scripts/` directory. Dataset imports in these
entry points also use the existing `common.dataset`. External `maipy.mcgdirs`
and the ENIGMA-MEG installation remain separate runtime requirements.


## Single-recording head-centre test

`scripts/05_prepare_analysis_data/covariates/headcenter_test_createtsv.py` reads
only the original CC120049/P2 resting-state FIF metadata under the
`/imaging/camcan/ccrescan/BIDS/data` session-based BIDS tree. It uses the same
sphere fitting and units as the main head-centre generator and writes a separate
`data/derivatives/covariates/headpos_rest_test.tsv`. `--output-file` selects a
temporary destination; existing test output requires `--overwrite`. It does not
modify the normal head-position intermediates or common covariate table.
