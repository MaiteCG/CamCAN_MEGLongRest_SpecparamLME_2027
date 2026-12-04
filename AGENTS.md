# AGENTS.md

## Project overview

This repository contains the analytical code accompanying the manuscript:

**Longitudinal versus Cross-sectional Effects of Age on MEG Power Spectra Parameters: Implications for Normative Models and Brain Ageing**

The study investigates cross-sectional and longitudinal age-related differences in periodic and aperiodic components of resting-state MEG power spectra using data from Phases 2 and 5 of the Cambridge Centre for Ageing and Neuroscience (Cam-CAN).

The repository is intended to support scientific transparency, computational reproducibility and reuse of the analytical procedures.

The existing scripts were developed for the original analyses. Refactoring should prioritise reproducibility and maintainability without altering the scientific results.

## 1. General principles

- Scientific correctness takes priority over code brevity, elegance and computational optimisation.
- Preserve the existing analytical behaviour unless a methodological change is explicitly requested.
- Distinguish between code refactoring, bug fixing and changes to the scientific methodology.
- Do not silently correct suspected methodological problems. Describe the issue and its potential implications before implementing a change.
- Avoid unnecessary changes to unrelated scripts.
- Prefer simple, transparent and maintainable implementations over unnecessary abstraction.
- Do not assume that existing documentation is correct when it conflicts with the implementation. Report inconsistencies.

## 2. Scientific constraints

Do not change the following without explicit approval:

- Participant inclusion and exclusion criteria.
- Definitions of baseline and follow-up sessions.
- MEG preprocessing parameters.
- Source-reconstruction and beamforming parameters.
- Spectral estimation and parametrisation settings.
- Frequency-band definitions and peak-selection criteria.
- Spectral power units, normalisation and transformations.
- Statistical model specifications.
- Predictor centring, scaling and categorical contrast coding.
- Permutation procedures and randomisation schemes.
- Multiple-comparison correction methods and families of statistical tests.
- Eligibility criteria for parcel-level and sensor-level statistical analyses.
- Definitions of significant parcels and sensors.
- Procedures for aggregating data across parcels, sensors, participants or sessions.

If a potential error is identified in any of these procedures, explain the problem and propose a solution before modifying the implementation.

## 3. Longitudinal data conventions

- Phase 2 corresponds to the baseline assessment.
- Phase 5 corresponds to the follow-up assessment.
- `A0` represents age at baseline and is constant within participants.
- `dA` represents elapsed time since baseline and is zero at baseline.
- These definitions describe the uncentred input data. Several models subsequently centre `A0` and `dA` within the retained sample; preserve that sample and the saved centring constants. Centred baseline `dA` need not be zero.
- Session labels include `p2`/`p5` and `P2`/`P5`, and session columns include `session` and `phase`. Validate and explicitly map these at script boundaries; do not assume one convention throughout the repository.
- Preserve the pairing between participant observations across sessions.
- Distinguish participant-level variables from recording-level variables.
- Do not treat repeated observations from the same participant as independent unless explicitly required by the analysis.
- Missing spectral peaks must not be interpreted as zero oscillatory power.
- Preserve missing-value patterns when restructuring datasets.
- Distinguish missing estimates from estimates excluded from statistical testing.

## 4. Repository organisation

The current checkout uses the following structure. Preserve these existing names, including `sources/` in data preparation and spectral parameterisation and `source/` in statistical analyses; this is a map of the implementation, not an instruction to reorganise it. Generated caches and operating-system files are omitted. Output files listed below are present locally. Manuscript figure PNGs and table PNG/TSV files are included in Git; other generated results remain ignored.

```text
scripts/
├── 01_preprocessing_sensors/            # Sensor and empty-room preprocessing
│   ├── emptyroom/
│   │   └── mnebids/
│   │       └── config_emptyroom.py
│   └── meg/
│       ├── mnebids/
│       │   └── config_rest.py
│       ├── custom_bad_epochs.py
│       ├── custom_icaartifacts_schmidt.py
│       ├── custom_icastep.py
│       ├── custom_remove_allbutecg04.py
│       └── custom_remove_icaartifacts.py
├── 02_preprocessing_sources/            # Anatomy/forward setup and epoch rejection
│   ├── prep_bem_forward/
│   │   ├── config_camcanmeg_rest.py
│   │   └── send_pipeline_jobs.py
│   └── bad_epochs_stier_4s.py
├── 03_power_spectra/                    # Sensor, ECG, empty-room and parcel spectra
│   ├── lcmv_parcels_psd/                # ENIGMA-MEG source reconstruction and parcel PSDs
│   │   ├── enigma_rest/
│   │   │   ├── __init__.py
│   │   │   └── rest_process.py          # Adapted ENIGMA-MEG implementation
│   │   ├── README.md
│   │   └── run_enigma_rest.py           # LCMV/parcel-PSD launcher
│   ├── psd_ecg.py
│   ├── psd_emptyroom.py
│   └── psd_rest.py
├── 04_spectral_parameterisation/        # Spectral fits and shared Finley settings
│   ├── ecg/
│   │   ├── specparam_ecg.py
│   │   └── specparam_ecg_logrelpow.py
│   ├── emptyroom/
│   │   ├── specparam_emptyroom.py
│   │   └── specparam_emptyroom_logdiffaper.py
│   ├── sens/
│   │   ├── specparam_components.py
│   │   └── specparam_rest.py
│   ├── sources/
│   │   └── fooof_on_parcels_rest.py
│   └── aperiodic_fitting_params_finley.json
├── 05_prepare_analysis_data/            # Demographics, covariates and group tables
│   ├── covariates/                      # Head-position/movement generation and assembly
│   │   ├── headcenter_createtsv.py      # Raw/untransformed head-centre extraction
│   │   ├── headcenter_test_createtsv.py # Single-recording diagnostic
│   │   ├── headmov_createtsv.py         # Head-movement summaries
│   │   └── meglong_covariates_createtsv.py # Final covariate-table assembly
│   ├── sens/
│   │   ├── specparam_ecg_grouptsv.py
│   │   ├── specparam_ecg_relpow_grouptsv.py
│   │   ├── specparam_emptyroom_grouptsv.py
│   │   └── specparam_rest_grouptsv.py
│   ├── sources/
│   │   └── rest_band_tables.py
│   └── prepare_demographics.py
├── 06_statistical_analyses/             # Omnibus, averaged-response and control models
│   ├── covariates/
│   │   └── meglong_covariates_LME_age_updated.py
│   ├── sens/
│   │   ├── omnibus/                     # Sensor-wise omnibus tests and correction
│   │   │   └── new_lmeF_perm_topo.py
│   │   └── sensoravg/                   # Sensor-average, ECG and empty-room models
│   │       ├── new_lme_sexint_perm_ecg_resid.py
│   │       ├── new_lme_sexint_perm_emptyroom_resid.py
│   │       └── new_lme_sexint_perm_topoavg_resid.py
│   ├── source/
│   │   ├── omnibus/                     # Parcel-wise omnibus tests and correction
│   │   │   └── lmeF_perm_parcels_rest.py
│   │   └── parcelsavg/                  # Basic and extended parcel-average models
│   │       ├── new_lme_sexint_1cov_perm_parcelsavg_resid.py
│   │       ├── new_lme_sexint_allcov_perm_parcelsavg_resid.py
│   │       └── new_lme_sexint_perm_parcelsavg_resid.py
│   └── sleepiness.py
├── 07_prepare_source_data/              # Manuscript figure/table source-data exporters
│   ├── figures/
│   │   ├── supplementary/
│   │   │   ├── prepare_figure_s02_source_data.py
│   │   │   ├── prepare_figure_s03_source_data.py
│   │   │   ├── prepare_figure_s04_source_data.py
│   │   │   ├── prepare_figure_s05_source_data.py
│   │   │   ├── prepare_figure_s06_source_data.py
│   │   │   ├── prepare_figure_s07_source_data.py
│   │   │   ├── prepare_figure_s08_source_data.py
│   │   │   └── prepare_figure_s09_source_data.py
│   │   ├── prepare_figure_02_03_source_data.py
│   │   └── prepare_figure_04_source_data.py
│   └── tables/
│       ├── supplementary/
│       │   ├── prepare_table_s02_source_data.py
│       │   ├── prepare_table_s03_source_data.py
│       │   ├── prepare_table_s04_source_data.py
│       │   ├── prepare_table_s05_source_data.py
│       │   ├── prepare_table_s06_source_data.py
│       │   ├── prepare_table_s07_source_data.py
│       │   ├── prepare_table_s08_source_data.py
│       │   ├── prepare_table_s09_source_data.py
│       │   ├── prepare_table_s10_source_data.py
│       │   ├── prepare_table_s11_source_data.py
│       │   ├── prepare_table_s12_source_data.py
│       │   ├── prepare_table_s13_source_data.py
│       │   ├── prepare_table_s14_source_data.py
│       │   └── prepare_table_s15_source_data.py
│       └── prepare_table_02_03_04_source_data.py
├── 08_figures/                          # Main and supplementary figures
│   ├── supplementary/
│   │   ├── figure_s02.py
│   │   ├── figure_s03.py
│   │   ├── figure_s04.py
│   │   ├── figure_s05.py
│   │   ├── figure_s06.py
│   │   ├── figure_s07.py
│   │   ├── figure_s08.py
│   │   └── figure_s09.py
│   ├── figure_01.py
│   ├── figure_02.py
│   ├── figure_03.py
│   └── figure_04.py
├── 09_tables/                           # Main and supplementary tables
│   ├── supplementary/
│   │   ├── table_s02.py
│   │   ├── table_s03.py
│   │   ├── table_s04.py
│   │   ├── table_s05.py
│   │   ├── table_s06.py
│   │   ├── table_s07.py
│   │   ├── table_s08.py
│   │   ├── table_s09.py
│   │   ├── table_s10.py
│   │   ├── table_s11.py
│   │   ├── table_s12.py
│   │   ├── table_s13.py
│   │   ├── table_s14.py
│   │   └── table_s15.py
│   ├── table_01.py
│   ├── table_02.py
│   ├── table_03.py
│   ├── table_04.py
│   └── table_style.py
└── common/                              # Shared participant, parcel and epoch helpers
    ├── __init__.py
    ├── dataset.py
    ├── parcels.py
    └── rest_epoch_config.py
data/
├── common/                          # Participant/arm, age and covariate inputs
│   ├── meglong_rest_subjects.tsv
│   ├── meglong_rest_age.tsv
│   └── meglong_covariates.tsv
├── analysis_ready/
│   └── demographics.tsv
├── figure_source_data/
│   ├── figures_02_03_total_parcel_power.tsv
│   ├── figures_02_03_periodic_parcel_power.tsv
│   ├── figure_04_parcel_statistics.tsv
│   ├── figure_04_parcel_averages.tsv
│   ├── figure_04_age_effect_statistics.tsv
│   └── supplementary/              # Figure S02–S09 source data
│       ├── figure_s02_p2_source_data.csv
│       ├── figure_s02_p5_source_data.csv
│       ├── figure_s03_r_squared_source_data.csv
│       ├── figure_s03_theta_band_power_source_data.csv
│       ├── figure_s03_theta_peak_freq_source_data.csv
│       ├── figure_s04_barplot_summary_fixed.tsv
│       ├── figure_s04_barplot_summary_knee.tsv
│       ├── figure_s04_individual_values_fixed.tsv
│       ├── figure_s04_individual_values_knee.tsv
│       ├── figure_s04_lme_results_combined_grad.tsv
│       ├── figure_s04_topography_means_fixed.tsv
│       ├── figure_s04_topography_means_knee.tsv
│       ├── figure_s05_p2_source_data.csv
│       ├── figure_s05_p5_source_data.csv
│       ├── figure_s06_source_data_grad.tsv
│       ├── figure_s06_source_data_parcels.tsv
│       ├── figure_s07_source_data.tsv
│       ├── figure_s08_age_effect_statistics.tsv
│       ├── figure_s08_bar_summaries.tsv
│       ├── figure_s08_sensor_averages.tsv
│       ├── figure_s08_sensor_statistics.tsv
│       ├── figure_s09_age_effect_statistics.tsv
│       ├── figure_s09_parcel_averages.tsv
│       └── figure_s09_parcel_statistics.tsv
├── fieldtrip/
│   └── template/
│       └── layout/
│           └── neuromag306mag.lay    # Sensor topography layout
├── freesurfer_files/
│   └── fsaverage/
│       ├── surf/                    # lh/rh inflated surfaces and curvature
│       └── label/                   # lh/rh aparc_sub annotations
└── tables_source_data/              # Main and supplementary statistics
    ├── table_02_exponent_basic.tsv
    ├── table_02_exponent_emptyroom.tsv
    ├── table_02_exponent_cardiac.tsv
    ├── table_02_exponent_sixcovariate.tsv
    ├── table_03_alpha_power_basic.tsv
    ├── table_03_alpha_power_emptyroom.tsv
    ├── table_03_alpha_power_cardiac.tsv
    ├── table_03_alpha_power_sixcovariate.tsv
    ├── table_03_alpha_frequency_basic.tsv
    ├── table_03_alpha_frequency_emptyroom.tsv
    ├── table_03_alpha_frequency_cardiac.tsv
    ├── table_03_alpha_frequency_sixcovariate.tsv
    ├── table_04_beta_power_basic.tsv
    ├── table_04_beta_power_emptyroom.tsv
    ├── table_04_beta_power_cardiac.tsv
    ├── table_04_beta_power_sixcovariate.tsv
    ├── table_04_beta_frequency_basic.tsv
    ├── table_04_beta_frequency_emptyroom.tsv
    ├── table_04_beta_frequency_cardiac.tsv
    ├── table_04_beta_frequency_sixcovariate.tsv
    └── supplementary/              # Table S02–S15 source data
        ├── table_s02_source_data.tsv
        ├── table_s03_source_data.tsv
        ├── table_s04_source_data.tsv
        ├── table_s05_source_data.tsv
        ├── table_s06_source_data.tsv
        ├── table_s07_source_data.tsv
        ├── table_s08_source_data.tsv
        ├── table_s09_source_data.tsv
        ├── table_s10_source_data.tsv
        ├── table_s11_source_data.tsv
        ├── table_s12_source_data.tsv
        ├── table_s13_source_data.tsv
        ├── table_s14_source_data.tsv
        └── table_s15_source_data.tsv
results/
├── statistical_results/             # Statistical exports; populated when run
├── figures/
│   ├── Figure_01.png
│   ├── Figure_02.png
│   ├── Figure_03.png
│   ├── Figure_04.png
│   └── supplementary/
│       ├── Figure_S02.png
│       ├── Figure_S03.png
│       ├── Figure_S04.png
│       ├── Figure_S05.png
│       ├── Figure_S06.png
│       ├── Figure_S07.png
│       ├── Figure_S08.png
│       └── Figure_S09.png
└── tables/
    ├── Table_01.{tsv,png}
    ├── Table_02.{tsv,png}
    ├── Table_03.{tsv,png}
    ├── Table_04.{tsv,png}
    └── supplementary/
        ├── Table_S02.{tsv,png}
        ├── Table_S03.{tsv,png}
        ├── Table_S04.{tsv,png}
        ├── Table_S05.{tsv,png}
        ├── Table_S06.{tsv,png}
        ├── Table_S07.{tsv,png}
        ├── Table_S08.{tsv,png}
        ├── Table_S09.{tsv,png}
        ├── Table_S10.{tsv,png}
        ├── Table_S11.{tsv,png}
        ├── Table_S12.{tsv,png}
        ├── Table_S13.{tsv,png}
        ├── Table_S14.{tsv,png}
        └── Table_S15.{tsv,png}
config/                              # Placeholder only; contains .gitkeep
docs/                                # Workflow, data dictionary and migration records
├── workflow.md
├── data_dictionary.md
├── provenance.md
├── methods_layout_changes.md
└── archive/initial_scaffold/         # Historical generic application scaffold
environment.yml                      # Historical sensor preprocessing/head covariates
environment_pymer4.yml               # Main environment for most analyses
environment_enigmameg.yml            # ENIGMA-MEG source-processing environment
```

`{tsv,png}` denotes two same-basename output files. The tree includes local
generated outputs. Manuscript figure PNGs and table PNG/TSV files are included
in Git; other result files remain ignored except directory placeholders.
Supplementary figures span S02–S09 and supplementary tables span S02–S15.


Folder numbering gives the broad workflow. Covariate construction and group/parcel table assembly are in stage 05; covariate-age models and source/sensor inference are in stage 06. Demographics follow `scripts/05_prepare_analysis_data/prepare_demographics.py` → `data/analysis_ready/demographics.tsv` → `scripts/09_tables/table_01.py` → `results/tables/Table_01.tsv`. The combined Table 1 script, Figure R1 scripts and Figure 1 notebook are no longer present in this checkout. Current figure entry points are `scripts/08_figures/figure_01.py` through `figure_04.py`, plus `supplementary/figure_s02.py` through `figure_s09.py`; figure source-data exporters are under stage 07. Table entry points cover Tables 01–04 and S02–S15, and use `scripts/09_tables/table_style.py` to generate PNG companions to their formatted TSVs. Figures 4, S08 and S09 use temporary panel images and retain only their combined PNGs.

Empty directories shown above exist locally but are not necessarily preserved by Git. Add placeholders only when needed to preserve intended destinations. Do not treat an empty stage as an implemented workflow.

Use `data/common/` for the included common TSV inputs, `data/analysis_ready/` for prepared analysis inputs, and the separate `data/figure_source_data/` and `data/tables_source_data/` destinations for manuscript source data. Generated outputs belong in the corresponding `results/` directories, with supplementary figures/tables under their `supplementary/` subdirectories. Many current scripts still read or write external derivatives or files beside the scripts; these destinations describe the intended local layout, not completed path integration.

### Current integration limitations

- `environment.yml` records the historical sensor-preprocessing and head-covariate environment (MNE 1.9.0). Current head-centre scripts call the installed MNE implementation; MNE 1.12.1 uses a different sphere fit. Reproduce historical coordinates with the historical fitting method and dependencies, and do not silently replace saved covariates with newer-fit values.
- Raw BIDS inputs, anatomical reconstructions and supplied upstream derivatives may originate from data providers. Their upstream processing is outside this repository's scope; document provenance and confirmed availability rather than assuming that a future data release includes them.
- This is a collection of research scripts, not an installed Python package or a validated end-to-end runner. Numbered stages are filesystem directories, not Python import paths.
- Shared dataset, parcel and rest-epoch helpers are included in `scripts/common/`. Their STIER, ENIGMA, parcel-table and source omnibus callers use repository-local imports. Some other scripts retain `source.dataset` imports; do not silently resolve these from neighbouring working repositories.
- External `maipy.mcgdirs`, hard-coded filesystem roots and old `sys.path` calculations remain in use. Inspect each entry point before execution; `config/` is not yet a central configuration system.
- The Finley settings file is `scripts/04_spectral_parameterisation/aperiodic_fitting_params_finley.json`, matching the current source-fitting script's Finley reference. Check other profile-specific references separately and preserve scientific settings when repairing paths.
- The migration documents record older layouts. `docs/workflow.md` and `docs/data_dictionary.md` cover demographics, Figures 1–4 and S02–S09, and Tables 1–4 and S02–S15. They document the prepared manuscript outputs rather than a validated end-to-end analysis pipeline. Some documentation and docstrings still refer to removed historical scripts or previous exporter filenames. Check the filesystem and code when documentation disagrees.
- `docs/archive/initial_scaffold/` is historical material, not the active workflow, dependency specification or test suite.

Avoid unnecessary duplication of scripts or datasets.

If an existing statistical or descriptive analysis script generates the complete numerical content of a published table, an additional table-formatting script is not required.

## 5. Coding conventions

- Follow PEP 8 conventions for Python code where practical.
- Preserve meaningful scientific variable names, including `A0` and `dA`.
- Use descriptive function and variable names.
- Include docstrings for functions, particularly those implementing scientific computations.
- Document function inputs, outputs, units and array dimensions where relevant.
- Use comments to explain methodological decisions rather than merely restating the code.
- Use `pathlib` for filesystem paths where practical.
- Avoid hard-coded absolute paths in shareable scripts.
- Use configuration files or command-line arguments for dataset locations.
- Use `if __name__ == "__main__":` for executable Python scripts where appropriate.
- Do not introduce new software dependencies unless justified.
- Preserve compatibility with the documented computational environment.

### Figure typography

Every Python script that generates figures for this project must explicitly include the following settings before creating its figures:

```python
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Nimbus Sans"]
```

Use `import matplotlib.pyplot as plt`. Apply these settings after any style/theme configuration that could override them, including inside a local `plt.rc_context` when used. Preserve these settings when creating, extracting or refactoring figure scripts.

Keep these font settings active through rendering and `savefig`. If a local `plt.rc_context` is used, save the figure inside that context or explicitly assign Nimbus Sans to the text artists; returning the figure and saving after the context exits can resolve generic `sans-serif` text using a different font.


### Publication table PNGs

- Every current and future manuscript table script must save both its formatted
  TSV and a publication PNG with the same basename in `results/tables/` (or
  `results/tables/supplementary/` for supplementary tables).
- Use `scripts/09_tables/table_style.py::save_table_png` to retain the approved
  Supplementary Table S03 appearance: Nimbus Sans, 11-point text, white background,
  bold headings and first-column labels, light-grey section rows, a thin rule
  below the column headings, and no body grid lines. Save at 300 dpi.
- Adapt figure width, column widths, header rows and height to the table content;
  keep grouped headings legible and avoid clipped or overlapping text.
- Render scientific notation with multiplication signs and superscript exponents.
  Bold corrected p-values below 0.05 using the saved numerical correction values,
  without changing the correction column or family selected by that table.
  The renderer supports inline `**...**` markers for this display styling.
- Keep numerical calculations, source-data precision and existing TSV formatting
  unchanged when adding PNG output. Apply display styling to a separate copy of
  formatted rows if necessary, as in S02.
- Keep the shared renderer's Nimbus Sans settings active through `savefig`.
  New table scripts should reuse this renderer rather than duplicate its styling.
- When changing table rendering, regenerate the affected PNGs, visually inspect
  the layouts, and verify that the numerical TSV contents are unchanged.

## 6. Data and output conventions

- Use TSV files for tabular datasets where practical.
- Preserve full numerical precision in saved statistical results.
- Apply rounding only when generating publication-formatted outputs.
- Store numerical p-values rather than formatted strings.
- Preserve uncorrected and corrected p-values as separate variables.
- Include participant counts and observation counts where relevant.
- Make missing-data conventions explicit.
- Preserve unique identifiers and data alignment when merging datasets.
- Validate merge operations to prevent accidental duplication or loss of observations.
- Avoid overwriting existing scientific results without explicit authorisation.

## 7. Reproducibility

- Separate data preparation, statistical analysis and figure generation where practical.
- Figure-generation scripts should use saved source data and should not require rerunning computationally expensive analyses.
- Make random seeds explicit and configurable where relevant.
- Preserve the original randomisation procedure during refactoring.
- Preserve saved permutation schemes, sample/parameter ordering, model-input manifests and residualisation metadata. Do not reuse cached permutations after changing their inputs or settings without checking compatibility.
- In the residualised sex-interaction models, the projection uses unweighted OLS against `A0 * dA + sex` on the retained centred sample. Preserve contrast coding, projection coefficients, selected parcels/sensors and averaging weights. Residualisation changes the interpretation of baseline coefficients even when the full model column space is preserved.
- Keep omnibus spatial correction and averaged-response max-absolute-t correction distinct. Preserve each script's actual parameter eligibility and effect-specific correction families; do not infer a universal test count from the manuscript or folder names.
- Document software dependencies and version requirements.
- Ensure that each published figure and table can be traced to its generating scripts and input datasets.
- Update the workflow and data dictionary when changes affect documented inputs, outputs or variable definitions.

## 8. Testing and validation

When refactoring existing analytical code:

- Compare the original and revised outputs whenever possible.
- Verify that participant counts, session counts and missing-value patterns remain unchanged.
- Verify that numerical estimates and statistical results remain equivalent within an appropriate, documented numerical tolerance.
- Check data dimensions, ordering and identifiers.
- Use small or synthetic datasets for preliminary testing.
- Do not run computationally expensive analyses, including full permutation tests or MEG processing pipelines, without explicit authorisation.

If the original analysis cannot be executed because data or dependencies are unavailable, state this limitation. Do not claim numerical equivalence without verification.

There is no dedicated active test suite or unified test command in this checkout. Start documentation/path reviews with static checks. Inspect module-level code before importing scripts or invoking `--help`: some perform setup or data access outside a main guard, and execution defaults can submit SLURM jobs, run permutations or overwrite outputs. Only execute a confirmed CLI with understood side effects.

The exported `environment_pymer4.yml` and `environment_enigmameg.yml` have not been validated end to end for this checkout. Runtime requirements vary by stage and include R/pymer4, MNE-BIDS-Pipeline, FreeSurfer, the modified ENIGMA-MEG installation, specparam and local SLURM infrastructure. Do not install the archived scaffold's requirements as the research environment or upgrade scientific APIs solely to make imports pass.

## 9. Data protection

The original Cam-CAN datasets and some derived datasets may be subject to data-access and data-sharing restrictions.

- Do not upload or commit restricted participant-level data.
- Do not upload raw MEG or MRI recordings.
- Do not expose participant identifiers, credentials or confidential information.
- Do not transfer research data to external services without explicit authorisation.
- Do not modify or delete original research datasets.
- Use synthetic or explicitly authorised data for public examples and tests.
- Check which files are staged before committing.
- Respect the repository's `.gitignore` and data-sharing documentation.
- `.gitignore` excludes `data/raw/`, `data/derivatives/` and generated `results/` contents except manuscript `Figure_*.png`/`Figure_S*.png`, `Table_*.png`/`Table_*.tsv`/`Table_S*.png`/`Table_S*.tsv` in their main/supplementary folders, and directory placeholders. It does not exclude all participant-level TSVs or scientific files written beside scripts. Permission to include manuscript figures/tables does not establish permission to add further participant data.

## 10. Version control and reporting changes

- Do not commit, push or publish changes unless explicitly requested.
- Do not revert unrelated user changes.
- Do not delete original analysis scripts unless explicitly requested.
- Keep changes focused on the requested task.
- Before substantial refactoring, identify the affected scripts and expected changes.
- After implementing changes, summarise:
  - Files modified.
  - Purpose of the modifications.
  - Whether analytical behaviour was changed.
  - Tests and validation performed.
  - Tests that could not be performed.
  - Remaining limitations or potential issues.

## 11. Documentation

Consult the following files when available:

- `README.md`: repository layout, analysis entry points, figure/table workflow and runtime caveats.
- `docs/workflow.md`: demographics, Table 1 and Figures 1–4 commands and dependencies; broader analysis documentation remains incomplete.
- `docs/data_dictionary.md`: demographics and figure source-data definitions, units and transformations; other datasets remain to be documented.
- `docs/provenance.md` and `docs/methods_layout_changes.md`: historical migration records, not a current directory map.
- `environment.yml`: historical sensor preprocessing/head covariates; `environment_pymer4.yml`: most current analyses; `environment_enigmameg.yml`: ENIGMA-MEG source processing. Exported specifications are not verified end-to-end installations.
- `config/`: reserved for future shared configuration; current settings remain in scripts and external local modules.

Documentation should reflect the implemented analysis rather than an assumed or proposed workflow.

When the code, documentation and manuscript disagree, report the discrepancy and request clarification before making changes that could affect scientific conclusions.

## 12. Repository migration

The repository is currently being reorganised from the original research analysis directories into a structured, reproducible workflow.

Some scripts retain historical filenames, directory structures and dependencies.

The current location of a script does not necessarily reflect its final intended location.

Do not automatically relocate or rename scripts solely because their current location differs from the proposed repository organisation.

Before moving a script, identify its inputs, outputs, imports, dependencies and any other scripts that reference it.

Preserve the scientific computations and numerical outputs during migration.

Avoid creating duplicate versions of analysis scripts unless explicitly requested.

Update affected paths, documentation and configuration files when relocating scripts.

Record substantial structural changes in the repository migration history.

Empty directories reserved for future stages should not be removed merely because they are currently unused.
