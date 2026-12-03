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

The current checkout uses the following structure. Preserve these existing names, including the retained nested `stat/` and `source/04_stat/` directories; this is a map of the implementation, not an instruction to reorganise it.

```text
scripts/
├── 01_preprocessing_sensors/
│   ├── meg/                          # Custom cleaning and ICA scripts
│   │   └── mnebids/                  # Rest preprocessing configuration
│   └── emptyroom/mnebids/            # Empty-room preprocessing configuration
├── 02_preprocessing_sources/
│   ├── 01_prep_bem_forward/          # Anatomy/forward configuration and job launcher
│   └── bad_epochs_stier_4s.py        # Source epoch selection
├── 03_power_spectra/
│   ├── psd_rest.py                   # Sensor spectra
│   ├── psd_ecg.py                    # ECG preprocessing and spectra
│   ├── psd_emptyroom.py              # Empty-room spectra
│   └── 02_lcmv_parcels_psd/          # Source reconstruction and parcel spectra
│       └── enigma_rest/              # Rest-specific processing implementation
├── 04_spectral_parameterisation/
│   ├── sources/                     # Parcel spectral fitting and band assignment
│   ├── sens/specparam/              # Sensor fits, components, group tables and JSON
│   ├── ecg/                         # ECG fits and group/relative-power tables
│   └── emptyroom/                   # Empty-room fits, group tables and noise covariates
├── 05_prepare_analysis_data/
│   └── covariates/                  # Covariate-age analysis (already inferential)
├── 06_statistical_analyses/
│   ├── source/04_stat/
│   │   ├── rest_band_tables.py       # Dataset-by-parcel table assembly
│   │   ├── omnibus/                 # Parcel-wise omnibus tests and spatial correction
│   │   └── parcel_average/          # Basic, one-covariate and all-covariate LMEs
│   └── stat/
│       ├── omnibus/                 # Sensor-wise omnibus tests and spatial correction
│       └── sensoravg/               # Sensor-average, ECG and empty-room LMEs
├── 07_prepare_source_data/
│   ├── figures/                     # Reserved; currently empty
│   └── tables/                      # Reserved; currently empty
├── 08_figures/                      # Figure scripts and Figure 1 notebook
├── 09_tables/                       # Table 1 source-data generation and summary
└── common/
    └── dataset.py                   # Participant, age-factor and age-group helpers
data/
├── common/                          # Participant/arm, age and covariate TSV inputs
├── analysis_ready/                  # Reserved; currently empty
├── figure_source_data/              # Reserved; currently empty
└── tables_source_data/              # Includes table01_R1_source_data.tsv
results/
├── statistical_results/             # Destination for statistical outputs
├── figures/
│   └── supplementary/
└── tables/
    └── supplementary/
config/                              # Placeholder only; contains .gitkeep
docs/                                # Documentation and migration history
└── archive/initial_scaffold/         # Historical generic application scaffold
environment.yml                      # Inherited computational environment snapshot
```

Folder numbering gives the broad workflow, but some scripts combine responsibilities: the covariates script fits models, `rest_band_tables.py` assembles inputs within the statistics stage, and the Table 1 script generates both source data and a summary. Do not move or split them merely to enforce stage boundaries.

Empty directories shown above exist locally but are not necessarily preserved by Git. Add placeholders only when needed to preserve intended destinations. Do not treat an empty stage as an implemented workflow.

Use `data/common/` for the included common TSV inputs, `data/analysis_ready/` for prepared analysis inputs, and the separate `data/figure_source_data/` and `data/tables_source_data/` destinations for manuscript source data. Generated outputs belong in the corresponding `results/` directories, with supplementary figures/tables under their `supplementary/` subdirectories. Many current scripts still read or write external derivatives or files beside the scripts; these destinations describe the intended local layout, not completed path integration.

### Current integration limitations

- This is a collection of research scripts, not an installed Python package or a validated end-to-end runner. Numbered stages are filesystem directories, not Python import paths.
- Several scripts retain `source.dataset` imports although the included helper is `scripts/common/dataset.py`. `source.parcels` and `source.rest_epoch_config` are also referenced but are not included in this repository. Do not silently resolve these from neighbouring working repositories.
- External `maipy.mcgdirs`, hard-coded filesystem roots and old `sys.path` calculations remain in use. Inspect each entry point before execution; `config/` is not yet a central configuration system.
- The source-fitting script retains a stale JSON reference. The included Finley settings file is `scripts/04_spectral_parameterisation/sens/specparam/aperiodic_fitting_params_finley.json`. Preserve its contents when repairing its reference.
- README paths still describe the former `code/` layout and previous data/results locations. The migration documents record older layouts; `docs/workflow.md` and `docs/data_dictionary.md` are currently empty. Check the filesystem and code when documentation disagrees.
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

The inherited `environment.yml` has not been validated for this checkout. Runtime requirements vary by stage and include R/pymer4, MNE-BIDS-Pipeline, FreeSurfer, the modified ENIGMA-MEG installation, specparam and local SLURM infrastructure. Do not install the archived scaffold's requirements as the research environment or upgrade scientific APIs solely to make imports pass.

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
- `.gitignore` excludes `data/raw/`, `data/derivatives/` and generated `results/` contents (except directory placeholders); it does not exclude all participant-level TSVs or scientific files written beside scripts. Existing tracked TSVs do not establish permission to add further participant data.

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

- `README.md`: overview and runtime caveats; its directory tree and file links need alignment with the current `scripts/` layout.
- `docs/workflow.md`: reserved for workflow and script dependencies; currently empty.
- `docs/data_dictionary.md`: reserved for dataset definitions and units; currently empty.
- `docs/provenance.md` and `docs/methods_layout_changes.md`: historical migration records, not a current directory map.
- `environment.yml`: inherited computational environment snapshot, not a verified installation.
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