# camcan_meglongrest_specparamlme_2027

Research code for the updated CamCAN longitudinal resting-state MEG paper, covering source-level spectral parametrisation and linear mixed-effects (LME) analyses, with sensor-level, ECG and empty-room robustness analyses.

## Status

The repository contains preprocessing and spectral-analysis code inherited from the 2026 repository, imported source-analysis scripts, and residualised sex-interaction models for source, sensor, ECG and empty-room data. The source workflow is organised into four numbered stages. Shared participant/age helpers and a separate analysis of age effects on head position, movement and total intracranial volume (TIV) are also included.

The scripts retain settings and imports from the working analysis directories. Some helper modules and relocated paths still need integration before this is a standalone, reproducible pipeline; see [Environment and execution](#environment-and-execution). Analysis execution and result reproduction have not been validated for this checkout.

[Provenance](docs/provenance.md) and [layout changes](docs/methods_layout_changes.md) record the initial migration. Their descriptions of pending source imports and earlier paths are historical; the layout and entry points below describe the current checkout. The initial generic application scaffold is preserved in `docs/archive/initial_scaffold/`.

## Directory structure

```text
code/
├── prep/
│   ├── meg/                       # MNE-BIDS configuration and custom cleaning
│   │   └── mnebids/
│   └── emptyroom/mnebids/          # Empty-room preprocessing configuration
├── source/
│   ├── 01_prep_bem_forward/        # MNE-BIDS configuration and SLURM launcher
│   ├── 02_lcmv_parcels_psd/        # Source reconstruction and parcel spectra
│   │   └── enigma_rest/            # Rest-specific ENIGMA processing class
│   ├── 03_specparam/              # Parcel spectral fitting and band assignment
│   └── 04_stat/
│       ├── rest_band_tables.py     # Assemble dataset-by-parcel parameter tables
│       ├── omnibus/               # Parcel-wise omnibus F-tests and TFCE
│       └── parcel_average/        # Basic, one-covariate and all-covariate LMEs
├── sens/
│   ├── psd/                       # Sensor spectra
│   ├── specparam/                 # Fits, components, group tables and settings
│   └── stat/
│       ├── omnibus/               # Sensor-wise omnibus F-tests and TFCE
│       └── sensoravg/             # Sensor-average, ECG and empty-room LMEs
├── ecg/
│   ├── psd/                       # Combined ECG preprocessing and PSD
│   └── specparam/                 # ECG fits, relative powers and group tables
├── emptyroom/
│   ├── psd/                       # Empty-room spectra
│   └── specparam/                 # Fits, group tables and noise covariates
├── covariates/                    # Age effects on head position, movement and TIV
└── common/
    └── dataset.py                 # Participant lists, age factors and age groups
config/                            # Reserved for central settings; currently empty
data/
├── meglong_rest_subjects.tsv       # Participant list and acquisition arm
├── meglong_rest_age.tsv            # Phase-specific ages
└── meglong_covariates.tsv          # Participant/session covariates
results/                           # Generated outputs, ignored by Git
├── main/{figures,tables}/
└── supplemental/{figures,tables}/
docs/                              # Migration history and archived scaffold
environment.yml                    # Inherited environment snapshot
```

ECG and empty-room preprocessing, spectra and covariate construction have separate folders. Their direct statistical controls are currently located alongside the sensor-average analyses in `code/sens/stat/sensoravg/`. Correction routines remain embedded in analysis scripts; `code/common/` currently contains dataset helpers only.

## Methods-to-code guide

| Methods section | Main step | Current entry points |
| --- | --- | --- |
| 2.3 | MEG preprocessing | [code/prep/meg/](code/prep/meg/) |
| 2.4 | ECG preprocessing and PSD | [psd_ecg.py](code/ecg/psd/psd_ecg.py) |
| 2.5 | Empty-room preprocessing and PSD | [configuration](code/prep/emptyroom/mnebids/config_emptyroom.py), [psd_emptyroom.py](code/emptyroom/psd/psd_emptyroom.py) |
| 2.6 | Anatomy, BEM and forward modelling | [code/source/01_prep_bem_forward/](code/source/01_prep_bem_forward/) |
| 2.6 | LCMV reconstruction and parcel spectra | [code/source/02_lcmv_parcels_psd/](code/source/02_lcmv_parcels_psd/) |
| 2.7 | Spectral parametrisation | [source](code/source/03_specparam/), [sensor](code/sens/specparam/), [ECG](code/ecg/specparam/), [empty-room](code/emptyroom/specparam/) |
| 2.8 | Parcel tables and omnibus tests | [rest_band_tables.py](code/source/04_stat/rest_band_tables.py), [source omnibus](code/source/04_stat/omnibus/) |
| 2.8 | Parcel-average basic and extended LMEs | [code/source/04_stat/parcel_average/](code/source/04_stat/parcel_average/) |
| 2.8 | Sensor omnibus and averaged/control models | [sensor omnibus](code/sens/stat/omnibus/), [sensor-average and controls](code/sens/stat/sensoravg/) |
| Supplementary covariate analysis | Age effects on head position, movement and TIV | [meglong_covariates_LME_age_updated.py](code/covariates/meglong_covariates_LME_age_updated.py) |
| 2.9 | Other controls | Per-script interpolation, peak, cohort and ICA-selection settings; no dedicated control-wrapper directory |
| 2.10 | Multiple-comparison correction | TFCE and max-T implementations within the statistical scripts; covariate-age corrections within their own script |

### Preprocessing and spectra

Start MEG preprocessing with [config_rest.py](code/prep/meg/mnebids/config_rest.py). The custom scripts in [code/prep/meg/](code/prep/meg/) cover transient/muscle artefact detection, ICA fitting, ocular/cardiac component identification and component removal. The cardiac-component-only control uses `custom_remove_allbutecg04.py`. Review branch-specific head-position transformation and filtering settings before processing source or sensor data.

[psd_rest.py](code/sens/psd/psd_rest.py) estimates sensor spectra. ECG filtering, resampling and PSD estimation are combined in [psd_ecg.py](code/ecg/psd/psd_ecg.py). Empty-room recordings use their [MNE-BIDS configuration](code/prep/emptyroom/mnebids/config_emptyroom.py) and [PSD script](code/emptyroom/psd/psd_emptyroom.py). Their spectral-parametrisation folders contain fitting and group-table scripts, including ECG relative-power and empty-room noise-covariate construction.

### Source workflow

Run the numbered stages in order after configuring paths and supplying the required preprocessing/anatomical derivatives:

1. [01_prep_bem_forward](code/source/01_prep_bem_forward/) contains `config_camcanmeg_rest.py` and `send_pipeline_jobs.py`. The launcher submits selected MNE-BIDS-Pipeline steps to SLURM; its current active step is forward modelling, with a restricted participant/session selection. Existing FreeSurfer reconstructions are required; a standalone `recon-all` launcher is not included.
2. [run_enigma_rest.py](code/source/02_lcmv_parcels_psd/run_enigma_rest.py) uses [RestProcess](code/source/02_lcmv_parcels_psd/enigma_rest/rest_process.py) to reuse preprocessed MEG, empty-room data, forward solutions and epoch selections for LCMV reconstruction and parcel PSD estimation. It supports local processing or resource-limited SLURM submission, with session/arm-specific paths.
3. [fooof_on_parcels_rest.py](code/source/03_specparam/fooof_on_parcels_rest.py) fits parcel spectra and writes fitted parameters and frequency-band tables. Settings select the fitting profile, interpolation and band definitions; processing supports local/cluster execution.
4. [rest_band_tables.py](code/source/04_stat/rest_band_tables.py) combines session/arm outputs into dataset-by-parcel tables. [new_lmeF_perm_parcels_beta.py](code/source/04_stat/omnibus/new_lmeF_perm_parcels_beta.py) performs parcel-wise age/sex omnibus testing and spatial permutation correction. The scripts in [parcel_average](code/source/04_stat/parcel_average/) then select parcels using corrected statistics and fit averaged-response models.

The parcel-average entry points are:

| Script | Model |
| --- | --- |
| [new_lme_sexint_perm_parcelsavg_resid.py](code/source/04_stat/parcel_average/new_lme_sexint_perm_parcelsavg_resid.py) | Basic age/sex model with residualised sex interactions |
| [new_lme_sexint_1cov_perm_parcelsavg_resid.py](code/source/04_stat/parcel_average/new_lme_sexint_1cov_perm_parcelsavg_resid.py) | Adds the selected empty-room or ECG covariate |
| [new_lme_sexint_allcov_perm_parcelsavg_resid.py](code/source/04_stat/parcel_average/new_lme_sexint_allcov_perm_parcelsavg_resid.py) | Includes sex, head x/y/z, head movement and TIV |

### Sensor, ECG and empty-room models

[new_lmeF_perm_topo.py](code/sens/stat/omnibus/new_lmeF_perm_topo.py) provides the sensor-wise omnibus stage. [new_lme_sexint_perm_topoavg_resid.py](code/sens/stat/sensoravg/new_lme_sexint_perm_topoavg_resid.py) selects and averages sensors and fits the residualised sex-interaction model. Its current `ICSELECTION` is `allbutecg04` for the cardiac-component-only control, and its selection-statistics path omits that ICA tag to reuse the corresponding clean-data omnibus selection. Set this option explicitly for the intended analysis.

The added [ECG model](code/sens/stat/sensoravg/new_lme_sexint_perm_ecg_resid.py) and [empty-room model](code/sens/stat/sensoravg/new_lme_sexint_perm_emptyroom_resid.py) fit direct spectral-parameter controls. They retain complete two-session samples, centre age factors, load sex from `meglong_covariates.tsv`, and residualise the three sex interactions against the `A0 * dA + sex` baseline using unweighted OLS. Models use a participant random intercept, REML and Type III ANOVA, and save model inputs, projection metadata and separate residualised outputs.

Residualisation changes predictors and the interpretation of baseline coefficients while preserving the full model column space. The scripts note that raw-outcome block permutations do not preserve other nonzero effects; coefficient-specific inference under those alternatives requires validation.

### Covariate-age analysis

[meglong_covariates_LME_age_updated.py](code/covariates/meglong_covariates_LME_age_updated.py) joins `meglong_covariates.tsv` to `meglong_rest_age.tsv`. It fits head x/y/z and movement using centred `A0 * dA` predictors and a participant random intercept. Time-invariant TIV is tested against baseline age by OLS with one observation per participant. These models do not include sex.

BH-FDR, Bonferroni and Holm corrections are applied separately for each effect: five covariates for `A0`, and four each for `dA` and `A0:dA`. The script writes individual coefficient tables and the 13-row summary `meglong_covariates_LME_age_results.tsv`.

From the repository root, with the required environment available:

```bash
python code/covariates/meglong_covariates_LME_age_updated.py \
  --data-dir data \
  --output-dir results/supplemental/tables/covariate_age
```

Supplying both paths avoids the local `mcgdirs` default and keeps generated tables outside the tracked input-data directory.

### Multiple comparisons and control settings

The omnibus scripts implement shared two-session block randomisations and TFCE correction across spatial locations and configured parameters. Averaged-response scripts use maximum absolute t-statistics across eligible parameters separately for each effect, with 10,000 permutations configured in the principal scripts. Selection thresholds, minimum complete-subject counts, parameter lists and correction families are defined within each script.

Verify these settings against the final manuscript before reproduction. The earlier Methods description has conflicting 10/11-parameter correction counts, and the current source omnibus and averaged scripts also have different configured parameter lists. The code's active lists determine the actual family. Additional controls use per-script switches, including interpolation, exclusion of peaks in the interpolated interval, cohort selection and ICA-component selection; dedicated wrappers for all manuscript controls are not included.

## Data and results

The tracked [data/](data/) directory contains participant/arm definitions, phase-specific ages and covariates. [code/common/dataset.py](code/common/dataset.py) provides participant loading (optionally returning acquisition arms), baseline/change-age factors, a source-specific exclusion and baseline-age tertile groups. Its placement is shared, but analysis imports have not yet all been updated to use it.

Raw recordings and large derivatives remain external. Local `data/raw/` and `data/derivatives/` are ignored. Generated manuscript outputs belong in `results/main/` or `results/supplemental/`, each with `figures/` and `tables/`; Git retains only their `.gitkeep` placeholders. Many imported scripts still write to external derivative/statistics directories, so configure their output paths explicitly. Figure notebooks and dedicated figure-data folders from the earlier layout are not present in this checkout.

## Environment and execution

The [environment snapshot](environment.yml) was inherited from the 2026 workflow and has not been validated for this checkout:

```bash
conda env create -n camcan_meglongrest_2027 -f environment.yml
conda activate camcan_meglongrest_2027
```

Source processing additionally relies on MNE-BIDS-Pipeline, FreeSurfer and the modified ENIGMA-MEG installation. Statistical models use R/pymer4, and the covariate-age analysis also uses statsmodels. Confirm compatible versions, including the specparam API used by the source-fitting script, before execution. Cluster launchers require the local SLURM/module setup.

Before running the imported workflows:

- Configure data/derivative roots, participant/session selections, processing switches and resource limits in each script. `config/` is currently empty and is not read by the scripts.
- Supply the external `maipy.mcgdirs` configuration. Some scripts still insert paths derived from the old directory layout or use hard-coded working-directory paths.
- Resolve remaining helper imports, including `source.dataset`, `source.parcels` and `source.rest_epoch_config`. Only the dataset helper is currently included, at `code/common/dataset.py`; its new location is not yet integrated throughout the workflows.
- Update relocated file references. For example, the source-fitting script's Finley JSON reference still uses the previous layout; the included file is now `code/sens/specparam/aperiodic_fitting_params_finley.json`.

The README describes available code and its current organisation. Full workflow validation, final figure/table mappings, manuscript citation, data-access instructions and a license remain to be completed.
