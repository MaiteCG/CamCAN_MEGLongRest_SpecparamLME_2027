# camcan_meglongrest_specparamlme_2027

Research code for the updated CamCAN longitudinal resting-state MEG paper: source-level spectral parametrisation and linear mixed-effects (LME) analyses, with sensor-level, ECG and empty-room robustness analyses.

## Status

This repository contains an unchanged 2026 code baseline organised around the supplied manuscript Methods 2.3–2.10. Source-level stages, revised statistical models and additional control wrappers are documented destinations awaiting import and validation. A folder link identifies where a method belongs; it does not imply that the revised method is implemented.

See [provenance](docs/provenance.md), [layout changes](docs/methods_layout_changes.md). The initial generic application scaffold, excluding its README, is preserved in `docs/archive/initial_scaffold/`.

## Directory structure

```text
code/
├── prep/                      # Methods 2.3–2.5
│   ├── meg/                   # MNE-BIDS configuration and custom cleaning
│   ├── ecg/                   # Guide to combined ECG preprocessing/PSD script
│   └── emptyroom/             # Empty-room MNE-BIDS configuration
├── source/                    # Main source-level workflow
│   ├── anatomy/               # 2.6: FreeSurfer recon-all
│   ├── forward/               # 2.6: surfaces, BEM, source space, forward model
│   ├── reconstruction/        # 2.6: ENIGMA integration, covariance, LCMV
│   ├── psd/                   # 2.6: parcel PCA and multitaper spectra
│   ├── specparam/             # 2.7: fitting, band assignment, aggregation
│   ├── stat/                  # 2.8: source statistical stages
│   │   ├── omnibus/           # Parcel-wise tests and selection
│   │   ├── parcel_average/    # F-weighted parcel averages and basic LMEs
│   │   └── covariates/        # Empty-room, cardiac and 6-covariate models
│   └── figures/               # Source figure/table generation code
├── sens/                      # Sensor-level robustness workflow
│   └── {psd,specparam,stat,figures}/
├── ecg/                       # ECG preprocessing/PSD, covariates and controls
│   └── {psd,specparam,stat}/
├── emptyroom/                 # Noise spectra, covariates and controls
│   └── {psd,specparam,stat}/
├── controls/                  # 2.9: interpolation and cohort/sleepiness checks
├── common/
│   └── multiple_comparisons/  # 2.10: shared permutation/TFCE/max-T routines
└── comparison/                # Optional direct sensor/source comparisons
config/                        # Future central settings; local paths ignored
data/
├── metadata/                  # Cohort definitions approved for sharing
└── figure_data/{sens,source}/  # Numerical inputs to manuscript plots
results/                       # Generated outputs, ignored by Git
├── sens/{figures,tables}/
├── source/{figures,tables}/
└── comparison/
docs/                          # Provenance and migration documentation
environment.yml                # Inherited 2026 environment snapshot
```

Source and sensor analyses retain separate workflows with matching stage names. ECG and empty-room analyses have their own locations because they supply covariates and control results for the main source analyses as well as sensor analyses. Shared correction routines have a single intended home; their integration is pending. Existing `stat` directory names are retained.

## Methods-to-code guide

| Methods section | Main step | Repository folder | Current coverage |
| --- | --- | --- | --- |
| 2.3 | MEG preprocessing | [code/prep/meg/](code/prep/meg/) | Inherited configuration and custom scripts; source/sensor branch settings need review |
| 2.4 | ECG preprocessing | [code/prep/ecg/](code/prep/ecg/) → [code/ecg/psd/](code/ecg/psd/) | Preprocessing and PSD are combined in the inherited ECG script |
| 2.5 | Empty-room preprocessing | [code/prep/emptyroom/](code/prep/emptyroom/) | Inherited MNE-BIDS configuration |
| 2.6, stage 1 | Structural anatomy | [code/source/anatomy/](code/source/anatomy/) | Pending |
| 2.6, stage 2 | Forward modelling | [code/source/forward/](code/source/forward/) | Pending |
| 2.6, stage 3 | Source reconstruction and parcel spectra | [code/source/reconstruction/](code/source/reconstruction/), [code/source/psd/](code/source/psd/) | Pending |
| 2.7 | Spectral parametrisation and aggregation | [source](code/source/specparam/), [sensor](code/sens/specparam/), [ECG](code/ecg/specparam/), [empty-room](code/emptyroom/specparam/) | Source pending; other streams inherited |
| 2.8, stage 1 | Parcel-wise omnibus tests | [code/source/stat/omnibus/](code/source/stat/omnibus/) | Pending |
| 2.8, stage 2 | Parcel-averaged basic LMEs | [code/source/stat/parcel_average/](code/source/stat/parcel_average/) | Pending |
| 2.8, extended models | Noise, cardiac and head/anatomical covariates | [code/source/stat/covariates/](code/source/stat/covariates/) | Source extensions pending; inherited covariate-building routines in ECG/empty-room folders |
| 2.8, control models | Direct sensor, ECG and empty-room statistics | [sensor](code/sens/stat/), [ECG](code/ecg/stat/), [empty-room](code/emptyroom/stat/) | Inherited 2026 models; updated formulas and correction need review |
| 2.9 | Other control analyses | [code/controls/](code/controls/) | Dedicated wrappers pending |
| 2.10 | Multiple-comparison correction | [code/common/multiple_comparisons/](code/common/multiple_comparisons/) | Shared routines pending; inherited scripts embed correction code |

### 2.3 MEG preprocessing

Start with [config_rest.py](code/prep/meg/mnebids/config_rest.py), then follow the custom scripts in [code/prep/meg/](code/prep/meg/): transient/muscle artefact detection → ICA fitting → ocular/cardiac component identification → component removal. The methods specify tSSS and movement correction, notch filtering, 0.1–145 Hz filtering and resampling to 300 Hz. ICA fitting uses 1-Hz high-pass filtering and artefact-free 10-s epochs, with EOG/ECG correlation thresholds of 0.8/0.4.

The sensor robustness branch additionally standardises head position to (0, 0, 44) mm during Maxwell filtering. Review inherited settings for both branches; validated separate branch configurations have not been added. The cardiac-component-only control uses `custom_remove_allbutecg04.py`.

### 2.4 ECG preprocessing

[psd_ecg.py](code/ecg/psd/psd_ecg.py) performs ECG filtering, resampling and PSD estimation together. The methods specify the same notch frequencies (50/100/150 Hz), 0.1–145 Hz pass band and 300 Hz resampling as MEG. [code/prep/ecg/](code/prep/ecg/) documents this combined entry point rather than duplicating it.

### 2.5 Empty-room preprocessing

Use [config_emptyroom.py](code/prep/emptyroom/mnebids/config_emptyroom.py), followed by [psd_emptyroom.py](code/emptyroom/psd/psd_emptyroom.py). Empty-room processing omits inapplicable head standardisation, movement correction, bad-epoch detection and ICA steps. These recordings support both source noise covariance estimation and the noise-control analyses.

### 2.6 Source analyses

The main source workflow has three stages:

1. [Anatomy](code/source/anatomy/): FreeSurfer `recon-all` for Phase 2 and Phase 5 T1-weighted images.
2. [Forward modelling](code/source/forward/): MNE-BIDS-Pipeline head surfaces, watershed BEM surfaces, single-shell models, oct6 source spaces and forward solutions.
3. [Reconstruction](code/source/reconstruction/) and [parcel PSD](code/source/psd/): modified ENIGMA-MEG integration, reusing completed preprocessing and anatomy. Use the 30–532 s interval and marked-epoch rejection; estimate covariance from 4-s epochs and construct LCMV filters with regularisation 0.05, unit-noise-gain normalisation, max-power orientation and constrained rank. Morph `aparc_sub` (448 parcels), estimate multitaper spectra from the first 15 parcel principal components (1–45 Hz, 2-Hz bandwidth), and combine them using singular-value weighting and 10% trimmed means.

These source stages await import. Reconstruction and PSD estimation may be handled by one integrated wrapper. Sensor PSD code is separately located in [code/sens/psd/](code/sens/psd/).

### 2.7 Spectral parametrisation

Use the stream-specific folders linked in the table for fitting, peak-to-band assignment, missing-peak summaries and group tables. The supplied methods specify a 2–40 Hz fit, interpolation over 22–24.4 Hz, at most six peaks, 1–6 Hz peak widths, minimum peak height 0.05 and peak threshold 1.5. MEG uses fixed aperiodic mode; ECG uses knee mode. These describe the target 2027 workflow and require checking against the inherited script settings.

Summarise missing peaks before choosing parameters for statistics. The methods exclude Theta, high Alpha and low Gamma, initially retaining 11 parameters; low Beta peak frequency subsequently fails omnibus selection. Review the correction-family count discrepancy noted below.

### 2.8 Statistical analyses

[Omnibus models](code/source/stat/omnibus/) compare the full `A0 × dA × sex` fixed-effects model against sex alone, retaining a participant random intercept in both models, using Kenward–Roger F-tests. Centre both age predictors and effect-code sex as female = −1, male = +1.

[Parcel-averaged models](code/source/stat/parcel_average/) use observed omnibus F-statistics to weight selected parcels for each participant/session, excluding missing parcel values, before fitting the basic LME. [Extended models](code/source/stat/covariates/) add empty-room or ECG covariates, or head x/y/z, head movement and TIV alongside the sex term already in the basic model.

Empty-room power covariates are derived in [code/emptyroom/specparam/](code/emptyroom/specparam/) using participant sensor-MEG aperiodic spectra from [specparam_components.py](code/sens/specparam/specparam_components.py). The methods combine magnetometer and gradiometer averages with equal weight and z-score covariates on model-retained observations. ECG relative-power covariates in [code/ecg/specparam/](code/ecg/specparam/) use total ECG power over 2–40 Hz for normalisation. Direct ECG and empty-room control models reside in their respective `stat/` folders. The inherited sensor LMEs remain in [code/sens/stat/](code/sens/stat/).

### 2.9 Other control analyses

[code/controls/](code/controls/) is the destination for wrappers/settings that reuse the main pipeline to exclude peaks in the interpolated interval, exclude participants with low cognitive scores, exclude sleepy participants, and test age associations with Phase 5 sleepiness. These wrappers and cohort definitions await import. Fixed/knee comparisons and cardiac-component-only MEG controls use the relevant preprocessing, fitting and statistical stages.

### 2.10 Correction for multiple comparisons

[code/common/multiple_comparisons/](code/common/multiple_comparisons/) is reserved for shared correction routines. The methods specify 10,000 permutations with common randomisation across parcels/parameters, reassignment of participant observation pairs, and random within-participant session reversal.

For omnibus tests, use parcel-boundary adjacency and the maximum TFCE score across eligible parcels and parameters; eligibility requires complete observations and covariates at both sessions for at least 70 participants per parameter. For parcel-averaged LMEs, use maximum absolute t-statistics across parameters separately for each model term. Both stages use FWE-corrected p < .05. The supplementary sensor methods need to be added to document their exact selection/aggregation procedure.

**Manuscript clarification needed:** Section 2.7 describes 11 parameters before omnibus selection and 10 for averaged statistics, whereas Section 2.8 describes correction over 10 parameters for omnibus tests and 11 for averaged tests. Reconcile these counts before defining correction families in the code.

## Figures, data and results

Figure/table code belongs in [code/source/figures/](code/source/figures/) and [code/sens/figures/](code/sens/figures/). The latter contains inherited 2026 notebooks; figure numbering, inputs and paths require review for the updated manuscript. Numerical plotting inputs belong in [data/figure_data/](data/figure_data/), and generated figures/tables in [results/](results/). “Figure data” distinguishes plotting inputs from source-space MEG data.

Keep raw recordings and large derivatives outside the repository; local `data/raw/` and `data/derivatives/` are also ignored. Only add metadata and figure data approved for sharing. Results are ignored by Git except empty-folder `.gitkeep` placeholders.

## Environment and execution

The [inherited environment snapshot](environment.yml) is a starting point for the 2026 scripts:

```bash
conda env create -n camcan_meglongrest_2027 -f environment.yml
conda activate camcan_meglongrest_2027
```

It has not been installed or validated for this repository. Confirm required MNE-BIDS-Pipeline, FreeSurfer, modified ENIGMA-MEG, specparam and R/pymer4 versions for the final workflow.

Research scripts use per-script settings. Configure input/output paths, participants, sessions and options before running; inherited `maindir` values are empty. Review notebook paths after relocation. [config/](config/) is reserved for future central settings and is not read by existing scripts.

Next steps are to select updated scripts from the working sensor/source folders, validate implementations against these methods, add approved data and figure mappings, reconcile parameter counts, and record the final tested environment, manuscript citation, data-access instructions and license. Analysis execution and result reproduction have not been performed. The 2026 repository and external working analysis folders remain unchanged.
