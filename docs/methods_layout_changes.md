# Methods-based layout changes

The initial layout revision followed supplied Methods 2.3–2.10. At that point, file contents were preserved and new method stages contained documentation rather than implementations. The table below records that historical layout; see the README for the current numbered stages.

| Initial 2027 code path | Path after the initial layout revision |
| --- | --- |
| `prep/mnebids/config_emptyroom.py` | `prep/emptyroom/mnebids/config_emptyroom.py` |
| `prep/mnebids` | `prep/meg/mnebids` |
| `prep/custom_icastep.py` | `prep/meg/custom_icastep.py` |
| `prep/custom_bad_epochs.py` | `prep/meg/custom_bad_epochs.py` |
| `prep/custom_remove_icaartifacts.py` | `prep/meg/custom_remove_icaartifacts.py` |
| `prep/custom_icaartifacts_schmidt.py` | `prep/meg/custom_icaartifacts_schmidt.py` |
| `prep/custom_remove_allbutecg04.py` | `prep/meg/custom_remove_allbutecg04.py` |
| `sens/psd/psd_ecg.py` | `ecg/psd/psd_ecg.py` |
| `sens/specparam/specparam_ecg_relpow_grouptsv.py` | `ecg/specparam/specparam_ecg_relpow_grouptsv.py` |
| `sens/specparam/specparam_ecg.py` | `ecg/specparam/specparam_ecg.py` |
| `sens/specparam/specparam_ecg_grouptsv.py` | `ecg/specparam/specparam_ecg_grouptsv.py` |
| `sens/specparam/specparam_ecg_logrelpow.py` | `ecg/specparam/specparam_ecg_logrelpow.py` |
| `sens/stat/basic_maxT_model_maxT_ecg.py` | `ecg/stat/basic_maxT_model_maxT_ecg.py` |
| `sens/psd/psd_emptyroom.py` | `emptyroom/psd/psd_emptyroom.py` |
| `sens/specparam/specparam_emptyroom.py` | `emptyroom/specparam/specparam_emptyroom.py` |
| `sens/specparam/specparam_emptyroom_logdiffaper.py` | `emptyroom/specparam/specparam_emptyroom_logdiffaper.py` |
| `sens/specparam/specparam_emptyroom_grouptsv.py` | `emptyroom/specparam/specparam_emptyroom_grouptsv.py` |
| `sens/stat/basic_lme_model_maxT_emptyroom.py` | `emptyroom/stat/basic_lme_model_maxT_emptyroom.py` |

Review external launch commands and notebook paths before execution.


## Current source omnibus entry point and shared settings

The source omnibus entry point is now
`scripts/06_statistical_analyses/source/omnibus/lmeF_perm_parcels_rest.py`.
It replaces the previously included beta-named omnibus script and reads the
untransformed parcel directory, matching `rest_band_tables.py` and the three
parcel-average scripts. This replacement also changes the configured parameter
family and adds preliminary complete-subject eligibility checks; it is more
than a filename change. See `docs/workflow.md` for the current data chain.

The Finley JSON has moved from the stage 04 `sens/` subdirectory to
`scripts/04_spectral_parameterisation/aperiodic_fitting_params_finley.json`.
Active fitting, group-table and S06-export references now use that shared path.
Directory maps and active omnibus references have been updated. External data,
scientific results and the historical migration tables have not been moved.
