# Methods-based layout changes

The layout now follows supplied Methods 2.3–2.10. File contents were preserved; these are path changes only. New method stages contain documentation, not implementations.

| Initial 2027 code path | Current code path |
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
