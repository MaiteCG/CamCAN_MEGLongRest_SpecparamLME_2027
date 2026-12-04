# LCMV reconstruction and parcel power spectra

This stage requires the **ENIGMA-MEG pipeline to be installed in the active
Python environment**. Use the compatible modified ENIGMA-MEG installation
used for the analyses. The local `enigma_rest` module adapts the installed
pipeline; it is not a standalone replacement. In particular,
`enigma_rest/rest_process.py` imports `enigmeg.process_meg` and
`enigmeg.mod_label_extract`.

Activate the ENIGMA-MEG environment before running
[run_enigma_rest.py](run_enigma_rest.py). Cluster workers must use that same
environment. Configure data paths and provide the existing preprocessing,
anatomical and forward-model derivatives, FreeSurfer setup, and external
project helpers described in the [main README](../../../README.md).

## Export the active environment

After activating the environment, run this command from the repository root
(`camcan_meglongrest_specparamlme_2027/`):

```bash
conda env export --file environment_enigmameg.yml
```

This saves the active Conda environment's package specification to
`environment_enigmameg.yml`, separate from the inherited `environment.yml`.
Keep the source revision and installation instructions for a modified local
ENIGMA-MEG checkout alongside the export: a YAML export alone does not
preserve local source-code modifications.
