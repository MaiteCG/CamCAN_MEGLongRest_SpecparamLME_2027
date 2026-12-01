# Baseline and migration

Initially created on 2026-12-01 from local `camcan_meglongrest_specparamlme_2026` at commit `9ca64e22ac5e9940261031f81201c7f79fd52d9d`. The checkout was clean when inspected. This is a new repository; 2026 Git history has not been copied.

| 2026 location | 2027 location | Status |
| --- | --- | --- |
| `code/prep/` | `code/prep/meg/`, `code/prep/emptyroom/` | Copied unchanged; split by recording type |
| `code/psd/` | `code/{sens,ecg,emptyroom}/psd/` | Copied unchanged; split by recording type |
| `code/specparam/` | `code/{sens,ecg,emptyroom}/specparam/` | Copied unchanged; split by recording type |
| `code/stat/` | `code/{sens,ecg,emptyroom}/stat/` | Copied unchanged; split by recording type |
| `results/*.py`, `results/*.ipynb` | `code/sens/figures/` | Copied unchanged; paths and saved outputs require review |
| `environment.yml` | `environment.yml` | Copied unchanged; not validated for 2027 |
| `README.md` | — | Historical copy removed when consolidating repository README files |
| `data/` | — | Not copied; review sharing status and relevance |
| Generated figures and tables | — | Not copied; regenerate after migration |

The initial 2027 application scaffold, including its generic dependency pins, is archived in `docs/archive/initial_scaffold/` and is not the research workflow.

Working `../sens/` and `../source/` have not been imported. They include broader analyses, so selecting the final paper scripts is a separate step. New source directories contain documentation only.

Creation validation checks directory presence and byte-for-byte equality of baseline files. Analyses, notebook execution, environment installation and result reproduction have not been performed.

## Methods-based revision

The supplied manuscript Methods 2.3–2.10 now guide the root README and folder documentation. Source anatomy/forward modelling, omnibus/parcel-averaged/extended statistics, additional controls and shared correction routines have explicit destinations. See [layout changes](methods_layout_changes.md) for file moves. All 48 inherited code/notebook/config files retain their contents. Revised methods are documented targets, not claims that the 2026 scripts implement them. The conflicting 10/11-parameter correction counts are flagged in the root README.
