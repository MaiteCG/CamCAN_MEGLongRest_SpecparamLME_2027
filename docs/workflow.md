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
