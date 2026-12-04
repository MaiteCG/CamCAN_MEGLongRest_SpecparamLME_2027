"""Extract a test head centre from the original CC120049 Phase 2 BIDS file.

Use the same sphere fitting and millimetre units as headcenter_createtsv.py.
Read measurement metadata only; no signal processing is performed.
The test output is separate from the normal intermediates and common covariates.
"""

import argparse
from pathlib import Path

import mne
import pandas as pd

REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
INPUT_FILE = Path(
    "/imaging/camcan/ccrescan/BIDS/data/sub-CC120049/ses-P2/meg/"
    "sub-CC120049_ses-P2_task-rest_meg.fif"
)
AGE_FILE = REPOSITORY_ROOT / "data/common/meglong_rest_age.tsv"
OUTPUT_FILE = (
    REPOSITORY_ROOT / "data/derivatives/covariates/headpos_rest_test.tsv"
)


def extract_head_center():
    """Return the test recording's sphere radius and head/device centres in mm."""
    if not INPUT_FILE.is_file():
        raise FileNotFoundError(INPUT_FILE)
    ages = pd.read_csv(AGE_FILE, sep="\t").set_index("ccid", verify_integrity=True)
    info = mne.io.read_info(INPUT_FILE, verbose=False)
    radius, origin_head, origin_device = mne.bem.fit_sphere_to_headshape(
        info, dig_kinds="auto", units="m", verbose=False,
    )
    row = {
        "subject": "CC120049", "phase": "p2",
        "Age0": ages.loc["CC120049", "p2_meg_age"], "deltaAge": 0,
        "Radius": radius * 1000,
    }
    for space, origin in [("Head", origin_head), ("Device", origin_device)]:
        for axis, value in zip(("x", "y", "z"), origin):
            row[f"Origin_{space}_Coord_{axis}"] = value * 1000
    return pd.DataFrame([row])


def main():
    """Save the separate test TSV, protecting any existing output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-file", type=Path, default=OUTPUT_FILE)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    if args.output_file.exists() and not args.overwrite:
        raise FileExistsError("Test output exists; choose --output-file or --overwrite.")
    table = extract_head_center()
    args.output_file.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output_file, sep="\t", index=True)
    print(table.to_string(index=False))
    print(f"Saved test head position to {args.output_file}")


if __name__ == "__main__":
    main()
