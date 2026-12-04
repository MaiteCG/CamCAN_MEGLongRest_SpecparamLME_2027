"""Combine rest FOOOF parameters into dataset-by-parcel CSV tables.

Read fooof_on_parcels_rest.py results from both sessions and acquisition arms.
Write one table per band/measure and an optional exponent table, with subject
and session identifiers followed by parcel columns.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

CODE_ROOT = Path(__file__).resolve().parents[2]
if str(CODE_ROOT) not in sys.path:
    sys.path.insert(0, str(CODE_ROOT))

from maipy import mcgdirs as dirs
from common.parcels import get_labels_names

DATA_DIR = Path(dirs.mysandboxdatadir)


BIDS_ROOT = DATA_DIR / "BIDS_long_{session}_rest_arm{arm}"
SESSIONS = ("p2", "p5")
ARMS = (1, 2)
FOOOF_RESULTS_DIRS = tuple(
    Path(str(BIDS_ROOT).format(session=session, arm=arm))
    / "derivatives" / "after_enigma" / "fooof_results"
    for session in SESSIONS
    for arm in ARMS
)
# Combined P2/P5 and arm 1/2 tables use one shared derivatives destination.
STATS_DIR = (
    DATA_DIR / "BIDS_long_p5_rest_arm1" / "derivatives"
    / "aperiodic_filt0.1-145Hz_fs300Hz" / "stats" / "parcels"
)
FREESURFER_DIR = DATA_DIR / "BIDS_test" / "derivatives" / "freesurf_long"

# Input selection. These settings have the same meaning as in roi_band_stats.py.
FITTING_AS = "finley"  # "finley" or "enigma"
COMPONENT = ""  # "peak" for band-averaged power spectrum from peak component, "log10ToApRatio" for band-averaged log10-transformed ratio of Total over Aperiodic power spectrum, or "" for band peak parameters detected from the full power spectrum (NOTE: in this case, SPECPARAM also applies a log10 transformation to the ratio of Total over Aperiodic power of the peak, but only uses the power over the aperiodic fit of the detected peak.
COMPONENT += "_linear" if COMPONENT == "peak" else ""  # "_linear" or ""

DEFINED_BANDS_AS = "longpaper"  # "longpaper" or "lavi"
AT_PEAK = False  # True for band-averaged power spectrum within lavi bands borders, False for power at the lavi peak frequency of the band. Only applies when DEFINED_BANDS_AS == "lavi".

POSTFIX = ""  # fooof_on_parcels_rest.py writes band CSVs without a postfix.
if AT_PEAK:
    POSTFIX = "_".join([POSTFIX, "atpeak"]) if POSTFIX else "atpeak"

BANDS = (
    "theta", "alpha", "beta",
    "low_alpha", "high_alpha", "low_beta", "high_beta", "gamma",
)
FITTED_MEASURES = ("power", "peak_frequency")
IDENTIFIER_COLUMNS = ("subject", "session")
IGNORED_PARCELS = {
    "unknown-lh",
    "unknown-rh",
    "corpuscallosum-lh",
    "corpuscallosum-rh",
}


def main() -> None:
    """Create only the configured all-parcels CSV tables in ``stats``."""
    validate_settings()
    STATS_DIR.mkdir(parents=True, exist_ok=True)
    labels_names = get_labels_names(str(FREESURFER_DIR))
    create_all_parcels_tables(labels_names)


def is_relative_power_analysis() -> bool:
    """Return whether the configured inputs contain relative band powers."""
    return POSTFIX in {"relpow", "relpow_atpeak"}


def selected_measures() -> tuple[str, ...]:
    """Return the measures available from the configured input schema."""
    return ("power",) if (is_relative_power_analysis() or COMPONENT=="log10ToApRatio") else FITTED_MEASURES


def analysis_tag() -> str:
    """Return the output-name prefix used by ``roi_band_stats.py``."""
    component = f"_{COMPONENT}" if COMPONENT else ""

    parts = [
        FITTING_AS,
        "fooof" + component,
        "interp",
        DEFINED_BANDS_AS,
        "bands",
    ]
    if POSTFIX:
        parts.append(POSTFIX)
    #if is_relative_power_analysis():
        #parts.append("raw")
    return "_".join(parts)


def validate_settings() -> None:
    """Validate input-selection settings before accessing any results."""
    if FITTING_AS not in {"finley", "enigma"}:
        raise ValueError("FITTING_AS must be 'finley' or 'enigma'.")  
    if DEFINED_BANDS_AS not in {"longpaper", "lavi"}:
        raise ValueError("DEFINED_BANDS_AS must be 'longpaper' or 'lavi'.")
    if POSTFIX not in {"", "v2", "relpow", "relpow_atpeak", "atpeak"}:
        raise ValueError("POSTFIX must be '', 'relpow', 'relpow_atpeak' or 'atpeak.")
    if "atpeak" in POSTFIX and DEFINED_BANDS_AS != "lavi":
        raise ValueError("POSTFIX='relpow_atpeak' is only valid for LAVI bands.")


def _filename_matches(path: Path) -> bool:
    """Return whether a CSV matches every configured input setting."""
    name = path.name
    if "bands" not in name or path.suffix.lower() != ".csv":
        return False
    if f"_{FITTING_AS}_" not in name:
        return False
    if f"_{DEFINED_BANDS_AS}_bands" not in name:
        return False

    expected_suffix = f"_{POSTFIX}.csv" if POSTFIX else "_bands.csv"
    if not name.endswith(expected_suffix):
        return False


    return True


def discover_band_files() -> list[tuple[str, str, Path]]:
    """Find exactly one configured band CSV for every available dataset."""
    candidates = sorted(
        path
        for results_dir in FOOOF_RESULTS_DIRS
        for path in results_dir.glob("sub-*/ses-*/*bands*.csv")
        if _filename_matches(path)
    )
    if not candidates:
        raise FileNotFoundError(
            f"No bands CSVs match {analysis_tag()!r} under {FOOOF_RESULTS_DIRS}."
        )

    datasets: list[tuple[str, str, Path]] = []
    seen: dict[tuple[str, str], Path] = {}
    for path in candidates:
        subject_dir = path.parent.parent.name
        session_dir = path.parent.name
        if not subject_dir.startswith("sub-") or not session_dir.startswith("ses-"):
            raise ValueError(f"Unexpected result path: {path}")

        subject = subject_dir.removeprefix("sub-")
        session = session_dir.removeprefix("ses-").upper()
        key = (subject, session)

        if path.name == f"sub-{subject}_ses-{session}_{analysis_tag()}.csv":
            if key in seen:
                raise ValueError(
                    f"Multiple matching bands files for {subject}/{session}: "
                    f"{seen[key]} and {path}"
                )
        
            seen[key] = path
            datasets.append((subject, session, path))
    return datasets


def _validate_parcels(
    table: pd.DataFrame,
    path: Path,
    labels_names: list[str],
) -> pd.DataFrame:
    """Validate, order, and index the parcel rows in one input table."""
    if "parcel" not in table.columns:
        raise ValueError(f"{path} has no 'parcel' column.")
    if table["parcel"].isna().any():
        raise ValueError(f"{path} contains missing parcel names.")

    table = table.copy()
    table["parcel"] = table["parcel"].astype(str)
    if table["parcel"].duplicated().any():
        duplicates = table.loc[
            table["parcel"].duplicated(keep=False), "parcel"
        ].unique()
        raise ValueError(f"{path} contains duplicate parcels: {duplicates.tolist()}")

    expected = set(labels_names)
    available = set(table["parcel"])
    missing = expected.difference(available)
    unexpected = available.difference(expected).difference(IGNORED_PARCELS)
    if missing or unexpected:
        raise ValueError(
            f"{path} has mismatched parcels; missing={sorted(missing)}, "
            f"unexpected={sorted(unexpected)}"
        )
    return table.set_index("parcel").loc[labels_names]


def load_band_dataset(path: Path, labels_names: list[str]) -> pd.DataFrame:
    """Load band measures and, for fitted inputs, an optional exponent."""
    table = _validate_parcels(pd.read_csv(path), path, labels_names)
    normalised = pd.DataFrame(index=table.index)

    if is_relative_power_analysis() or COMPONENT == "log10ToApRatio":
        source_columns = {band: band.title() for band in BANDS}
        missing = set(source_columns.values()).difference(table.columns)
        if missing:
            raise ValueError(f"{path} is missing relative-power columns: {sorted(missing)}")
        for band, column in source_columns.items():
            normalised[f"{band}_power"] = pd.to_numeric(
                table[column], errors="raise"
            )
    else:
        required = {
            f"{band}_{measure}"
            for band in BANDS
            for measure in FITTED_MEASURES
        }
        missing = required.difference(table.columns)
        if missing:
            raise ValueError(f"{path} is missing fitted columns: {sorted(missing)}")
        normalised = table[sorted(required)].apply(pd.to_numeric, errors="raise")
        if "exponent" in table.columns:
            normalised["exponent"] = pd.to_numeric(table["exponent"], errors="raise")
    return normalised


def all_parcels_file(band: str | None, measure: str) -> Path:
    """Return the output path for a band measure or a standalone measure."""
    #return STATS_DIR / f"{analysis_tag()}_{band}_{measure}_all_parcels.csv"
    postfix = POSTFIX if 'relpow' in POSTFIX else POSTFIX + COMPONENT
    postfix = f"_{postfix}" if (postfix and postfix!='v2') else ""
    name = f"{band}_{measure}" if band is not None else measure
    return STATS_DIR / f"{name}_as{DEFINED_BANDS_AS}{postfix}.csv"


def create_all_parcels_tables(
    labels_names: list[str],
) -> dict[tuple[str | None, str], pd.DataFrame]:
    """Save band tables and an exponent table when any fitted input has it."""
    keys: list[tuple[str | None, str]] = [
        (band, measure) for band in BANDS for measure in selected_measures()
    ]
    if not (is_relative_power_analysis() or COMPONENT == "log10ToApRatio"):
        keys.append((None, "exponent"))
    exponent_present = False
    rows: dict[tuple[str | None, str], list[dict[str, object]]] = {
        key: [] for key in keys
    }

    datasets = discover_band_files()
    print(f"Found {len(datasets)} matching subject/session datasets.")
    for subject, session, path in datasets:
        print(f"Loading {path.name}: {subject}, {session}")
        dataset = load_band_dataset(path, labels_names)
        exponent_present |= "exponent" in dataset.columns
        for band, measure in keys:
            row: dict[str, object] = {"subject": subject, "session": session}
            column = f"{band}_{measure}" if band is not None else measure
            if column in dataset.columns:
                row.update(dataset[column].to_dict())
            # Missing optional exponents become NaN in the output table.
            rows[(band, measure)].append(row)

    tables = {
        key: pd.DataFrame(values, columns=[*IDENTIFIER_COLUMNS, *labels_names])
        for key, values in rows.items()
        if key != (None, "exponent") or exponent_present
    }
    for (band, measure), table in tables.items():
        output_file = all_parcels_file(band, measure)
        table.to_csv(output_file, index=False)
        print(f"Saved {len(table)} datasets to {output_file}")
    return tables


if __name__ == "__main__":
    main()
