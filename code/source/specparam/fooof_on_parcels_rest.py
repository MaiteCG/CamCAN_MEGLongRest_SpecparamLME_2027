"""Fit specparam models to parcel spectra TSVs from run_enigma_rest.py.

For each subject/session, save the raw fitted parameters and a second table
organised into the configured frequency bands.
"""

import inspect
import json
import math
import os
import shlex
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
import submitit
import specparam
from specparam import SpectralGroupModel
from specparam.utils.spectral import interpolate_spectra

CODE_ROOT = Path(__file__).resolve().parent.parent
if str(CODE_ROOT) not in sys.path:
    sys.path.insert(0, str(CODE_ROOT))

from maipy import mcgdirs as dirs
from source.dataset import get_subjects

PHASES = ("p2", "p5")
SESSIONS = tuple(phase.upper() for phase in PHASES)
OVERWRITE = True
DO_INTERPOLATION = True
IN_CLUSTER = True
DEFAULTS_FITTING_PARAM = "fooofdefaults"
FITTING_AS = "finley"  # "enigma" or "finley"
DEFINED_BANDS_AS = "longpaper"  # "enigma" or "longpaper"

if FITTING_AS == "enigma":
    JSON_FILE = (
        CODE_ROOT
        / "source"
        / f"aperiodic_fitting_params_{DEFAULTS_FITTING_PARAM}.json"
    )
    FITTING_BANDWIDTH = (1.0, 45.0)  # run_enigma_rest saves 1-45 Hz.
    MIN_PEAK_HEIGHT = 0.05
    VERBOSE = False
elif FITTING_AS == "finley":
    JSON_FILE = CODE_ROOT / "sens" / "aperiodic_fitting_params_finley.json"
else:
    raise ValueError(
        f"Unsupported FITTING_AS {FITTING_AS!r}; expected 'enigma' or 'finley'"
    )

INTERPOLATION_RANGE = (22, 24.4)

DATA_DIR = Path(dirs.mysandboxdatadir)
BIDS_ROOT = DATA_DIR / "BIDS_long_{session}_rest_arm{arm}"
JOBS_DIR = DATA_DIR / "fooof_rest_slurm_logs"

# Budgets apply to one dataset at a time within each sequential chunk.
CPUS_PER_JOB = 1
CLUSTER_MEM_GB_PER_JOB = 13  # Conservative request retained from the original.
CLUSTER_TOTAL_MEM_GB = 840
CLUSTER_TOTAL_CPUS = None  # Optional aggregate CPU cap.
CLUSTER_MAX_ACTIVE_JOBS = 128
CLUSTER_MAX_QUEUED_JOBS = 128  # Array tasks submitted in one wave.
CLUSTER_MAX_TIMEOUT_HOURS = 168
CLUSTER_SECS_PER_DATASET = 5 * 60  # Planning estimate; calibrate using job logs.
CLUSTER_TIMEOUT_SAFETY_FACTOR = 1.5
CLUSTER_TIMEOUT_OVERHEAD_MIN = 5
SLURM_PARTITION = None

# Keep these as plain dictionaries so Submitit can serialize the job.
BANDS = {
    "enigma": {"theta": [3, 6], "alpha": [8, 12], "beta": [13, 35]},
    # Match the 2betas definitions in sens/aperiodic_stier_sp_lme_maxT.py.
    # Gamma peaks are limited by the fitted frequency range (Finley: up to 40 Hz).
    "longpaper": {
        "theta": [4, 8],
        "alpha": [8, 12],
        "beta": [12, 30],
        "low_alpha": [8, 10],
        "high_alpha": [10, 12],
        "low_beta": [12, 20],
        "high_beta": [20, 30],
        "gamma": [30, 40],
    },
}


def main():
    """Select available, unfinished datasets, then run resource-limited chunks."""
    validate_configuration()
    fitting_parameters = load_fitting_parameters()
    validate_specparam_api()
    datasets = {}
    missing_inputs = []
    complete = 0
    subjects, arms = get_subjects(DATA_DIR, also_return_arm=True)
    # subjects = ["CC410091"]  # test
    # arms = [1]  # test
    for subject, arm in zip(subjects, arms):
        for session in SESSIONS:  # Skip P2 for now; only process P5.
            if not spectra_path(subject, session, arm).is_file():
                missing_inputs.append(f"{subject}_{session} (arm {arm})")
                continue
            if not OVERWRITE and all(path.is_file() for path in output_paths(subject, session, arm)):
                complete += 1
                continue
            datasets[f"{subject}_{session}"] = (subject, session, arm)
    if missing_inputs:
        print(f"Skipping {len(missing_inputs)} datasets without input TSVs: "
              + ", ".join(missing_inputs), flush=True)
    print(f"{complete} datasets already complete; {len(datasets)} datasets to fit.", flush=True)
    if not datasets:
        return {}
    if IN_CLUSTER:
        return submit_subjects(datasets, fitting_parameters)
    run_chunk(list(datasets.items()), fitting_parameters)
    return {}


def _validate_range(name, values, *, positive=False):
    if (
        not isinstance(values, (list, tuple))
        or len(values) != 2
        or not all(
            isinstance(value, (int, float)) and not isinstance(value, bool)
            for value in values
        )
        or values[0] >= values[1]
        or (positive and values[0] <= 0)
    ):
        qualifier = "positive, " if positive else ""
        raise ValueError(f"{name} must contain two {qualifier}increasing numbers")


def validate_configuration():
    if FITTING_AS not in {"enigma", "finley"}:
        raise ValueError(
            f"Unsupported FITTING_AS {FITTING_AS!r}; expected 'enigma' or 'finley'"
        )
    if DEFINED_BANDS_AS not in BANDS:
        raise ValueError(
            f"Unsupported DEFINED_BANDS_AS {DEFINED_BANDS_AS!r}; expected one of "
            f"{', '.join(sorted(BANDS))}"
        )
    if not isinstance(DO_INTERPOLATION, bool):
        raise ValueError("DO_INTERPOLATION must be a Boolean")
    if not isinstance(OVERWRITE, bool):
        raise ValueError("OVERWRITE must be a Boolean")
    if (
        not isinstance(CPUS_PER_JOB, int)
        or isinstance(CPUS_PER_JOB, bool)
        or CPUS_PER_JOB < 1
    ):
        raise ValueError("CPUS_PER_JOB must be a positive integer")
    _validate_range("INTERPOLATION_RANGE", INTERPOLATION_RANGE, positive=True)


def load_fitting_parameters(json_file=JSON_FILE):
    if not json_file.is_file():
        raise FileNotFoundError(f"FOOOF fitting parameters JSON file not found: {json_file}")

    with json_file.open(encoding="utf-8") as file_obj:
        parameters = json.load(file_obj)

    parameters.setdefault("verbose", False)
    parameters.setdefault("aperiodic_mode", "fixed")
    if FITTING_AS == "enigma":
        parameters["freq_range"] = FITTING_BANDWIDTH
        parameters["min_peak_height"] = MIN_PEAK_HEIGHT
        parameters["verbose"] = VERBOSE

    required = {
        "peak_width_limits",
        "max_n_peaks",
        "min_peak_height",
        "peak_threshold",
        "aperiodic_mode",
        "freq_range",
        "verbose",
    }
    missing = required.difference(parameters)
    if missing:
        raise ValueError(
            f"Missing FOOOF fitting parameter(s) in {json_file}: "
            f"{', '.join(sorted(missing))}"
        )

    peak_width_limits = parameters["peak_width_limits"]
    if (
        not isinstance(peak_width_limits, list)
        or len(peak_width_limits) != 2
        or not all(
            isinstance(value, (int, float)) and not isinstance(value, bool)
            for value in peak_width_limits
        )
        or not 0 < peak_width_limits[0] < peak_width_limits[1]
    ):
        raise ValueError("peak_width_limits must contain two increasing positive numbers")

    max_n_peaks = parameters["max_n_peaks"]
    if isinstance(max_n_peaks, str) and max_n_peaks.lower() == "inf":
        parameters["max_n_peaks"] = np.inf
    elif isinstance(max_n_peaks, int) and not isinstance(max_n_peaks, bool) and max_n_peaks >= 0:
        parameters["max_n_peaks"] = max_n_peaks
    else:
        raise ValueError("max_n_peaks must be a non-negative integer or 'inf'")

    for key in ("min_peak_height", "peak_threshold"):
        value = parameters[key]
        if not isinstance(value, (int, float)) or isinstance(value, bool) or value < 0:
            raise ValueError(f"{key} must be a non-negative number")

    if parameters["aperiodic_mode"] not in {"fixed", "knee"}:
        raise ValueError("aperiodic_mode must be either 'fixed' or 'knee'")

    _validate_range("freq_range", parameters["freq_range"], positive=True)
    if DO_INTERPOLATION and (
        INTERPOLATION_RANGE[0] < parameters["freq_range"][0]
        or INTERPOLATION_RANGE[1] > parameters["freq_range"][1]
    ):
        raise ValueError(
            f"INTERPOLATION_RANGE {INTERPOLATION_RANGE} must be contained within "
            f"the {FITTING_AS} fitting range {parameters['freq_range']}"
        )

    verbose = parameters["verbose"]
    if isinstance(verbose, str):
        normalized = verbose.strip().lower()
        if normalized not in {"true", "false"}:
            raise ValueError("verbose must be a Boolean or the string 'true'/'false'")
        parameters["verbose"] = normalized == "true"
    elif not isinstance(verbose, bool):
        raise ValueError("verbose must be a Boolean or the string 'true'/'false'")

    return parameters


def derivatives_dir(session, arm):
    return Path(str(BIDS_ROOT).format(session=session.lower(), arm=arm)) / "derivatives"


def spectra_path(subject, session, arm):
    return (derivatives_dir(session, arm) / "ENIGMA_MEG"
            / f"sub-{subject}" / f"ses-{session}" / "meg"
            / f"sub-{subject}_ses-{session}_meg_label_task-rest_spectra.tsv")


def output_paths(subject, session, arm):
    output_dir = (derivatives_dir(session, arm) / "after_enigma" / "fooof_results"
                  / f"sub-{subject}" / f"ses-{session}")
    prefix = f"sub-{subject}_ses-{session}_{FITTING_AS}_fooof{'_interp' if DO_INTERPOLATION else ''}"
    return (output_dir / f"{prefix}_raw_results.csv",
            output_dir / f"{prefix}_{DEFINED_BANDS_AS}_bands.csv")


def validate_specparam_api():
    fit_parameters = inspect.signature(SpectralGroupModel.fit).parameters
    to_df_parameters = inspect.signature(SpectralGroupModel.to_df).parameters
    if "n_jobs" not in fit_parameters or "peak_org" not in to_df_parameters:
        raise RuntimeError(
            "The installed specparam version is incompatible: expected "
            "SpectralGroupModel.fit(..., n_jobs=...) and to_df(peak_org)."
        )


def load_enigmameg_spectra(subject, session, arm):
    """Separate parcel names from numeric frequency columns, preserving row order."""
    input_fname = spectra_path(subject, session, arm)
    parcel_spectra_df = pd.read_csv(input_fname, sep="\t")
    if parcel_spectra_df.empty or "parcel" not in parcel_spectra_df.columns:
        raise ValueError(f"Expected a nonempty TSV with a parcel column: {input_fname}")
    labels = parcel_spectra_df.pop("parcel")
    if labels.isna().any() or labels.astype(str).str.strip().eq("").any() or labels.duplicated().any():
        raise ValueError(f"Parcel names must be nonempty and unique: {input_fname}")
    numeric_freqs = pd.to_numeric(parcel_spectra_df.columns, errors="coerce")
    if numeric_freqs.isna().any():
        raise ValueError(f"Non-numeric frequency column(s) in {input_fname}")
    return labels.astype(str).tolist(), parcel_spectra_df


def validate_spectra(freqs, powers, input_context):
    if freqs.ndim != 1 or powers.ndim != 2:
        raise ValueError(f"Expected 1D frequencies and 2D spectra in {input_context}")
    if powers.shape[1] != freqs.size:
        raise ValueError(
            f"Frequency count ({freqs.size}) does not match spectra columns "
            f"({powers.shape[1]}) in {input_context}"
        )
    if freqs.size < 2:
        raise ValueError(f"At least two frequency bins are required in {input_context}")
    if not np.all(np.isfinite(freqs)):
        raise ValueError(f"Frequencies contain NaN or infinite values in {input_context}")
    if len(np.unique(freqs)) != freqs.size:
        raise ValueError(f"Frequencies contain duplicate bins in {input_context}")
    if not np.all(np.isfinite(powers)):
        raise ValueError(f"Spectra contain NaN or infinite values in {input_context}")
    if np.any(powers <= 0):
        raise ValueError(
            f"Spectra must contain strictly positive power values in {input_context}"
        )

def fooof_on_enigma_parcels(subject, session, arm, fitting_parameters=None):
    start_time = perf_counter()
    validate_configuration()

    raw_output_fname, output_fname = output_paths(subject, session, arm)
    output_dir = raw_output_fname.parent

    # Check if the output files already exist and skip processing if they do (unless OVERWRITE is True)
    if raw_output_fname.exists() and output_fname.exists() and not OVERWRITE:
        elapsed = perf_counter() - start_time
        print(
            f"FOOOF results for subject {subject}, session {session} already exist. "
            f"Skipping. Elapsed time: {elapsed:.2f} seconds."
        )
        return

    # Load fitting parameters if not provided
    if fitting_parameters is None:
        fitting_parameters = load_fitting_parameters()

    labels, parcel_spectra_df = load_enigmameg_spectra(subject, session, arm)

    freqs = parcel_spectra_df.columns.to_numpy(dtype=float)
    powers = parcel_spectra_df.to_numpy(dtype=float)
    context = f"subject {subject}, session {session}"
    validate_spectra(freqs, powers, context)

    if not np.all(np.diff(freqs) > 0):
        sort_indices = np.argsort(freqs)
        freqs = freqs[sort_indices]
        powers = powers[:, sort_indices]

    if not np.allclose(np.diff(freqs), np.diff(freqs)[0]):
        raise ValueError(f"Frequency bins must be evenly spaced for {context}")

    # Limit the frequency range to the fitting bandwidth specified in the fitting parameters
    fitting_range = fitting_parameters["freq_range"]
    if fitting_range[0] < freqs[0] or fitting_range[1] > freqs[-1]:
        raise ValueError(f"Fitting range {fitting_range} exceeds available frequencies for {context}")
    frequency_mask = (freqs >= fitting_range[0]) & (freqs <= fitting_range[1])
    if not np.any(frequency_mask):
        raise ValueError(
            f"No frequencies fall within fitting bandwidth {fitting_range} "
            f"for {context}"
        )
    freqs = freqs[frequency_mask]
    powers = powers[:, frequency_mask]
    validate_spectra(freqs, powers, context)

    # Interpolate Golan's 23.4 Hz noise if DO_INTERPOLATION is True
    if DO_INTERPOLATION:
        interpolation_mask = (
            (freqs >= INTERPOLATION_RANGE[0])
            & (freqs <= INTERPOLATION_RANGE[1])
        )
        interpolation_indices = np.flatnonzero(interpolation_mask)
        if interpolation_indices.size == 0:
            raise ValueError(
                f"Interpolation range {INTERPOLATION_RANGE} contains no frequency "
                f"bins for {context}"
            )
        if interpolation_indices[0] < 3 or interpolation_indices[-1] + 3 >= freqs.size:
            raise ValueError(
                f"Interpolation range {INTERPOLATION_RANGE} lacks the required "
                f"three-bin buffer for {context}"
            )
        freqs, powers = interpolate_spectra(
            freqs, powers, list(INTERPOLATION_RANGE)
        )
        validate_spectra(freqs, powers, context)

    # Fit the FOOOF model to the spectra using the specified fitting parameters
    fg = SpectralGroupModel(
        peak_width_limits=fitting_parameters["peak_width_limits"],
        min_peak_height=fitting_parameters["min_peak_height"],
        peak_threshold=fitting_parameters["peak_threshold"],
        max_n_peaks=fitting_parameters["max_n_peaks"],
        aperiodic_mode=fitting_parameters["aperiodic_mode"],
        verbose=fitting_parameters["verbose"],
    )
    fg.fit(freqs, powers, fitting_range, n_jobs=CPUS_PER_JOB)

    results = fg.get_results()
    if fg.n_null_:
        print(
            f"Warning: {fg.n_null_} of {len(labels)} fits were null for {context}."
        )
    if len(results) != len(labels):
        raise RuntimeError(
            f"specparam returned {len(results)} results for {len(labels)} parcels "
            f"for {context}"
        )

    max_fitted_peaks = max(
        (len(result.peak_params) for result in results), default=0
    )

    # Create a DataFrame of the raw FOOOF results
    fooof_results_df = fg.to_df(max(1, max_fitted_peaks))
    if len(fooof_results_df) != len(labels):
        raise RuntimeError(
            f"specparam dataframe has {len(fooof_results_df)} rows for "
            f"{len(labels)} parcels for {context}"
        )
    fooof_results_df.insert(0, "parcel", labels)

    # Save the results in the derivatives/after_enigma/fooof_results folder
    output_dir.mkdir(parents=True, exist_ok=True)
    fooof_results_df.to_csv(raw_output_fname, index=False)

    # Create a DataFrame of the band-classified results using the defined bands
    custom_bands = specparam.Bands(BANDS[DEFINED_BANDS_AS])
    fooof_bands_df = fg.to_df(peak_org=custom_bands)
    band_columns = []
    renamed_columns = {}
    for band_name, _ in custom_bands:
        source_columns = (
            f"{band_name}_pw",
            f"{band_name}_cf",
            f"{band_name}_bw",
        )
        missing_columns = [
            column
            for column in source_columns
            if column not in fooof_bands_df.columns
        ]
        if missing_columns:
            raise RuntimeError(
                "specparam did not return the expected band column(s): "
                f"{', '.join(missing_columns)}"
            )

        band_columns.extend(source_columns)
        renamed_columns.update({
            f"{band_name}_pw": f"{band_name}_power",
            f"{band_name}_cf": f"{band_name}_peak_frequency",
            f"{band_name}_bw": f"{band_name}_bandwidth",
        })

    gof_columns = [
        column
        for column in ("error", "r_squared")
        if column in fooof_bands_df.columns
    ]
    aperiodic_columns = [
        column
        for column in fooof_bands_df.columns
        if column not in band_columns and column not in gof_columns
    ]
    fooof_bands_df = fooof_bands_df.loc[
        :, aperiodic_columns + band_columns + gof_columns
    ].rename(columns=renamed_columns)
    if len(fooof_bands_df) != len(labels):
        raise RuntimeError(
            f"Band dataframe has {len(fooof_bands_df)} rows for "
            f"{len(labels)} parcels for {context}"
        )
    fooof_bands_df.insert(0, "parcel", labels)
    # Save the band-classified results in the derivatives/after_enigma/fooof_results folder
    fooof_bands_df.to_csv(output_fname, index=False)

    elapsed = perf_counter() - start_time
    print(
        f"Saved raw FOOOF results to {raw_output_fname} and \nband-classified "
        f"results to {output_fname} for subject {subject}, session {session}. "
        f"\nElapsed time: {elapsed:.2f} seconds."
    )


def cluster_job_limits():
    """Return concurrent workers and datasets/job allowed by the budgets."""
    for name, value in {
        "CLUSTER_MEM_GB_PER_JOB": CLUSTER_MEM_GB_PER_JOB,
        "CLUSTER_TOTAL_MEM_GB": CLUSTER_TOTAL_MEM_GB,
        "CLUSTER_MAX_TIMEOUT_HOURS": CLUSTER_MAX_TIMEOUT_HOURS,
        "CLUSTER_SECS_PER_DATASET": CLUSTER_SECS_PER_DATASET,
    }.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive.")
    for name, value in {
        "CPUS_PER_JOB": CPUS_PER_JOB,
        "CLUSTER_MAX_ACTIVE_JOBS": CLUSTER_MAX_ACTIVE_JOBS,
        "CLUSTER_MAX_QUEUED_JOBS": CLUSTER_MAX_QUEUED_JOBS,
        **({"CLUSTER_TOTAL_CPUS": CLUSTER_TOTAL_CPUS}
           if CLUSTER_TOTAL_CPUS is not None else {}),
    }.items():
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{name} must be a positive integer.")
    if (not math.isfinite(CLUSTER_TIMEOUT_SAFETY_FACTOR)
            or CLUSTER_TIMEOUT_SAFETY_FACTOR < 1):
        raise ValueError("Timeout safety factor must be finite and at least 1.")
    if (not math.isfinite(CLUSTER_TIMEOUT_OVERHEAD_MIN)
            or CLUSTER_TIMEOUT_OVERHEAD_MIN < 0):
        raise ValueError("Timeout overhead must be finite and nonnegative.")

    caps = [
        math.floor(CLUSTER_TOTAL_MEM_GB / CLUSTER_MEM_GB_PER_JOB),
        CLUSTER_MAX_ACTIVE_JOBS,
        CLUSTER_MAX_QUEUED_JOBS,
    ]
    if CLUSTER_TOTAL_CPUS is not None:
        caps.append(CLUSTER_TOTAL_CPUS // CPUS_PER_JOB)
    max_workers = min(caps)
    if max_workers < 1:
        raise ValueError("One job exceeds the total memory or CPU budget.")
    available_minutes = (
        math.floor(CLUSTER_MAX_TIMEOUT_HOURS * 60)
        - CLUSTER_TIMEOUT_OVERHEAD_MIN
    )
    max_per_chunk = math.floor(
        available_minutes * 60
        / (CLUSTER_SECS_PER_DATASET * CLUSTER_TIMEOUT_SAFETY_FACTOR)
    )
    if max_per_chunk < 1:
        raise ValueError("One dataset's estimated timeout exceeds the walltime limit.")
    return max_workers, max_per_chunk


def plan_cluster_batches(datasets):
    """Yield balanced chunks and timeouts, splitting into sequential arrays."""
    max_workers, max_per_chunk = cluster_job_limits()
    items = list(datasets.items())
    capacity = max_workers * max_per_chunk
    for start in range(0, len(items), capacity):
        batch = items[start:start + capacity]
        n_workers = min(max_workers, len(batch))
        chunks = [batch[i::n_workers] for i in range(n_workers)]
        timeout_min = math.ceil(
            max(map(len, chunks)) * CLUSTER_SECS_PER_DATASET / 60
            * CLUSTER_TIMEOUT_SAFETY_FACTOR + CLUSTER_TIMEOUT_OVERHEAD_MIN
        )
        if timeout_min > math.floor(CLUSTER_MAX_TIMEOUT_HOURS * 60):
            raise ValueError("Estimated chunk timeout exceeds the walltime limit.")
        yield chunks, timeout_min


def run_chunk(chunk, fitting_parameters):
    """Process datasets sequentially and report failures after finishing the chunk."""
    import gc
    import time
    import traceback
    from submitit.core.utils import UncompletedJobError

    failed = []
    for dataset, inputs in chunk:
        subject, session, arm = inputs
        started = time.perf_counter()
        status = "failed"
        try:
            from threadpoolctl import threadpool_limits
            with threadpool_limits(limits=CPUS_PER_JOB):
                fooof_on_enigma_parcels(subject, session, arm, fitting_parameters)
            status = "completed"
        except UncompletedJobError:
            # Preserve Submitit's timeout/preemption handling.
            raise
        except Exception as exc:
            traceback.print_exc()
            failed.append((dataset, repr(exc)))
        finally:
            # Release spectra and fitted models between datasets in a chunk.
            gc.collect()
            print(
                f"{dataset}: {status}; elapsed "
                f"{(time.perf_counter() - started) / 60:.2f} minutes",
                flush=True,
            )
    if failed:
        raise RuntimeError(
            f"{len(failed)} of {len(chunk)} datasets failed; failures: {failed}"
        )


def submit_subjects(datasets, fitting_parameters):
    """Submit resource-limited chunk arrays and wait before starting each next array.

    Returns dataset-to-job handles; datasets in the same chunk share a handle.
    The submission process must remain running to manage subsequent arrays.
    """
    max_workers, max_per_chunk = cluster_job_limits()
    if not datasets:
        return {}
    print(
        f"Planning {len(datasets)} datasets: up to {max_workers} concurrent jobs, "
        f"{max_per_chunk} datasets/job within the walltime limit; "
        f"estimated {CLUSTER_SECS_PER_DATASET / 60:g} minutes/dataset "
        "before timeout headroom. Queue delays are additional.",
        flush=True,
    )

    JOBS_DIR.mkdir(parents=True, exist_ok=True)

    # Make this module and maipy importable on compute nodes.
    rest_pythonpath = os.pathsep.join((str(CODE_ROOT / "source"), str(CODE_ROOT)))
    inherited_pythonpath = os.environ.get("PYTHONPATH")
    if inherited_pythonpath:
        rest_pythonpath += os.pathsep + inherited_pythonpath

    parameters = {
        "cpus_per_task": CPUS_PER_JOB,
        "mem_gb": CLUSTER_MEM_GB_PER_JOB,
        "nodes": 1,
        "tasks_per_node": 1,
        "slurm_setup": [
            f"export PYTHONPATH={shlex.quote(rest_pythonpath)}",
        ],
    }

    if SLURM_PARTITION is not None:
        parameters["slurm_partition"] = SLURM_PARTITION

    jobs = {}
    for batch_index, (chunks, timeout_min) in enumerate(plan_cluster_batches(datasets), 1):
        executor = submitit.AutoExecutor(
            folder=str(JOBS_DIR / "%j"), cluster="slurm",
        )
        executor.update_parameters(
            **parameters,
            timeout_min=timeout_min,
            name=f"fooof_rest_batch-{batch_index}",
            slurm_array_parallelism=len(chunks),
        )
        batch_jobs = []
        with executor.batch():
            for chunk in chunks:
                job = executor.submit(run_chunk, chunk, fitting_parameters)
                batch_jobs.append(job)
                for dataset, _ in chunk:
                    jobs[dataset] = job
        longest_chunk = max(map(len, chunks))
        print(
            f"Submitted batch {batch_index}: {len(chunks)} jobs, "
            f"up to {longest_chunk} datasets/job; "
            f"{len(chunks) * CLUSTER_MEM_GB_PER_JOB:g} GB total requested, "
            f"{len(chunks) * CPUS_PER_JOB} CPUs; "
            f"estimated batch runtime {longest_chunk * CLUSTER_SECS_PER_DATASET / 60:g} "
            f"minutes plus queue delays; timeout {timeout_min} minutes/job; "
            f"job IDs: {', '.join(str(job.job_id) for job in batch_jobs)}; "
            f"logs: {JOBS_DIR}",
            flush=True,
        )
        errors = []
        for job in batch_jobs:
            try:
                job.result()
            except Exception as exc:
                errors.append((job.job_id, repr(exc)))
        if errors:
            raise RuntimeError(
                f"Batch {batch_index}: {len(errors)} of {len(batch_jobs)} chunks "
                f"failed; first failures: {errors[:5]}. No further batches submitted."
            )
    return jobs


if __name__ == "__main__":
    main()
