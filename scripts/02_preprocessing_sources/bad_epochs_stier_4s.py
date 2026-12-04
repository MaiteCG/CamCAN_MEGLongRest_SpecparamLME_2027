"""Detect bad 4-second rest epochs in STIER data without head transformation.

Based on bad_epochs_stier_2s.py and the muscle-rejection approach described
by Stier et al. (2023), NeuroImage 278. Keep the original MNE filtering and
muscle-score settings: this is an adaptation, not an exact implementation
of the paper's Butterworth filters or channel-score normalization.

Run after Maxwell filtering (proc-sss). Epoch indices refer to nonoverlapping
4-second windows starting at 30 seconds, within the interval [30, 532) seconds.
The last two seconds do not form a complete epoch and are unused.
Existing BAD annotations also contribute to rejection. This script writes
selection metadata; it does not modify the input FIF files.

Edit SUBJECTS, PHASES, OVERWRITE and RUN_ON_CLUSTER below, then run this
script without arguments. In cluster mode, keep the coordinator running
until all arrays finish. Workers write separate dataset reports; the
coordinator writes the shared counts and an index linking to those reports.
"""

import gc
from html import escape
import json
import logging
import math
import os
from pathlib import Path
import shlex
import sys
import tempfile
import time

# Avoid the shared ~/.mne/config lock on network-mounted home directories.
# SLURM also exports this before Submitit imports/unpickles MNE.
os.environ.setdefault("MNE_DONTWRITE_HOME", "true")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
from mne.preprocessing import annotate_muscle_zscore
import numpy as np
import pandas as pd

CODE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CODE_DIR))
from maipy import mcgdirs as dirs
from common.dataset import get_subjects
from common.rest_epoch_config import (
    REST_START_TIME, REST_END_TIME, REST_EPOCH_LEN,
    stier_selection_description, stier_selection_filename,
)

DATA_DIR = Path(dirs.mysandboxdatadir)
LOGGER = logging.getLogger(__name__)

# Dataset and processing settings.
PHASES = ("p2", "p5")
ARMS = (1, 2)
TASK = "rest"
PIPVER = "stier"
LFREQ = 0.1  # Input derivative folder label, not the detection high-pass.
HFREQ = 145.0
FSAMPLE = 300.0
FRANGE = f"{LFREQ:.1f}-{HFREQ:g}Hz"
TRANS = False
ZMM = 44
PROC = "sss"
CROP_START = REST_START_TIME
CROP_END = REST_END_TIME  # Exclusive end, in seconds from recording time zero.
EPOCHDUR = REST_EPOCH_LEN
SELECTION_DESCRIPTION = stier_selection_description(CROP_START, CROP_END, EPOCHDUR)
OVERWRITE = False
SUBJECTS = None  # None: all subjects from get_subjects; otherwise a list of IDs.
RUN_ON_CLUSTER = True  # True: submit chunked SLURM arrays; False: run locally.

# Each chunk processes datasets sequentially. MNE uses four worker threads;
# BLAS threads stay at one to avoid nested parallelism. Threads avoid child
# imports competing for the shared MNE config lock and loky tracker failures.
# Representative input header: 348 channels at 1000 Hz. A 532-second synthetic
# profile with four CPUs took ~19 s and peaked at ~6.1 GiB summed parent/child
# RSS on the development host, excluding real FIF/network I/O. These requests
# include headroom for shared storage, temporary arrays and slower nodes.
CPUS_PER_JOB = 4
CLUSTER_MEM_GB_PER_JOB = 12
CLUSTER_TOTAL_MEM_GB = 840  # Planning budget; not detected available memory.
CLUSTER_TOTAL_CPUS = 128  # Planning budget for this run; None disables the cap.
CLUSTER_MAX_ACTIVE_JOBS = 128
CLUSTER_MAX_QUEUED_JOBS = 128
CLUSTER_MAX_TIMEOUT_HOURS = 168
CLUSTER_SECS_PER_DATASET = 2 * 60  # Actual run: 17-45 s/dataset; retain I/O headroom.
CLUSTER_TIMEOUT_SAFETY_FACTOR = 2.0
CLUSTER_TIMEOUT_OVERHEAD_MIN = 5
SLURM_PARTITION = None

# Preserve the MNE-based detection settings of the 2-second script.
DETECTION_HIGHPASS = 1.0
THRESHOLD_MUSCLE = 14
MUSCLE_FILTER_FREQ = (110, 140)
MIN_LENGTH_GOOD = 0.2
MEG_TYPES = ("grad", "mag")

# Path templates, resolved separately for each phase and acquisition arm.
DERIV_FOLDER = f"mne-bids-pipeline_{PIPVER}_filt{FRANGE}_fs{FSAMPLE:g}Hz"
if TRANS:
    DERIV_FOLDER += f"_trans_z{ZMM}mm"
BIDS_ROOT = DATA_DIR / f"BIDS_long_{{phase}}_{TASK}_arm{{arm}}"
DERIV_ROOT = BIDS_ROOT / "derivatives"
PREP_DIR = DERIV_ROOT / DERIV_FOLDER

# Shared summary/report location, as in the original script.
PHASE_REF = "p5"
ARM_REF = 1
LOG_DIR = Path(str(PREP_DIR).format(phase=PHASE_REF, arm=ARM_REF)) / "bad_epochs"
LOG_FILE = LOG_DIR / f"bad_epochs_stier_{SELECTION_DESCRIPTION}.log"
N_EPOCHS_FILE = LOG_DIR / f"NumberOfGoodEpochs_stier_{SELECTION_DESCRIPTION}.tsv"
REPORT_FILE = LOG_DIR / f"Report_bad_epochs_stier_{SELECTION_DESCRIPTION}.html"
REPORT_STATE_FILE = REPORT_FILE.with_suffix(".h5")
DATASET_REPORTS_DIR = LOG_DIR / f"dataset_reports_{SELECTION_DESCRIPTION}"
JOBS_DIR = LOG_DIR / f"slurm_jobs_{SELECTION_DESCRIPTION}"


def main():
    """Run using only the configuration variables at the top of this file."""
    datasets = get_datasets()
    if RUN_ON_CLUSTER:
        cluster_job_limits()  # Validate budgets before writing/submitting work.
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG_FILE, encoding="utf-8", level=logging.INFO)
    ready, pending = [], []
    for dataset in datasets:
        cached = cached_result(dataset)
        raw_file, _ = subject_paths(**dataset)
        if cached is not None and (dataset_report_path(dataset).is_file() or not raw_file.is_file()):
            ready.append(cached)
        elif not raw_file.is_file():
            message = f"Missing input {raw_file}; skipping."
            print(message, flush=True)
            LOGGER.warning(message)
            ready.append({**dataset, "n_good": None, "status": "missing"})
        else:
            pending.append(dataset)
    update_summary(ready)
    if RUN_ON_CLUSTER:
        return ready + submit_datasets(pending)
    results = list(ready)
    for dataset in pending:
        completed = run_chunk([dataset])
        update_summary(completed)
        results.extend(completed)
    failures = [result for result in results if result["status"] == "failed"]
    if failures:
        raise RuntimeError(f"{len(failures)} datasets failed; first failures: {failures[:5]}")
    return results



def subject_paths(subject, phase, arm):
    """Return the input SSS file and output selection metadata file."""
    prep_dir = Path(str(PREP_DIR).format(phase=phase, arm=arm))
    meg_dir = prep_dir / f"sub-{subject}" / "meg"
    raw_file = meg_dir / f"sub-{subject}_task-{TASK}_run-01_proc-{PROC}_raw.fif"
    selection_file = meg_dir / stier_selection_filename(subject, CROP_START, CROP_END, EPOCHDUR)
    return raw_file, selection_file


def prepare_raw(raw):
    """Crop [CROP_START, CROP_END), then filter and resample."""
    sfreq = raw.info["sfreq"]
    end_sample = round(CROP_END * sfreq)
    if raw.n_times < end_sample:
        raise ValueError(
            f"Recording has {raw.n_times / sfreq:.3f} seconds of samples; "
            f"need data through {CROP_END} seconds."
        )
    # MNE crop includes tmax: subtract one actual sample, not a fixed 4 ms.
    raw.crop(tmin=CROP_START, tmax=(end_sample - 1) / sfreq).load_data()
    raw.filter(l_freq=DETECTION_HIGHPASS, h_freq=None, n_jobs=CPUS_PER_JOB)
    if not np.isclose(raw.info["sfreq"], FSAMPLE):
        raw.resample(FSAMPLE, npad="auto", n_jobs=CPUS_PER_JOB)
    return raw


def detect_bad_epochs(raw):
    """Score both channel types independently and reject their artifact union."""
    annotations_by_type = {}
    scores_by_type = {}
    channel_types = raw.get_channel_types()
    for meg_type in MEG_TYPES:
        if meg_type not in channel_types:
            LOGGER.warning("No %s channels; skipping that detector.", meg_type)
            continue
        # Do not change raw.annotations until BOTH detectors finish. MNE
        # masks existing BAD annotations while computing each muscle score.
        annotations, scores = annotate_muscle_zscore(
            raw,
            ch_type=meg_type,
            threshold=THRESHOLD_MUSCLE,
            min_length_good=MIN_LENGTH_GOOD,
            filter_freq=MUSCLE_FILTER_FREQ,
            n_jobs=CPUS_PER_JOB,
        )
        annotations_by_type[meg_type] = annotations
        scores_by_type[meg_type] = scores
    if not scores_by_type:
        raise ValueError("No magnetometer or gradiometer channels are available.")

    muscle_annotations = None
    for annotations in annotations_by_type.values():
        if muscle_annotations is None:
            muscle_annotations = annotations.copy()
        else:
            muscle_annotations += annotations
    existing_annotations = raw.annotations.copy()
    if existing_annotations.orig_time is None:
        # Raw stores annotation onsets including first_time, but
        # set_annotations adds first_time when orig_time is None. Convert
        # existing onsets back to recording-relative times before resetting.
        existing_annotations.onset -= raw.first_time
    raw.set_annotations(existing_annotations + muscle_annotations)

    epochs = mne.make_fixed_length_epochs(
        raw, duration=EPOCHDUR, reject_by_annotation=True, preload=False,
    )
    epochs.drop_bad()
    result = {
        "annot_muscle": muscle_annotations,
        # Keep a one-dimensional legacy score, now the maximum across types.
        # Individual channel-type traces are retained below for inspection.
        "scores_muscle": np.fmax.reduce(list(scores_by_type.values())),
        "good_epochs": epochs.selection.copy(),
        "annotations_by_type": annotations_by_type,
        "scores_muscle_by_type": scores_by_type,
        "epoch_duration": EPOCHDUR,
        "crop_start": CROP_START,
        "crop_duration": CROP_END - CROP_START,
        "n_epochs_total": len(epochs.drop_log),
        "sfreq": raw.info["sfreq"],
        "trans": TRANS,
    }
    return epochs, result


def add_report_figures(report, raw, epochs, result, subject, phase, arm):
    """Plot both muscle traces and the epoch rejection summary."""
    fig, axes = plt.subplots(len(result["scores_muscle_by_type"]), 1, squeeze=False)
    for ax, (meg_type, scores) in zip(axes[:, 0], result["scores_muscle_by_type"].items()):
        ax.plot(raw.times, scores)
        ax.axhline(THRESHOLD_MUSCLE, color="r")
        ax.set(xlabel="Time (s)", ylabel="z-score", title=f"Muscle activity: {meg_type}")
    fig.tight_layout()
    try:
        report.add_figure(
            fig=fig, title=f"{subject} {phase} - Muscle scores",
            image_format="PNG", tags=[subject, phase, str(arm)],
            section="Muscle Scores", replace=True,
        )
    finally:
        plt.close(fig)
    fig = epochs.plot_drop_log(show=False)
    try:
        report.add_figure(
            fig=fig, title=f"{subject} {phase} - Dropped epochs",
            image_format="PNG", tags=[subject, phase, str(arm)],
            section="Drop Logs", replace=True,
        )
    finally:
        plt.close(fig)


def get_datasets():
    """Build unique subject/phase work items from the module settings."""
    if (not 0 <= CROP_START < CROP_END or EPOCHDUR <= 0
            or CROP_END - CROP_START < EPOCHDUR):
        raise ValueError("Crop bounds must satisfy 0 <= start < end and contain a full epoch.")
    if FSAMPLE <= 2 * MUSCLE_FILTER_FREQ[1]:
        raise ValueError("FSAMPLE must exceed twice the muscle filter's upper frequency.")
    if not PHASES or len(set(PHASES)) != len(PHASES) or set(PHASES) - {"p2", "p5"}:
        raise ValueError("PHASES must contain unique entries from ('p2', 'p5').")
    if isinstance(CPUS_PER_JOB, bool) or not isinstance(CPUS_PER_JOB, int) or CPUS_PER_JOB < 1:
        raise ValueError("CPUS_PER_JOB must be a positive integer.")

    all_subjects, arms = get_subjects(DATA_DIR, also_return_arm=True)
    all_subjects = [str(subject).removeprefix("sub-") for subject in all_subjects]
    if len(all_subjects) != len(arms):
        raise ValueError("The subject and arm lists have different lengths.")
    if len(set(all_subjects)) != len(all_subjects):
        raise ValueError("The subjects table contains duplicate subject IDs.")
    subject_arms = dict(zip(all_subjects, arms))
    if isinstance(SUBJECTS, str):
        raise ValueError("SUBJECTS must be a list of IDs or None, not a string.")
    subjects = ([subject.removeprefix("sub-") for subject in SUBJECTS]
                if SUBJECTS is not None else all_subjects)
    if not subjects or len(set(subjects)) != len(subjects):
        raise ValueError("SUBJECTS must contain at least one unique subject ID.")
    if any(subject not in subject_arms for subject in subjects):
        raise ValueError("Requested subject is absent from the subjects table.")
    datasets = []
    for subject in subjects:
        arm = subject_arms[subject]
        if arm not in ARMS:
            raise ValueError(f"Invalid acquisition arm for {subject}: {arm}")
        datasets.extend(
            {"subject": subject, "phase": phase, "arm": int(arm)} for phase in PHASES
        )
    return datasets


def dataset_report_path(dataset):
    """Each dataset owns its report files, so workers never share writers."""
    return DATASET_REPORTS_DIR / (
        f"sub-{dataset['subject']}_ses-{dataset['phase']}_arm-{dataset['arm']}.html"
    )


def atomic_write(path, writer):
    """Replace a file only after its temporary sibling is fully written."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix=f".{path.stem}-", suffix=path.suffix, delete=False,
    ) as handle:
        temporary = Path(handle.name)
    try:
        writer(temporary)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def save_dataset_summary(dataset, summary):
    """Checkpoint each count independently, even if its chunk is interrupted."""
    _, selection_file = subject_paths(**dataset)
    atomic_write(
        selection_file.with_suffix(".summary.json"),
        lambda path: path.write_text(json.dumps(summary, indent=2) + "\n"),
    )


def cached_result(dataset, ignore_overwrite=False):
    """Read a completed selection for the submission-side summary."""
    _, selection_file = subject_paths(**dataset)
    if (OVERWRITE and not ignore_overwrite) or not selection_file.is_file():
        return None
    result = np.load(selection_file, allow_pickle=True).item()
    for key, expected in {
        "crop_start": CROP_START, "crop_duration": CROP_END - CROP_START,
        "epoch_duration": EPOCHDUR,
    }.items():
        if key not in result or not np.isclose(result[key], expected):
            raise ValueError(f"Cached selection has incompatible {key}: {selection_file}")
    return {**dataset, "n_good": len(result["good_epochs"]), "status": "cached"}


def recover_saved_results(datasets):
    """Recover counts from masks without loading recordings or submitting jobs."""
    recovered = []
    for dataset in datasets:
        result = cached_result(dataset, ignore_overwrite=True)
        if result is not None:
            recovered.append(result)
    return recovered


def process_dataset(dataset):
    """Write dataset-specific artifacts and return only a small summary."""
    from threadpoolctl import threadpool_limits
    from joblib import parallel_config

    subject, phase, arm = dataset["subject"], dataset["phase"], dataset["arm"]
    raw_file, selection_file = subject_paths(subject, phase, arm)
    report_file = dataset_report_path(dataset)
    cached = cached_result(dataset)
    if cached is not None and report_file.is_file():
        return cached
    if not raw_file.is_file():
        if cached is not None:
            return cached
        message = f"Missing input {raw_file}; skipping {subject} {phase}."
        LOGGER.warning(message)
        print(message, flush=True)
        return {**dataset, "n_good": None, "status": "missing"}

    started = time.perf_counter()
    with threadpool_limits(limits=1), parallel_config(backend="threading"):
        with mne.io.read_raw_fif(raw_file, preload=False) as raw:
            # Short recordings are an expected skip; other processing errors
            # must propagate and be reported as failures.
            if raw.n_times < round(CROP_END * raw.info["sfreq"]):
                message = f"{subject} {phase}: recording shorter than {CROP_END}s; skipping."
                LOGGER.warning(message)
                print(message, flush=True)
                return {**dataset, "n_good": None, "status": "short"}
            prepare_raw(raw)
            if cached is None:
                epochs, result = detect_bad_epochs(raw)
            else:
                # Rebuild a missing report from the saved selection without
                # changing its mask or repeating the muscle detection.
                result = np.load(selection_file, allow_pickle=True).item()
                epochs = mne.make_fixed_length_epochs(
                    raw, duration=EPOCHDUR, reject_by_annotation=False, preload=False,
                )
                epochs.drop_bad()
                epochs.drop(
                    np.flatnonzero(~np.isin(epochs.selection, result["good_epochs"])),
                    reason="BAD_cached_selection",
                )
            # Save the scientific result and count BEFORE rendering reports.
            # A report error or timeout must not discard completed detection.
            summary = {**dataset, "n_good": len(result["good_epochs"]),
                       "status": "selection_saved",
                       "elapsed_seconds": time.perf_counter() - started}
            if cached is None:
                atomic_write(selection_file, lambda path: np.save(path, result))
            save_dataset_summary(dataset, summary)
            report = mne.Report(title=f"STIER {EPOCHDUR}s: {subject} {phase}, trans={TRANS}")
            add_report_figures(report, raw, epochs, result, subject, phase, arm)
            report_file.parent.mkdir(parents=True, exist_ok=True)
            for output in (report_file.with_suffix(".h5"), report_file):
                atomic_write(
                    output, lambda path: report.save(path, overwrite=True, open_browser=False),
                )
            summary = {**dataset, "n_good": len(result["good_epochs"]),
                       "status": "completed" if cached is None else "cached",
                       "elapsed_seconds": time.perf_counter() - started}
            save_dataset_summary(dataset, summary)
            print(
                f"{subject} {phase}: {summary['n_good']}/{len(epochs.drop_log)} good epochs; "
                f"elapsed {summary['elapsed_seconds']:.2f} seconds.", flush=True,
            )
            return summary


def update_summary(results):
    """Only the coordinator updates the shared counts and report index."""
    if not results:
        return
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    subjects = [result["subject"] for result in results]

    if N_EPOCHS_FILE.is_file():
        counts = pd.read_csv(N_EPOCHS_FILE, sep="\t", index_col="id")
        counts = counts.reindex(index=counts.index.union(subjects).unique())
    else:
        counts = pd.DataFrame(index=pd.Index(sorted(set(subjects)), name="id"))
    # Preserve counts for phases excluded from this particular invocation.
    for phase in PHASES:
        if phase not in counts:
            counts[phase] = pd.NA
    counts = counts.astype("Int64")
    for result in results:
        counts.loc[result["subject"], result["phase"]] = (
            result["n_good"] if result["n_good"] is not None else pd.NA
        )
    # Preserve counts even if generating the aggregate report later fails.
    atomic_write(N_EPOCHS_FILE, lambda path: counts.to_csv(path, sep="\t", index_label="id"))
    report = (mne.open_report(REPORT_STATE_FILE) if REPORT_STATE_FILE.is_file()
              else mne.Report(title=f"STIER muscle rejection: {EPOCHDUR}s epochs, trans={TRANS}"))

    for result in results:
        subject, phase = result["subject"], result["phase"]
        counts.loc[subject, phase] = (result["n_good"]
                                     if result["n_good"] is not None else pd.NA)
        detail_file = dataset_report_path(result)
        text = f"{escape(subject)} {escape(phase)}: {escape(result['status'])}; good epochs: {result['n_good']}."
        if detail_file.is_file():
            relative = detail_file.relative_to(REPORT_FILE.parent).as_posix()
            text += f' <a href="{escape(relative, quote=True)}">Open detailed report</a>'
        report.add_html(
            f"<p>{text}</p>", title=f"{subject} {phase} - Dataset report",
            section="Dataset reports", tags=[subject, phase], replace=True,
        )
    for output in (REPORT_STATE_FILE, REPORT_FILE):
        atomic_write(
            output, lambda path: report.save(path, overwrite=True, open_browser=False),
        )


def cluster_job_limits():
    """Return the concurrent job cap and datasets/job fitting the walltime."""
    for name, value in {
        "CLUSTER_MEM_GB_PER_JOB": CLUSTER_MEM_GB_PER_JOB,
        "CLUSTER_TOTAL_MEM_GB": CLUSTER_TOTAL_MEM_GB,
        "CLUSTER_MAX_TIMEOUT_HOURS": CLUSTER_MAX_TIMEOUT_HOURS,
        "CLUSTER_SECS_PER_DATASET": CLUSTER_SECS_PER_DATASET,
    }.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive.")
    integer_settings = {
        "CPUS_PER_JOB": CPUS_PER_JOB,
        "CLUSTER_MAX_ACTIVE_JOBS": CLUSTER_MAX_ACTIVE_JOBS,
        "CLUSTER_MAX_QUEUED_JOBS": CLUSTER_MAX_QUEUED_JOBS,
    }
    if CLUSTER_TOTAL_CPUS is not None:
        integer_settings["CLUSTER_TOTAL_CPUS"] = CLUSTER_TOTAL_CPUS
    for name, value in integer_settings.items():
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
    max_per_chunk = math.floor(
        (math.floor(CLUSTER_MAX_TIMEOUT_HOURS * 60) - CLUSTER_TIMEOUT_OVERHEAD_MIN)
        * 60 / (CLUSTER_SECS_PER_DATASET * CLUSTER_TIMEOUT_SAFETY_FACTOR)
    )
    if max_per_chunk < 1:
        raise ValueError("One dataset's estimated timeout exceeds the walltime limit.")
    return max_workers, max_per_chunk


def plan_cluster_batches(datasets):
    """Yield balanced chunks and timeouts for sequential resource-limited arrays."""
    max_workers, max_per_chunk = cluster_job_limits()
    capacity = max_workers * max_per_chunk
    for start in range(0, len(datasets), capacity):
        batch = datasets[start:start + capacity]
        n_workers = min(max_workers, len(batch))
        chunks = [batch[i::n_workers] for i in range(n_workers)]
        timeout_min = math.ceil(
            max(map(len, chunks)) * CLUSTER_SECS_PER_DATASET / 60
            * CLUSTER_TIMEOUT_SAFETY_FACTOR + CLUSTER_TIMEOUT_OVERHEAD_MIN
        )
        if timeout_min > math.floor(CLUSTER_MAX_TIMEOUT_HOURS * 60):
            raise ValueError("Estimated chunk timeout exceeds the walltime limit.")
        yield chunks, timeout_min


def run_chunk(chunk):
    """Keep dataset successes when another fails; leave shared summaries alone."""
    import traceback

    results = []
    for dataset in chunk:
        try:
            results.append(process_dataset(dataset))
        except Exception as exc:
            # Submitit's timeout/preemption exceptions must escape the worker.
            # Import lazily so local mode does not require Submitit.
            if RUN_ON_CLUSTER:
                from submitit.core.utils import UncompletedJobError
                if isinstance(exc, UncompletedJobError):
                    raise
            traceback.print_exc()
            saved = cached_result(dataset, ignore_overwrite=True)
            failed = {**dataset, "n_good": saved["n_good"] if saved else None,
                      "status": "failed", "error": repr(exc)}
            save_dataset_summary(dataset, failed)
            results.append(failed)
        finally:
            gc.collect()
    return results


def submit_datasets(datasets):
    """Wait for each chunk array, merge summaries, then launch the next array.

    Keep the submission process running: it manages subsequent arrays and is
    the only writer of the shared TSV and report index. Worker artifacts are
    separate per dataset and can be recovered by running this script again.
    """
    import submitit

    max_workers, _ = cluster_job_limits()
    if not datasets:
        return []
    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    pythonpath = os.pathsep.join((str(Path(__file__).resolve().parent), str(CODE_DIR)))
    if os.environ.get("PYTHONPATH"):
        pythonpath += os.pathsep + os.environ["PYTHONPATH"]
    print(
        f"Planning {len(datasets)} datasets; at most {max_workers} simultaneous jobs, "
        f"{CPUS_PER_JOB} CPUs and {CLUSTER_MEM_GB_PER_JOB:g} GB/job. "
        f"Runtime estimate: {CLUSTER_SECS_PER_DATASET / 60:g} minutes/dataset, "
        "plus queue delays.", flush=True,
    )
    all_results = []
    for batch_index, (chunks, timeout_min) in enumerate(plan_cluster_batches(datasets), 1):
        executor = submitit.AutoExecutor(folder=str(JOBS_DIR / "%j"), cluster="slurm")
        parameters = {
            "name": f"bad_epochs_{EPOCHDUR}s_batch-{batch_index}",
            "timeout_min": timeout_min,
            "cpus_per_task": CPUS_PER_JOB,
            "mem_gb": CLUSTER_MEM_GB_PER_JOB,
            "nodes": 1,
            "tasks_per_node": 1,
            "slurm_array_parallelism": len(chunks),
            "slurm_setup": [
                f"export PYTHONPATH={shlex.quote(pythonpath)}",
                # Must run before Submitit's unpickler imports MNE.
                "export MNE_DONTWRITE_HOME=true",
                "export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
                "BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1",
            ],
        }
        if SLURM_PARTITION is not None:
            parameters["slurm_partition"] = SLURM_PARTITION
        executor.update_parameters(**parameters)
        jobs = []
        with executor.batch():
            for chunk in chunks:
                jobs.append(executor.submit(run_chunk, chunk))
        print(
            f"Batch {batch_index}: {len(chunks)} jobs, up to {max(map(len, chunks))} "
            f"datasets/job, {timeout_min} minutes/job; total requested "
            f"{len(chunks) * CLUSTER_MEM_GB_PER_JOB:g} GB and "
            f"{len(chunks) * CPUS_PER_JOB} CPUs; "
            f"job IDs: {', '.join(str(job.job_id) for job in jobs)}; logs: {JOBS_DIR}",
            flush=True,
        )
        batch_results, errors = [], []
        for job, chunk in zip(jobs, chunks):
            try:
                results = job.result()
                batch_results.extend(results)
                errors.extend(result for result in results if result["status"] == "failed")
            except Exception as exc:
                errors.append({"job_id": job.job_id, "error": repr(exc)})
                # A killed chunk cannot return results, but completed masks
                # still provide their counts. Do not lose those successes.
                batch_results.extend(recover_saved_results(chunk))
        update_summary(batch_results)
        all_results.extend(batch_results)
        if errors:
            raise RuntimeError(
                f"Batch {batch_index} failed; no further batches submitted. "
                f"First failures: {errors[:5]}"
            )
    return all_results


if __name__ == "__main__":
    main()
