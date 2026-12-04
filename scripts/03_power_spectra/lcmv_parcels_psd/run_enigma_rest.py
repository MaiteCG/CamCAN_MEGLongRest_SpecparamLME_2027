"""
This script is designed to run the modified ENIGMA pipeline for the rest dataset that was preprocessed with the MNE-BIDS pipeline. It includes functions to load already preprocessed subject data, process it through various stages of the pipeline, and submit jobs to a SLURM cluster for parallel processing.

Date: 2026-09-08
"""

import math
import os
import shlex
import sys
from pathlib import Path


CODE_DIR = Path(__file__).resolve().parents[2]
SOURCE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE_DIR))
sys.path.insert(0, str(SOURCE_DIR))

from maipy import mcgdirs as dirs

from common.dataset import get_subjects
from enigma_rest.rest_process import RestProcess
from common.rest_epoch_config import (
    REST_START_TIME, REST_END_TIME, REST_EPOCH_LEN, stier_selection_filename,
)

DATA_DIR = Path(dirs.mysandboxdatadir)

FORWARD_DIR = DATA_DIR / 'BIDS_test' / 'derivatives' / 'test_derivfolder_arej_local'
FREESURF_DIR = DATA_DIR / 'BIDS_test' / 'derivatives' / 'freesurf_long'

# Path templates resolved separately for each session and arm.
BIDS_ROOT = DATA_DIR / "BIDS_long_{session}_rest_arm{arm}"
DERIV_ROOT = BIDS_ROOT / "derivatives"
PREP_DIR = DERIV_ROOT / 'mne-bids-pipeline_stier_filt0.1-145Hz_fs300Hz'
PREP_ER_DIR = DERIV_ROOT / 'mne-bids-pipeline_erm_filt0.1-145Hz_fs300Hz'
EPOCH_STD_Z_THRESHOLD = 15.0  # Retained setting; lower it to enable rejection with <=125 epochs.

def get_directories_for_session_arm(session, arm):
    """Resolve the path templates for a session and acquisition arm."""
    session = session.removeprefix("ses-").lower()
    template_values = {"session": session, "arm": arm}
    bids_root = Path(str(BIDS_ROOT).format(**template_values))
    deriv_root = Path(str(DERIV_ROOT).format(**template_values))
    prep_dir = Path(str(PREP_DIR).format(**template_values))
    prep_er_dir = Path(str(PREP_ER_DIR).format(**template_values))
    return bids_root, deriv_root, prep_dir, prep_er_dir



RUN_ON_CLUSTER = True  # Set to False for local processing; True for SLURM cluster submission.

# Each job processes a chunk of subject/session datasets sequentially, so
# memory and CPU requests apply to one dataset at a time.
CPUS_PER_JOB = 4
CLUSTER_MEM_GB_PER_JOB = 32  # Initial request; calibrate using peak RSS.
# Planning budgets, matching lmeF_perm_parcels_rest.py. These do not
# query cluster availability or account for jobs launched by other scripts.
CLUSTER_TOTAL_MEM_GB = 840
CLUSTER_TOTAL_CPUS = None  # Optional total CPU budget; None disables this cap.
CLUSTER_MAX_ACTIVE_JOBS = 128
CLUSTER_MAX_QUEUED_JOBS = 128  # Maximum array tasks submitted in one wave.
CLUSTER_MAX_TIMEOUT_HOURS = 168  # Per job, not the entire analysis.
CLUSTER_SECS_PER_DATASET = 15 * 60  # Estimate from the previous run, not a benchmark.
CLUSTER_TIMEOUT_SAFETY_FACTOR = 1.5
CLUSTER_TIMEOUT_OVERHEAD_MIN = 5
SLURM_PARTITION = None  # Set if your cluster requires a partition.

# Must be accessible from both the submission host and compute nodes.
_, deriv_root, _, _ = get_directories_for_session_arm(session="p5", arm="1")  # Example session and arm; adjust as needed.
JOBS_DIR = deriv_root / "ENIGMA_MEG" / "slurm_logs"

def main():
    """
    Run the rest source pipeline for each subject and session.
    """

    subjects, arms = get_subjects(DATA_DIR, also_return_arm=True)
    # subjects = ['CC410091'] # test
    # arms = [1] # test
    
    if not subjects:
        raise ValueError("SUBJECTS contains no subject IDs.")

    datasets = {
        f"{subject}_{session}": subject_inputs(subject, arm, session)
        for subject, arm in zip(subjects, arms)
        for session in ("P2", "P5")  # Assuming sessions are P2 and P5; adjust as needed. /
    }

    # Check all inputs before submitting jobs, skipping incomplete datasets.
    valid_datasets = {}
    for dataset, inputs in datasets.items():
        subject, session = dataset.split("_")
        if check_inputs(subject, session, inputs):
            valid_datasets[dataset] = inputs

    if not valid_datasets:
        raise ValueError("No datasets have all required inputs.")

    if RUN_ON_CLUSTER:
        return submit_subjects(valid_datasets)

    for dataset, inputs in valid_datasets.items():
        subject, session = dataset.split("_")
        process_subject(subject, session, inputs, CPUS_PER_JOB)


# --------------------------------------------------------------
def subject_inputs(subject, arm, session):
    """Build input paths using the dataset's existing layout."""
    subject = subject.removeprefix("sub-")
    basename = f"sub-{subject}"
    session = session.removeprefix("ses-")
    basename2 = f"ses-{session}"

    bids_root, deriv_root, prep_dir, prep_er_dir = get_directories_for_session_arm(session, arm)

    return {
        "preproc_file": (
            prep_dir / basename / "meg"
            / f"{basename}_task-rest_run-01_proc-filtecg04eog08_raw.fif"
        ),
        "preproc_er_file": (
            prep_er_dir / basename / "meg"
            / f"{basename}_task-noise_proc-filt_raw.fif"
        ),
        "forward_file": (
            FORWARD_DIR / basename / basename2 / "meg"
            / f"{basename}_{basename2}_fwd.fif"
        ),
        "good_epochs_file": (
            prep_dir / basename / "meg"
            / stier_selection_filename(subject, REST_START_TIME, REST_END_TIME, REST_EPOCH_LEN)
        ),
        "bids_root": bids_root,
        "deriv_root": deriv_root,
    }

def process_subject(subject, session, inputs, n_jobs):
    """Run inside a compute job, or directly for local processing."""
    # Limit numerical-library threads independently of MNE's n_jobs.
    from threadpoolctl import threadpool_limits

    if not check_inputs(subject, session, inputs):
        raise FileNotFoundError(f"Inputs unavailable for sub-{subject} ses-{session}.")

    with threadpool_limits(limits=n_jobs):
        proc = RestProcess(
            subject=subject,
            session=session,
            subjects_dir=FREESURF_DIR,
            run=None,
            task="rest",
            emptyroom_tagname="noise",
            n_jobs=n_jobs,
            rest_start_time=REST_START_TIME,
            rest_end_time=REST_END_TIME,
            epoch_len=REST_EPOCH_LEN,
            epoch_std_z_threshold=EPOCH_STD_Z_THRESHOLD,
            **inputs,
        )

        proc.run_rest_source_pipeline()

    # Return a small result; do not serialize the processing object.
    return subject

def check_inputs(subject, session, inputs):
    """Check recording files and root directories without loading data."""
    file_keys = ("preproc_file", "preproc_er_file", "forward_file", "good_epochs_file")
    directory_keys = ("bids_root", "deriv_root")
    missing = [Path(inputs[key]) for key in file_keys if not Path(inputs[key]).is_file()]
    missing.extend(
        Path(inputs[key]) for key in directory_keys
        if not Path(inputs[key]).is_dir()
    )

    print(f"Checking inputs for sub-{subject} ses-{session}:")

    fs_subject_dir = FREESURF_DIR / f"sub-{subject}_ses-{session}"
    if not fs_subject_dir.is_dir():
        missing.append(fs_subject_dir)

    if missing:
        paths = "\n".join(f"  {path}" for path in missing)
        print(
            f"Missing inputs for sub-{subject} ses-{session}:\n{paths}"
        )
        return False
    
    return True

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


def run_chunk(chunk, n_jobs):
    """Process datasets sequentially and report failures after finishing the chunk."""
    import gc
    import time
    import traceback
    from submitit.core.utils import UncompletedJobError

    failed = []
    for dataset, inputs in chunk:
        subject, session = dataset.split("_")
        started = time.perf_counter()
        status = "failed"
        try:
            process_subject(subject, session, inputs, n_jobs)
            status = "completed"
        except UncompletedJobError:
            # Preserve Submitit's timeout/preemption handling.
            raise
        except Exception as exc:
            traceback.print_exc()
            failed.append((dataset, repr(exc)))
        finally:
            # Recording arrays and beamformer objects must not accumulate
            # between datasets in a long-lived chunk worker.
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


def submit_subjects(datasets):
    """Submit resource-limited chunk arrays and wait before starting each next array.

    Returns dataset-to-job handles; datasets in the same chunk share a handle.
    The submission process must remain running to manage subsequent arrays.
    """
    import submitit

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

    # The worker must find enigma_rest before unpickling process_subject.
    # Changes to this process's sys.path do not configure the worker.
    rest_pythonpath = os.pathsep.join((str(SOURCE_DIR.resolve()), str(CODE_DIR)))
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
            name=f"enigma_rest_batch-{batch_index}",
            slurm_array_parallelism=len(chunks),
        )
        batch_jobs = []
        with executor.batch():
            for chunk in chunks:
                job = executor.submit(run_chunk, chunk, CPUS_PER_JOB)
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

def load_subjects_from_dir(dir_path):
    """Load subject IDs from a directory containing sub-<ID> folders."""
    dir_path = Path(dir_path)
    if not dir_path.is_dir():
        raise ValueError(f"{dir_path} is not a valid directory.")
    
    subjects = [folder.name.removeprefix("sub-") for folder in dir_path.iterdir() if folder.is_dir() and folder.name.startswith("sub-")]
    subjects.sort()  # Optional: sort the list of subjects
        
    return subjects

if __name__ == "__main__":
    main()
