"""Shared epoch grid for STIER rejection and the rest source pipeline."""

REST_START_TIME = 30
REST_END_TIME = 532  # Exclusive end; the trailing incomplete epoch is unused.
REST_EPOCH_LEN = 4


def stier_selection_description(
    start_time=REST_START_TIME, end_time=REST_END_TIME, epoch_len=REST_EPOCH_LEN,
):
    """Include the epoch origin so zero-based masks cannot be confused with these."""
    return f"start{start_time:g}end{end_time:g}epo{epoch_len:g}s"


def stier_selection_filename(
    subject, start_time=REST_START_TIME, end_time=REST_END_TIME,
    epoch_len=REST_EPOCH_LEN,
):
    description = stier_selection_description(start_time, end_time, epoch_len)
    subject = subject.removeprefix("sub-")
    return f"sub-{subject}_task-rest_proc-sss_desc-{description}_badepochs.npy"
