"""
rest_process.py

Adapt ENIGMA-MEG source/spectral processing to preprocessed rest MEG data.

Main processing sequence
------------------------
1. Load already-preprocessed continuous rest recording
2. Crop to actual rest interval
3. Create fixed-length epochs, apply STIER then z-score selection, and covariance
4. Apply ENIGMA-style LCMV beamformer
5. Create/read aparc_sub parcellation
6. Extract parcel spectra
7. Spectral parameterization
"""

import csv
import hashlib
import io
import json
from itertools import chain
from pathlib import Path
import sys
import pandas as pd

import mne
import numpy as np
from scipy.stats import zscore, trim_mean

from enigmeg.process_meg import process, _check_maxfilter
from enigmeg import mod_label_extract
SCRIPTS_DIR = Path(__file__).resolve().parents[3]
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from common.rest_epoch_config import REST_START_TIME, REST_END_TIME, REST_EPOCH_LEN


def extract_parcel_time_courses(
    epochs_file,
    lcmv_file,
    forward_file,
    *,
    fs_subject,
    subjects_dir,
    parc="aparc_sub",
    mode="pca_flip",
):
    """Extract parcel time courses from saved epochs and LCMV filters.

    This standalone step does not rerun preprocessing, epoch selection,
    covariance estimation, or beamformer construction. The forward solution
    must match the saved filters; it supplies the source space for parcel
    extraction. The requested parcellation must already exist.

    Parameters
    ----------
    epochs_file : path-like
        Saved, already-selected rest epochs.
    lcmv_file : path-like
        LCMV filters computed for these data.
    forward_file : path-like
        Forward solution used to construct the filters.
    fs_subject : str
        FreeSurfer directory name, e.g. ``sub-CC120049_ses-P2``.
    subjects_dir : path-like
        FreeSurfer subjects directory.
    parc : str
        Existing surface parcellation.
    mode : str
        MNE parcel aggregation method, normally ``pca_flip`` or ``mean_flip``.

    Returns
    -------
    result : dict
        ``data`` has shape (n_epochs, n_parcels, n_times). ``parcel_names``
        follows left- then right-hemisphere label order. ``times`` contains
        sample times within each epoch in seconds; ``sfreq`` is in Hz.
        ``events`` and ``selection`` preserve the retained epochs' events
        and original epoch indices. No additional temporal filtering or
        averaging across epochs is applied, and nothing is written to disk.
        The dictionary can be saved with ``np.savez_compressed``.
    """
    epochs = mne.read_epochs(str(epochs_file), preload=False)
    if len(epochs) == 0:
        raise ValueError("The saved epochs file contains no retained epochs.")

    filters = mne.beamformer.read_beamformer(str(lcmv_file))
    if filters["pick_ori"] == "vector":
        raise ValueError("This function expects scalar LCMV filters.")

    src = mne.read_forward_solution(str(forward_file))["src"]

    # Match the parcel order used by RestProcess.do_label_psds().
    labels = []
    for hemi in ("lh", "rh"):
        labels.extend(
            mne.read_labels_from_annot(
                subject=fs_subject,
                parc=parc,
                hemi=hemi,
                subjects_dir=str(subjects_dir),
            )
        )

    # Stream source estimates so all vertex time courses need not be retained.
    stcs = mne.beamformer.apply_lcmv_epochs(
        epochs, filters, return_generator=True,
    )
    parcel_generator = mne.extract_label_time_course(
        stcs,
        labels,
        src,
        mode=mode,
        allow_empty=False,
        return_generator=True,
    )
    data = np.stack(list(parcel_generator), axis=0)

    return {
        "data": data,
        "parcel_names": np.asarray([label.name for label in labels]),
        "times": epochs.times.copy(),
        "sfreq": float(epochs.info["sfreq"]),
        "events": epochs.events.copy(),
        "selection": epochs.selection.copy(),
    }


class RestProcess(process):
    """ENIGMA-MEG processing adapted to preprocessed rest MEG."""

    def __init__(
        self,
        subject,
        session,
        bids_root,
        preproc_file,
        subjects_dir,
        preproc_er_file,
        forward_file,
        good_epochs_file,
        deriv_root=None,
        run=None,
        task="rest",
        rest_start_time=REST_START_TIME,
        rest_end_time=REST_END_TIME,
        emptyroom_tagname='noise',
        emptyroom_run=None,
        epoch_len=REST_EPOCH_LEN,
        epoch_std_z_threshold=15.0,
        fmin=1.0,
        fmax=45.0,
        mains=50,
        n_jobs=1,
        **kwargs,
    ):
        """
        Parameters
        ----------
        subject : str
            Subject ID, with or without ``sub-`` prefix.

        bids_root : path-like
            BIDS root. This is still supplied because the ENIGMA parent
            class expects one.

        preproc_file : path-like
            Path to the already-preprocessed continuous rest MEG file.

        good_epochs_file : path-like
            STIER selection metadata, computed on the same crop and epoch grid.

        subjects_dir : path-like
            FreeSurfer SUBJECTS_DIR containing the reconstructed subject.

        deriv_root : path-like | None
            Derivatives root. ENIGMA writes outputs under
            ``deriv_root/ENIGMA_MEG``; defaults to ``bids_root/derivatives``.

        rest_start_time, rest_end_time : float
            Start and end of the rest interval in seconds, relative to the
            beginning of the preprocessed recording. The end is exclusive.

        epoch_len : float
            Fixed epoch length in seconds. ENIGMA default is 4 s.

        epoch_std_z_threshold : float
            Additional one-sided rejection threshold, applied after STIER.

        fmin, fmax : float
            Frequency range for spectral analyses.
        """

        # ------------------------------------------------------------------
        # Store rest-specific information before parent initialization
        # ------------------------------------------------------------------

        if not 0 <= rest_start_time < rest_end_time:
            raise ValueError("Rest crop times must satisfy 0 <= start < end.")
        self.rest_start_time = rest_start_time
        self.rest_end_time = rest_end_time
        self.good_epochs_file = Path(good_epochs_file)
        if not np.isfinite(epoch_std_z_threshold) or epoch_std_z_threshold <= 0:
            raise ValueError("epoch_std_z_threshold must be finite and positive.")
        self.epoch_std_z_threshold = epoch_std_z_threshold

        self.task = task

        # ------------------------------------------------------------------
        # Initialise ENIGMA class
        #
        # Important:
        # - task is called "rest_tagname" by ENIGMA, but setting it to
        #   "rest" makes many generated BIDS paths task-rest.
        # - use the separately preprocessed empty-room recording.
        # - LCMV rather than DICS.
        # - check_paths=False because the ENIGMA class expects raw BIDS MEG,
        #   whereas our input is a preprocessed derivative.
        # ------------------------------------------------------------------

        super().__init__(
            subject=subject,
            bids_root=str(bids_root),
            deriv_root=str(deriv_root) if deriv_root is not None else None,
            subjects_dir=str(subjects_dir),
            rest_tagname=task,
            emptyroom_tagname=emptyroom_tagname,
            emptyroom_run=emptyroom_run,
            mains=mains,
            session=session,
            run=run,
            check_paths=False,
            do_dics=False,
            **kwargs,
        )

        # ------------------------------------------------------------------
        # Override ENIGMA analysis defaults where necessary
        # ------------------------------------------------------------------

        self.proc_vars["epoch_len"] = epoch_len
        self.proc_vars["fmin"] = fmin
        self.proc_vars["fmax"] = fmax

        self._n_jobs = n_jobs

        # The parent builds output paths using bids_root and deriv_root.
        # Only replace input paths with the preprocessed recordings/forward.
        self._configure_rest_paths(
            preproc_file=preproc_file,
            preproc_er_file=preproc_er_file,
            forward_file=forward_file,
        )

    # ======================================================================
    # PATHS
    # ======================================================================

    def _configure_rest_paths(
        self, preproc_file, preproc_er_file, forward_file
    ):
        """Define rest-specific input/output paths."""

        # --------------------------------------------------------------
        # INPUT
        # --------------------------------------------------------------

        self.fnames.raw_rest = str(Path(preproc_file))
        self.fnames.raw_eroom = str(Path(preproc_er_file))
        self.fnames.rest_fwd = str(Path(forward_file))

        self.fnames.lcmv = str(
            self.rest_derivpath.copy()
            .update(suffix="lcmv", extension=".h5")
            .fpath
        )

                

    # ======================================================================
    # LOAD PREPROCESSED REST DATA
    # ======================================================================

    def load_rest_data(self):
        """
        Load already-preprocessed continuous rest MEG.

        Keep the ENIGMA attribute name ``raw_rest`` intentionally because
        inherited ENIGMA methods expect it.
        """

        self.raw_rest = mne.io.read_raw_fif(
            self.fnames.raw_rest,
            preload=True,
        )

        self.raw_rest.pick_types(
            meg=True,
            eeg=False,
            stim=True,
            exclude=[],
        )

        # ENIGMA beamforming contains vendor-specific decisions.
        self.vendor = mne.channels.channels._get_meg_system(
            self.raw_rest.info
        )

        self.raw_eroom = mne.io.read_raw_fif(
            self.fnames.raw_eroom,
            preload=True,
        ) 

        self.raw_eroom.pick_types(
            meg=True,
            eeg=False,
            stim=True,
            exclude=[],
        )

        #return self.raw_rest

    # ======================================================================
    # CROP TO REST
    # ======================================================================

    def crop_rest(self):
        """Crop [start, end), matching the sample convention of the STIER mask."""
        tmin = self.rest_start_time
        sfreq = self.raw_rest.info["sfreq"]
        end_sample = round(self.rest_end_time * sfreq)
        if self.raw_rest.n_times < end_sample:
            raise ValueError(f"Rest recording does not reach {self.rest_end_time} seconds.")
        tmax = (end_sample - 1) / sfreq

        print(f"Cropping rest data to interval: {tmin} s to {tmax} s")
        
        self.raw_rest.crop(tmin=tmin, tmax=tmax)

    def _load_stier_good_epochs(self, raw_inst):
        """Validate the saved epoch origin/length before using its original indices."""
        contents = self.good_epochs_file.read_bytes()
        selection = np.load(io.BytesIO(contents), allow_pickle=True).item()
        expected = {
            "crop_start": self.rest_start_time,
            "crop_duration": self.rest_end_time - self.rest_start_time,
            "epoch_duration": self.proc_vars["epoch_len"],
            "sfreq": raw_inst.info["sfreq"],
        }
        for key, value in expected.items():
            if key not in selection or not np.isclose(selection[key], value):
                raise ValueError(
                    f"STIER selection {key} does not match the source epoch grid "
                    f"(expected {value}, got {selection.get(key)}). "
                    "Regenerate the selection with bad_epochs_stier_4s.py."
                )
        if selection.get("trans") is not False:
            raise ValueError("Expected a STIER selection from TRANS = False data.")
        n_epochs = raw_inst.n_times // round(
            self.proc_vars["epoch_len"] * raw_inst.info["sfreq"]
        )
        if selection.get("n_epochs_total") != n_epochs:
            raise ValueError("STIER selection epoch count does not match the cropped recording.")
        good_epochs = np.asarray(selection["good_epochs"])
        if (good_epochs.ndim != 1 or good_epochs.dtype.kind not in "iu"
                or np.any(good_epochs >= n_epochs) or np.any(good_epochs < 0)
                or len(np.unique(good_epochs)) != len(good_epochs)):
            raise ValueError("STIER good_epochs must contain unique, valid integer epoch indices.")
        return good_epochs, hashlib.sha256(contents).hexdigest()

    # ======================================================================
    # 1. EPOCHING / COVARIANCE
    # ======================================================================

    def _proc_epochs(self, raw_inst=None, deriv_path=None):
        """
        Create fixed-length rest epochs and compute the data covariance.

        For rest data, intersect the original epoch IDs with the saved STIER
        selection, then compute standard-deviation z-scores on the survivors.
        Empty-room data receive only the standard-deviation rejection.
        """
        epochs_fname = deriv_path.copy().update(
            suffix="epo",
            extension=".fif",
        )
        cov_fname = deriv_path.copy().update(
            suffix="cov",
            extension=".fif",
        )

        print(f"Epochs will be saved to: {epochs_fname}")
        print(f"Covariance will be saved to: {cov_fname}")

        is_rest = raw_inst is self.raw_rest
        provenance = None
        provenance_file = epochs_fname.fpath.with_suffix(".selection.json")
        rejection_file = epochs_fname.fpath.with_suffix(".zscore_rejection.tsv")
        if is_rest:
            good_epochs, selection_hash = self._load_stier_good_epochs(raw_inst)
            raw_file = Path(self.fnames.raw_rest)
            raw_stat = raw_file.stat()
            provenance = {
                "algorithm": "stier-then-meg-std-zscore-v1",
                "selection_sha256": selection_hash,
                "preproc_file": str(raw_file),
                "preproc_mtime_ns": raw_stat.st_mtime_ns,
                "preproc_size": raw_stat.st_size,
                "crop_start": self.rest_start_time,
                "crop_end": self.rest_end_time,
                "epoch_len": self.proc_vars["epoch_len"],
                "epoch_std_z_threshold": self.epoch_std_z_threshold,
            }
        # A missing TSV requires one rebuild to calculate the rejection counts.
        # Also refresh empty-room outputs if their threshold/epoch length changes.
        rejection_current = False
        try:
            with rejection_file.open(newline="", encoding="utf-8") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            rejection_current = (
                float(row["zscore_threshold"]) == self.epoch_std_z_threshold
                and float(row["epoch_duration_s"]) == self.proc_vars["epoch_len"]
            )
        except (OSError, ValueError, KeyError, StopIteration):
            pass
        # Older rest outputs have no provenance and must be rebuilt once.
        # Changes to the mask, input, crop or threshold also invalidate them.
        if epochs_fname.fpath.exists() and cov_fname.fpath.exists() and rejection_current:
            if not is_rest:
                return
            try:
                if json.loads(provenance_file.read_text()) == provenance:
                    return
            except (OSError, ValueError):
                pass

        epochs = mne.make_fixed_length_epochs(
            raw_inst,
            duration=self.proc_vars["epoch_len"],
            preload=True,
        )

        print(f"Original number of epochs: {len(epochs)}")

        if is_rest:
            # selection contains original epoch IDs even if MNE has already
            # removed some epochs using annotations. Drop by CURRENT positions.
            epochs.drop(
                np.flatnonzero(~np.isin(epochs.selection, good_epochs)),
                reason="STIER",
            )
            print(f"Number of epochs after STIER selection: {len(epochs)}")
        if not len(epochs):
            raise ValueError("No epochs remain after annotation/STIER rejection.")

        n_epochs_before_zscore = len(epochs)
        # Optional: Retain the additional ENIGMA z-score rejection used by your
        # my_process_meg_todelete.py implementation.
        epoch_stds = np.std(epochs.get_data(picks="meg", copy=False), axis=2)
        z_scores = (zscore(epoch_stds, axis=0) if len(epochs) > 1
                    else np.zeros_like(epoch_stds))
        threshold = self.epoch_std_z_threshold
        if threshold >= np.sqrt(len(epochs) - 1):
            print(
                f"Note: z-score > {threshold:g} cannot reject an epoch with "
                f"only {len(epochs)} epochs; lower epoch_std_z_threshold if desired."
            )

        # An epoch can exceed the threshold in multiple channels, so retain
        # each affected epoch index only once.
        bad_epochs = np.unique(np.where(z_scores > threshold)[0])

        print(
            f"Dropping {len(bad_epochs)} epochs with "
            f"standard-deviation z-score > {threshold:g}"
        )

        epochs.drop(indices=bad_epochs)
        rejection_stats = {
            "subject": self.subject,
            "session": self.session,
            "recording_type": "rest" if is_rest else "emptyroom",
            "zscore_threshold": threshold,
            "epoch_duration_s": self.proc_vars["epoch_len"],
            "n_epochs_before_zscore": n_epochs_before_zscore,
            "n_epochs_removed_zscore": len(bad_epochs),
            "n_epochs_after_zscore": len(epochs),
        }
        with rejection_file.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=rejection_stats, delimiter="\t")
            writer.writeheader()
            writer.writerow(rejection_stats)
        print(f"Z-score rejection counts saved to: {rejection_file}")
        if not len(epochs):
            raise ValueError("No epochs remain after standard-deviation z-score rejection.")

        print(f"Final number of epochs: {len(epochs)}")
        print(
            "Total time in seconds: "
            f"{len(epochs) * self.proc_vars['epoch_len']}"
        )

        epochs.save(epochs_fname, overwrite=True)

        covariance = mne.compute_covariance(epochs)
        covariance.save(cov_fname, overwrite=True)
        if provenance is not None:
            provenance_file.write_text(json.dumps(provenance, indent=2) + "\n")


    def do_proc_epochs(self):
        """Epoch the cropped rest recording and the empty-room recording."""
        return super().do_proc_epochs()

    # ======================================================================
    # 2. BEAMFORMER
    # ======================================================================

    def do_beamformer(self):
        """
        Construct an LCMV beamformer using the rest data covariance and
        the empty-room noise covariance, then apply it to every rest epoch.
        """
        if self.raw_eroom is None:
            raise RuntimeError(
                "An empty-room recording must be loaded into "
                "`self.raw_eroom` before running the beamformer."
            )
        

        dat_cov = mne.read_cov(self.fnames.rest_cov)
        forward = mne.read_forward_solution(self.fnames.rest_fwd)
        epochs = mne.read_epochs(self.fnames.rest_epo)

        # Preserve ENIGMA's rank handling for Maxwell-filtered data.
        if _check_maxfilter(self.raw_rest):
            epoch_rank = mne.compute_rank(epochs, rank="info")
        else:
            epoch_rank = mne.compute_rank(epochs)

        print(self.fnames.raw_eroom)
        print(self.raw_eroom)
        noise_rank = mne.compute_rank(self.raw_eroom)

        noise_epochs = mne.read_epochs(
            self.fnames.eroom_epo,
            preload=False,
        )

        noise_rank_epo = mne.compute_rank(noise_epochs, rank="info")

        # The noise rank must not exceed the corresponding rest-data rank.
        # Include the combined "meg" key used by some MNE processing states,
        # matching the intended change in my_process_meg_todelete.py.
        for channel_type in ("meg", "mag", "grad"):
            if channel_type in epoch_rank and channel_type in noise_rank:
                if epoch_rank[channel_type] < noise_rank[channel_type]:
                    noise_rank[channel_type]=epoch_rank[channel_type]

                if noise_rank_epo[channel_type] < noise_rank[channel_type]:
                    noise_rank[channel_type] = noise_rank_epo[channel_type]

        noise_cov = mne.read_cov(self.fnames.eroom_cov)

        
        filters = mne.beamformer.make_lcmv(
            epochs.info,
            forward,
            dat_cov,
            reg=0.05,
            noise_cov=noise_cov,
            pick_ori="max-power",
            weight_norm="unit-noise-gain",
            rank=noise_rank,
        )

        filters.save(self.fnames.lcmv, overwrite=True)

        self.rest_fwd = forward
        self.stcs = mne.beamformer.apply_lcmv_epochs(
            epochs,
            filters,
            return_generator=True,
        )

    # ======================================================================
    # 3. APARC SUBDIVISION
    # ======================================================================

    def do_make_aparc_sub(self):
        """
        Create ENIGMA aparc_sub parcellation.

        Probably reusable unchanged.
        """

        return super().do_make_aparc_sub()

    # ======================================================================
    # 4. LABEL PSDs
    # ======================================================================

    # ======================================================================
    # 5. SPECTRAL PARAMETERIZATION
    # ======================================================================

    def do_spectral_parameterization(self):
        """
        Spectral parameterization of rest parcel spectra.

        This will probably require adaptation, so keep it explicitly
        separated from the ENIGMA parent implementation.
        """

        return super().do_spectral_parameterization()
    
    
    def do_label_psds(self):    # Function to extract the psd for each label. Takes a long time. 
        labels_lh=mne.read_labels_from_annot(f'sub-{self.subject}_ses-{self.session}',
                                             parc='aparc_sub',
                                            subjects_dir=self.subjects_dir,
                                            hemi='lh') 
        labels_rh=mne.read_labels_from_annot(f'sub-{self.subject}_ses-{self.session}',
                                             parc='aparc_sub',
                                             subjects_dir=self.subjects_dir,
                                             hemi='rh') 
        labels=labels_lh + labels_rh 
        self.labels = labels
        
        if self.do_dics:
            label_ts = mne.source_estimate.extract_label_time_course(self.psds, 
                                                                 labels, 
                                                                 self.rest_fwd['src'],
                                                                 mode='mean')
        else:
            # The multitaper extractor uses this FFT grid. Derive it from
            # the actual source epoch rather than assuming 177 bins at 1-45 Hz.
            remaining_stcs = iter(self.stcs)
            try:
                first_stc = next(remaining_stcs)
            except StopIteration:
                raise ValueError("No source epochs are available for parcel PSD extraction.") from None
            freqs = np.fft.rfftfreq(first_stc.data.shape[1], d=first_stc.tstep)
            self.freqs = freqs[
                (freqs >= self.proc_vars["fmin"]) & (freqs <= self.proc_vars["fmax"])
            ]
            # ENIGMA expects a generator (rather than an itertools.chain).
            # Replay the first epoch so inspecting it does not discard data.
            stcs_for_psds = (stc for stc in chain((first_stc,), remaining_stcs))
            label_ts = mod_label_extract.mod_extract_label_time_course(stcs_for_psds,
                                                         labels,
                                                         self.rest_fwd['src'],
                                                         mode='pca15_multitaper',
                                                         fmin=self.proc_vars['fmin'], 
                                                         fmax=self.proc_vars['fmax'])
                                                         
        #Convert list of numpy arrays to ndarray (Epoch/Label/Sample)
        self.label_ts = np.stack(label_ts)

    def save_parcels_psds(self):
        """Save parcel spectra to TSV without spectral parameterization.

        Rows follow self.labels (left hemisphere then right hemisphere).
        For LCMV, retain ENIGMA's 10% trimmed mean across epochs for every
        parcel/frequency. Values are not converted to relative power or logs.
        """
        freq_bins = np.asarray(self.freqs)
        if (freq_bins.ndim != 1 or not len(freq_bins)
                or not np.all(np.isfinite(freq_bins)) or np.any(np.diff(freq_bins) <= 0)):
            raise ValueError("PSD frequencies must be a finite, increasing one-dimensional array.")
        label_stack = np.asarray(self.label_ts)
        expected_shape = (len(self.labels), len(freq_bins))
        if self.do_dics:
            label_power = label_stack
        else:
            if (label_stack.ndim != 3 or not label_stack.shape[0]
                    or label_stack.shape[1:] != expected_shape):
                raise ValueError(
                    "LCMV parcel spectra must have shape "
                    f"(epochs, {expected_shape[0]} parcels, {expected_shape[1]} frequencies); "
                    f"got {label_stack.shape}."
                )
            label_power = trim_mean(label_stack, 0.1, axis=0)
        if label_power.shape != expected_shape:
            raise ValueError(f"Parcel PSD shape {label_power.shape} does not match {expected_shape}.")

        label_spectra_dframe = pd.DataFrame(label_power, columns=[str(freq) for freq in freq_bins])
        label_spectra_dframe.insert(0, "parcel", [label.name for label in self.labels])
        spectra_file = Path(self.fnames["spectra"]).with_suffix(".tsv")
        spectra_file.parent.mkdir(parents=True, exist_ok=True)
        label_spectra_dframe.to_csv(spectra_file, sep="\t", index=False)
        self.fnames["spectra"] = str(spectra_file)
        print(f"Parcel spectra saved to: {spectra_file}")
        

    # ======================================================================
    # COMPLETE REST PIPELINE
    # ======================================================================

    def run_rest_source_pipeline(self):
        """Run the adapted ENIGMA-based rest analysis."""

        self.load_rest_data()

        self.crop_rest()

        self.do_proc_epochs()

        # NOTE:
        # Forward solution was created with the mne-bids pipeline and will be 
        # provided through the rest-specific paths. So, we are deliberately not 
        # running proc_mri() here.

        self.do_beamformer()

        # self.do_make_aparc_sub()

        self.do_label_psds()

        self.save_parcels_psds()

        # self.extract_parcels_time_courses()

        # self.do_spectral_parameterization()
