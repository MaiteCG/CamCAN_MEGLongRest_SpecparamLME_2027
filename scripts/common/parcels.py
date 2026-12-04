"""Parcel names and ROI helpers shared by the repository source analyses."""

import mne
from mne import read_labels_from_annot
import nibabel as nib
import os.path as op
from pathlib import Path

def get_labels_names(freesurfer_dir):

    labels_names = []
    for hemi in ['lh', 'rh']:
        # Read the annotation file for the specified hemisphere (fsaverage)
        aparc_file = op.join(freesurfer_dir, 'fsaverage', 'label', f'{hemi}.aparc_sub.annot')
        _, _, names = nib.freesurfer.read_annot(aparc_file)
        names2=[i.decode() for i in names] #convert from binary
        if 'corpuscallosum' in names2: names2.remove('corpuscallosum')
        if 'unknown' in names2: names2.remove('unknown')
        nameshemi = [f"{name}-{hemi}" for name in names2]
        labels_names.extend(nameshemi)

    return labels_names

def get_roi_parcels_names(band, roi, rois_dict=None, freesurfer_dir=None):
    """
    Get the names of parcels for a given band and ROI.

    Parameters:
    - band: str, frequency band (e.g., 'alpha', 'beta2', 'theta')
    - roi: str, region of interest (e.g., 'posterior', 'sensorimotor', 'mtl', 'midfrontal')
    - rois_dict: dict, optional, dictionary defining the ROIs and their corresponding regions
    - freesurfer_dir: str, optional, path to the FreeSurfer directory

    Returns:
    - parcels: list of str, names of the parcels
    """
    literature_rois = {
        "alpha": {
            "posterior": [
                "cuneus", "fusiform", "lateraloccipital", "lingual",
                "pericalcarine", "precuneus", "posteriorcingulate",
            ],
        },
        "beta2": {
            "sensorimotor": ["precentral", "postcentral", "paracentral"],
        },
        "theta": {
            "mtl": ["entorhinal", "parahippocampal", "fusiform", "temporalpole"],
            "midfrontal": [
                "rostralanteriorcingulate", "caudalanteriorcingulate",
                "superiorfrontal", "medialorbitofrontal",
            ],
        },
    }
    if rois_dict is None:
        rois_dict = literature_rois

    if freesurfer_dir is None:
        freesurfer_dir = op.join(Path.cwd().parent, 'derivatives', 'freesurf_long')

    all_parcels_names = get_labels_names(freesurfer_dir)
    roi_parcels = get_parcels_from_regions(rois_dict[band][roi], all_parcels_names)
    #parcels = [f"{band}_{roi}_parcel_{i+1}" for i in range(nparcel)]
    return roi_parcels

def get_parcels_from_regions(regions_list, all_parcels_names):
    
    parcels = [
        label for label in all_parcels_names
        if any(region in label for region in regions_list)
    ]

    return parcels

def get_subjects_labels(subject, session, freesurfer_dir):
    
    """
    This code is extracted from do_label_psds() from process_meg() function of ENIGMA pipeline. It reads the labels for a given subject and session from the FreeSurfer directory.

    These labels, in this order, are used to store spectra and rel_power parameters by the ENIGMA pipeline. 
    """

    subjects_dir = freesurfer_dir

    labels_lh=mne.read_labels_from_annot(f'sub-{subject}_ses-{session}',
                                             parc='aparc_sub',
                                            subjects_dir=subjects_dir,
                                            hemi='lh', verbose=False) 
    labels_rh=mne.read_labels_from_annot(f'sub-{subject}_ses-{session}',
                                            parc='aparc_sub',
                                            subjects_dir=subjects_dir,
                                            hemi='rh', verbose=False) 
    labels=labels_lh + labels_rh
    return labels
