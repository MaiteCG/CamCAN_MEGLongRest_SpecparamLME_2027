from subprocess import run
import os
from pathlib import Path
import sys
import pandas as pd

maipy_path = os.path.join(Path.cwd().parent.parent, 'maipy')
sys.path.append(maipy_path)

import mcgdirs as dirs

phases = ['P2', 'P5']

subjectsfile = os.path.join(dirs.mysandboxdatadir,'meglong_rest_subjects.tsv')
subjects_df = pd.read_csv(subjectsfile, sep='\t')
subjects = subjects_df['subject'].tolist()

#subjects = subjects[1:]

#subjects_dict = {'P2': subjects, 'P5': subjects}

#subjects_dict = {'P2': ['CC420392'], 'P5': []} 
subjects_dict = {'P2': [], 'P5': ['CC410091']} 
#subjects_dict = {'P2': [], 'P5': ['CC510433']} 

#destination_folder = os.path.join(dirs.mysandboxdatadir,'BIDS_test', 'derivatives', 'freesurf_long')

job_script = """#!/bin/tcsh
#SBATCH --job-name=mne_bids_pip
#SBATCH --nodes 1-1
#SBATCH --mem=0
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --time 2:0:00
#SBATCH --nodelist=node-k[01-16]
#SBATCH --output=/home/mc06/Documents/CamCAN/code/preprocessing/mnebidspip/jobs/slurm-%j.out

# load module with necessary libraries
module load mnelib
module load glx

# setup conda environment (change "my_mne1.2" to your own conda environment)
setenv MNE_CONDA_ENV /home/mc06/.conda/envs/maite_pymer4
conda activate $MNE_CONDA_ENV

# setup freesurfer
setenv FSVER '6.0.0'
setenv FREESURFER_HOME /imaging/local/software/freesurfer/${FSVER}/`arch`
source $FREESURFER_HOME/FreeSurferEnv.csh

# run the pipeline using xvfb-run with GLX extensions enabled
# please change config file path to your own
xvfb-run -a -s "-screen 0 1024x768x24 +extension GLX +render -noreset" \
mne_bids_pipeline --config=/home/mc06/Documents/CamCAN/code/preprocessing/mnebidspip/config_camcanmeg_rest.py --steps=step_name --subject=subject_id --session=session_name --no-cache"""

def submit_job(job_script, subject, phase, step_name):
    job_script = job_script.replace("subject_id", subject)
    job_script = job_script.replace("session_name", phase)
    job_script = job_script.replace("step_name", step_name)
    #job_script = job_script.replace(" --no-cache", "") # to not recompute previous files
          
    try:
        # Pass the script string to the stdin of the sbatch command
        result =run(
            ["sbatch"], 
            input=job_script, 
            capture_output=True, 
            text=True, 
            check=True
        )
        
        print(result.stdout.strip())

    except:
        print("Submission failed:")


def main():
    #for step in ["preprocessing/_06a1_fit_ica", "preprocessing/_06a2_find_ica_artifacts", "preprocessing/_07_make_epochs", "preprocessing/_08a_apply_ica", "source/_01_make_bem_surfaces", "source/_02_make_bem_solution", "source/_03_setup_source_space", "source/_04_make_forward"]:
    #for step in ['preprocessing']:
    for step in ['source/_04_make_forward']:
        print(f"Submitting jobs for step: {step}")
        for subject in subjects:
            for phase in phases:  # Start from the last phase
                if subject not in subjects_dict[phase]:
                    continue
                #submit_job(job_script, subject, phase, "preprocessing")
                submit_job(job_script, subject, phase, step)
            
if __name__ == "__main__":
    main()


