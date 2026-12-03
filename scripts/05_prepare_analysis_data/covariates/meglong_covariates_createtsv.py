# meglong_covariates_createtsv.py
'''
Filename: meglong_covariates_createtsv.py

Description: Saves the covariates in a tsv file inside /sandbox/mc06/data/.      

Author: Maité Crespo García
Affiliation: MRC Cognition and Brain Sciences Unit, Cambridge, UK
Date: 18-Dec-2025
Version: 1.0
'''

# Imports
from IPython.display import display, Markdown
import numpy as np
import os
import pandas as pd
pd.options.mode.chained_assignment = None  # default='warn'
import warnings # pymer4 needs to be updated to python3.1, so suppress warning to do with dataframe
warnings.filterwarnings("ignore", category=FutureWarning, message=".*DataFrame.applymap.*")
import sys

if os.name == 'nt':
    cfgdir = r"U:\Documents\CamCAN\code\maipy"
else:
    cfgdir = "/imaging/camcan/sandbox/mc06/code/maipy"

sys.path.insert(1, cfgdir)
import mcgdirs as dirs

# --- Main global variables ---
pipver = 'stier'
task = 'rest' # 'emptyroom'
megtypes = ['mag','grad']

covariate = 'tiv' #'headmov' #'headpos' # 'sex' #'heartrate' #'headmov', 

overwrite = False

# ---- File with subjects and arms ----
subjlistfile = os.path.join(dirs.mysandboxdatadir,f'meglong_{task}_subjects.tsv')

# ---- Define the file with the covariates ----
covariates_file = os.path.join(dirs.mysandboxdatadir, 'meglong_covariates.tsv')

# --- Functions ---
# Main code
def main():

    if os.path.exists(covariates_file):
        # Read the file if it exists
        df_cov = pd.read_csv(covariates_file, sep='\t')

    else:
        # Create empty dataframe, if the file does not exist
        df_cov = pd.DataFrame(columns=['subject', 'phase']) # empty dataframe
        # ---- Load subjects list file ----
        # Read file with subjects and arms
        subjectsdf = pd.read_csv(subjlistfile, sep='\t').set_index('subject')
        subjects = subjectsdf.index.tolist()

        for id in subjects:
            for phase in ['p2', 'p5']:
                df_cov = pd.concat([df_cov, pd.DataFrame({'subject':[id], 'phase':[phase]})], ignore_index=True)

    # Check if the covariate is already in the dataframe
    if covariate in df_cov.columns and not overwrite:
        print(f'Covariate {covariate} already exists in covariates file. No action taken.')
        return
    
    ################################################################################
    # ---- If covariate not in dataframe, add it ----
    ################################################################################

    # ---- Load subjects list file ----
    subjectsdf = pd.read_csv(subjlistfile, sep='\t').set_index('subject')
    subjects = subjectsdf.index.tolist()
    print(f'Covariate {covariate} not found in covariates file. It will be added...')
    
    ################################################################################
    # ---- Load covariate data depending on the covariate ----
    ################################################################################
    match covariate:
        case 'sex':
            participants_file = os.path.join(dirs.camcandir, 'ccrescan', 'BIDS', 'data', "participants.tsv")
            participants_file_2 = os.path.join(dirs.camcandir, 'ccrescan', 'mri', 'pipeline', 'release001', 'BIDSsep', "participants.tsv")
            df_pp = pd.read_csv(participants_file, sep='\t', encoding='latin-1')#, encoding='ISO-8859-1')
            df_pp_2 = pd.read_csv(participants_file_2, sep='\t', encoding='latin-1')#, encoding='ISO-8859-1')
            for subject in subjects:
                tmp = df_pp.loc[df_pp['participant_id']==f'sub-{subject}', 'sex'].values
                if not tmp.size == 0 and not isinstance(tmp[0], float):
                    df_cov.loc[df_cov['subject']==subject, 'sex'] = tmp[0].replace('\'', '') # remove any whitespace
                elif isinstance(tmp[0], float) or tmp.size == 0: # if the value is nan or the subject is not found in the first file, look in the second file
                    tmp2 = df_pp_2.loc[df_pp_2['participant_id']==f'sub-{subject}', 'sex'].values
                    if not tmp2.size == 0 and not isinstance(tmp2[0], float):
                        df_cov.loc[df_cov['subject']==subject, 'sex'] = tmp2[0].replace('\'', '') # remove any whitespace
                else:
                    print(f'Subject {subject}: no sex found.')

            df_cov.to_csv(covariates_file, sep='\t', index=False)

        case 'headpos':
            bids_project_folder = 'BIDS_long_p5_rest_arm1'
            headpos_deriv_folder = f'mne-bids-pipeline_stier_filt0.1-145Hz_fs300Hz_trans_z44mm'
            headpos_deriv_root = os.path.join(dirs.mysandboxdatadir, bids_project_folder,
                        'derivatives', headpos_deriv_folder)
            loaddir = os.path.join(headpos_deriv_root, 'datachecks', 'headpos')
            loadfile = os.path.join(loaddir, f'headpos_{task}_longit_trans_z44mm.tsv')
            # Load head position deviation data
            headposdf = pd.read_csv(loadfile, sep='\t')
            space = 'Device'
            coords = ('x', 'y', 'z')
            for i, coord in enumerate(coords):
                coord_col = f'Origin_{space}_Coord_{coord}'
                for subject in subjects:
                    for phase in ['p2', 'p5']:
                        tmp = headposdf.loc[(headposdf['subject']==subject) & (headposdf['phase']==phase), coord_col].values
                        if not tmp.size == 0:
                            df_cov.loc[(df_cov['subject']==subject) & (df_cov['phase']==phase), 'headpos' + coord] = tmp[0]

            df_cov.to_csv(covariates_file, sep='\t', index=False)
    
        case 'headmov':
            loaddir = os.path.join(dirs.mysandboxdatadir, f'meglong_{task}_headmov.tsv')
            headmovdf = pd.read_csv(loaddir, sep='\t')
            headmovdf.rename(columns={'Subject': 'subject', 'Phase': 'phase', 'STD_EuclidDist_Headposmm': 'headmov'}, inplace=True)
            df_cov = df_cov.merge(headmovdf[['subject', 'phase', 'headmov']], on=['subject', 'phase'], how='left')
            df_cov.to_csv(covariates_file, sep='\t', index=False)

        case 'heartrate':
            loaddir = os.path.join(dirs.mysandboxdatadir, 'MEGlong_ECG_af0_sqilqt0_3_mdt0_5_rt0_7')
            heartratedf = pd.read_csv(os.path.join(loaddir, f'meanHR_allsubjects.csv'), sep=',')
            heartratedf.rename(columns={'Subject': 'subject', 'Phase': 'phase', 'HR_bpm_avg300sWindows': 'heartrate'}, inplace=True)
            df_cov = df_cov.merge(heartratedf[['subject', 'phase', 'heartrate']], on=['subject', 'phase'], how='left')
            df_cov['heartrate'].replace(0, np.nan, inplace=True)  # replace 0 values with nan
            df_cov.to_csv(covariates_file, sep='\t', index=False)

        case 'tiv':
            # file copied from source: \\cbsu\data\group\camcan\ccrescan\BIDS\data\derivatives\freesurf_long\aseg_vol_table.tsv
            # read eTIV from this subject here:
            #\\cbsu\data\group\camcan\cc700\mri\mindboggle\release001\freesurfer_subjects\CC410091\stats\aseg.stats 
            # read eTIV from this other subject here:
            #\\cbsu\data\Group\Camcan\ccrescan\BIDS\data\derivatives\freesurf_long\sub-CC220518_ses-P2\stats\aseg.stats
            
            tivfile = os.path.join(dirs.mysandboxdatadir, 'aseg_vol_table_23-02-2026.tsv')
            tivdf = pd.read_csv(tivfile, sep='\t')
            tivdf.rename(columns={'Measure:volume': 'subject_phase', 'EstimatedTotalIntraCranialVol': 'tiv'}, inplace=True)

            tivdf['subject'] = tivdf['subject_phase'].str.extract("(CC.{6})")
            tivdf['phase'] = tivdf['subject_phase'].str.extract("(P.{1})")
            tivdf['phase'] = tivdf['phase'].str.lower()

            df_cov = df_cov.merge(tivdf[['subject', 'phase', 'tiv']], on=['subject', 'phase'], how='left')
            df_cov.to_csv(covariates_file, sep='\t', index=False)

        case _:
            raise ValueError(f'Covariate {covariate} not recognized. Stopping here.')



     
     
if __name__ == "__main__":
    main()