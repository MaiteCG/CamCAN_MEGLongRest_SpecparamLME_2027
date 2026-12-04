# meglong_covariates_createtsv.py
'''
Filename: meglong_covariates_createtsv.py

Description: Saves covariates to data/common/meglong_covariates.tsv.
Use --output-file to generate a separate file for validation.

Author: Maité Crespo García
Affiliation: MRC Cognition and Brain Sciences Unit, Cambridge, UK
Date: 18-Dec-2025
Version: 1.0
'''

# Imports
import argparse
import os
from pathlib import Path

import pandas as pd

REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
COMMON_DATA = REPOSITORY_ROOT / "data/common"
INTERMEDIATE_DIR = REPOSITORY_ROOT / "data/derivatives/covariates"
DEMOGRAPHICS_FILE = REPOSITORY_ROOT / "data/analysis_ready/demographics.tsv"
# Original external TIV input root; --tiv-file overrides the volume-table path.
SANDBOX_DATA = (
    Path(r"\\cbsu\data\Group\Camcan\sandbox\mc06\data")
    if os.name == "nt" else Path("/imaging/camcan/sandbox/mc06/data")
)

# --- Main global variables ---
pipver = 'stier'
task = 'rest' # 'emptyroom'
megtypes = ['mag','grad']

covariate = 'tiv'  # 'sex', 'headpos', 'headmov', or 'tiv'

overwrite = False

# ---- File with subjects and arms ----
subjlistfile = COMMON_DATA / f'meglong_{task}_subjects.tsv'

# ---- Define the file with the covariates ----
covariates_file = COMMON_DATA / 'meglong_covariates.tsv'

# --- Functions ---
# Main code
def main(covariate=covariate, covariates_file=covariates_file,
         intermediate_dir=INTERMEDIATE_DIR, headpos_file=None, headmov_file=None,
         tiv_file=None):
    """Add one covariate, retaining existing rows and already populated columns."""
    covariates_file = Path(covariates_file)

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
    covariate_columns = (
        ['headposx', 'headposy', 'headposz'] if covariate == 'headpos'
        else [covariate]
    )
    if all(column in df_cov.columns for column in covariate_columns) and not overwrite:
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
    covariates_file.parent.mkdir(parents=True, exist_ok=True)
    match covariate:
        case 'sex':
            demographics = pd.read_csv(DEMOGRAPHICS_FILE, sep='\t')
            sex_by_subject = demographics.set_index('subject', verify_integrity=True)['sex']
            # Retain the M/F coding of the existing covariates table.
            sex_by_subject = sex_by_subject.replace({'Male': 'M', 'Female': 'F'})
            df_cov['sex'] = df_cov['subject'].map(sex_by_subject)

            df_cov.to_csv(covariates_file, sep='\t', index=False)

        case 'headpos':
            loadfile = (Path(headpos_file) if headpos_file is not None else
                        Path(intermediate_dir) / f'headpos_{task}_longit.tsv')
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
            loaddir = (Path(headmov_file) if headmov_file is not None else
                       Path(intermediate_dir) / f'meglong_{task}_headmov.tsv')
            headmovdf = pd.read_csv(loaddir, sep='\t')
            headmovdf.rename(columns={'Subject': 'subject', 'Phase': 'phase', 'STD_EuclidDist_Headposmm': 'headmov'}, inplace=True)
            df_cov = df_cov.merge(headmovdf[['subject', 'phase', 'headmov']], on=['subject', 'phase'], how='left')
            df_cov.to_csv(covariates_file, sep='\t', index=False)

        case 'tiv':
            # file copied from source: \\cbsu\data\group\camcan\ccrescan\BIDS\data\derivatives\freesurf_long\aseg_vol_table.tsv
            # read eTIV from this subject here:
            #\\cbsu\data\group\camcan\cc700\mri\mindboggle\release001\freesurfer_subjects\CC410091\stats\aseg.stats 
            # read eTIV from this other subject here:
            #\\cbsu\data\Group\Camcan\ccrescan\BIDS\data\derivatives\freesurf_long\sub-CC220518_ses-P2\stats\aseg.stats
            
            tivfile = (Path(tiv_file) if tiv_file is not None else
                       SANDBOX_DATA / 'aseg_vol_table_23-02-2026.tsv')
            tivdf = pd.read_csv(tivfile, sep='\t')
            tivdf.rename(columns={'Measure:volume': 'subject_phase', 'EstimatedTotalIntraCranialVol': 'tiv'}, inplace=True)

            tivdf['subject'] = tivdf['subject_phase'].str.extract("(CC.{6})")
            tivdf['phase'] = tivdf['subject_phase'].str.extract("(P.{1})")
            tivdf['phase'] = tivdf['phase'].str.lower()

            df_cov = df_cov.merge(tivdf[['subject', 'phase', 'tiv']], on=['subject', 'phase'], how='left')
            # Use the same participant's P2 TIV when their P5 estimate is missing.
            p2_tiv = df_cov.loc[df_cov['phase'] == 'p2'].set_index(
                'subject', verify_integrity=True
            )['tiv']
            missing_p5 = (df_cov['phase'] == 'p5') & df_cov['tiv'].isna()
            df_cov.loc[missing_p5, 'tiv'] = (
                df_cov.loc[missing_p5, 'subject'].map(p2_tiv)
            )
            df_cov.to_csv(covariates_file, sep='\t', index=False)

        case _:
            raise ValueError(f'Covariate {covariate} not recognized. Stopping here.')



     
     
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-file", type=Path, default=covariates_file,
        help="Output TSV (default: data/common/meglong_covariates.tsv).",
    )
    parser.add_argument(
        "--covariates", nargs="+", choices=['sex', 'headpos', 'headmov', 'tiv'],
        default=['sex', 'headpos', 'headmov', 'tiv'],
        help="Covariates to add; existing columns are retained (default: all four).",
    )
    parser.add_argument("--intermediate-dir", type=Path, default=INTERMEDIATE_DIR,
                        help="Directory containing generated head-position/movement TSVs.")
    parser.add_argument("--headpos-file", type=Path, default=None)
    parser.add_argument("--headmov-file", type=Path, default=None)
    parser.add_argument("--tiv-file", type=Path, default=None)
    args = parser.parse_args()
    for selected_covariate in args.covariates:
        main(selected_covariate, args.output_file, args.intermediate_dir,
             args.headpos_file, args.headmov_file, args.tiv_file)
