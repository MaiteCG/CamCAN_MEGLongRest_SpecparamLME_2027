"""
Script to obtain demographic information from the Cam-CAN MEG longitudinal REST dataset. The script extracts the age, sex, handedness, and years of education from the participants TSV file from the BIDS repository. It may be extended to include other demographic information. The merged participant-level data are saved to table01_R1_source_data.tsv in DATA_DIR and reused when that file exists. Summary demographics are saved as a separate TSV table. This was done to answer Comment 12 of Reviewer 2 in the first revision of the manuscript in "Imaging Neuroscience".

"""

import pandas as pd
from pathlib import Path
import sys

CODE_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CODE_DIR))
from maipy import mcgdirs as dirs

DATA_DIR = Path(dirs.mysandboxdatadir)
BIDS_DIR = Path(dirs.camcandir) / 'ccrescan' / 'BIDS' / 'data'

def main():
    source_data_file = Path('table01_R1_source_data.tsv')
    if source_data_file.exists():
        merged_df = pd.read_csv(source_data_file, sep='\t')
    else:
        # 1. Load the subjects list from the longitudinal REST dataset
        subjects_df = pd.read_csv(DATA_DIR / 'meglong_rest_subjects.tsv', sep='\t')

        # 2. Load the participants.tsv file from the BIDS repository
        participants_file = BIDS_DIR / 'participants.tsv'
        participants_df = pd.read_csv(participants_file, sep='\t')

        # 3. Extract the relevant demographic information (age at each phase, sex, handedness, years of education)
        demographics_df = participants_df[['participant_id', 'p2_meg_age', 'p5_meg_age', 'sex', 'handedness', 'years_education']].copy()
        del participants_df
        
        # 4. Rename the columns for clarity
        demographics_df.rename(columns={
            'participant_id': 'subject',
            'p2_meg_age': 'age_p2',
            'p5_meg_age': 'age_p5',
            'years_education': 'years_of_education'
        }, inplace=True)

        # 5. Re-encode the values of the demographic variables for clarity
        demographics_df['subject'] = demographics_df['subject'].str.replace('sub-', '')
        demographics_df['sex'] = demographics_df['sex'].apply(lambda x: 'Male' if 'M' in x else ('Female' if 'F' in x else 'Other'))
        demographics_df['handedness'] = demographics_df['handedness'].apply(lambda x: 'Right' if 100 >= x > 40 else ('Left' if -100 <= x < -40 else 'Ambi/Mixed'))
        
        # 6. Merge the demographics information with the subjects list to ensure we only keep subjects in the longitudinal REST dataset
        merged_df = pd.merge(subjects_df, demographics_df, on='subject', how='left')
        merged_df.to_csv(source_data_file, sep='\t', index=False)

    # Summarise the demographic information and save it as a TSV file
    demographics_file = 'table01_R1_sample_demographics.tsv'

    table_df = pd.DataFrame(columns=['Demographic_Variable', 'Phase_2', 'Phase_5'])
    
    table_df['Demographic_Variable'] = ['Total Sample Size (N)', 'Age (range [mean +/- SD])', 'Sex (Male/Female/Other)', 'Age and Sex Distribution', '20-40 yrs (n/Female)', '40-60 yrs (n/Female)', '60-80 yrs (n/Female)', '80-100 yrs (n [Female])', 'Handedness (Right/Left/Ambi or Mixed)', 'Years of Education (mean +/- SD)']

    age_distribution_p2 = pd.cut(merged_df['age_p2'], bins=[20, 40, 60, 80, 100], right=False).value_counts().sort_index()

    age_distribution_p5 = pd.cut(merged_df['age_p5'], bins=[20, 40, 60, 80, 100], right=False).value_counts().sort_index()

    table_df['Phase_2'] = [
        merged_df['subject'].nunique(),
        f"{merged_df['age_p2'].min().astype(int)} - {merged_df['age_p2'].max().astype(int)} ({merged_df['age_p2'].mean():.1f} +/- {merged_df['age_p2'].std():.1f})",
        f"{(merged_df['sex'] == 'Male').sum()}/{(merged_df['sex'] == 'Female').sum()}/{(merged_df['sex'] == 'Other').sum()}",
        "",
        f"{(merged_df['age_p2'][(merged_df['age_p2'] >= 20) & (merged_df['age_p2'] < 40)]).count()} ({(merged_df['sex'][(merged_df['age_p2'] >= 20) & (merged_df['age_p2'] < 40)] == 'Female').sum()})",
        f"{(merged_df['age_p2'][(merged_df['age_p2'] >= 40) & (merged_df['age_p2'] < 60)]).count()} ({(merged_df['sex'][(merged_df['age_p2'] >= 40) & (merged_df['age_p2'] < 60)] == 'Female').sum()})",
        f"{(merged_df['age_p2'][(merged_df['age_p2'] >= 60) & (merged_df['age_p2'] < 80)]).count()} ({(merged_df['sex'][(merged_df['age_p2'] >= 60) & (merged_df['age_p2'] < 80)] == 'Female').sum()})",
        f"{(merged_df['age_p2'][(merged_df['age_p2'] >= 80) & (merged_df['age_p2'] < 100)]).count()} ({(merged_df['sex'][(merged_df['age_p2'] >= 80) & (merged_df['age_p2'] < 100)] == 'Female').sum()})",
        f"{(merged_df['handedness'] == 'Right').sum()}/{(merged_df['handedness'] == 'Left').sum()}/{(merged_df['handedness'] == 'Ambi/Mixed').sum()}",
        f"{merged_df['years_of_education'].mean():.1f} +/- {merged_df['years_of_education'].std():.1f}",
    ]

    table_df['Phase_5'] = [
        merged_df['subject'].nunique(),
        f"{merged_df['age_p5'].min().astype(int)} - {merged_df['age_p5'].max().astype(int)} ({merged_df['age_p5'].mean():.1f} +/- {merged_df['age_p5'].std():.1f})",
        f"{(merged_df['sex'] == 'Male').sum()}/{(merged_df['sex'] == 'Female').sum()}/{(merged_df['sex'] == 'Other').sum()}",
        "",
        f"{(merged_df['age_p5'][(merged_df['age_p5'] >= 20) & (merged_df['age_p5'] < 40)]).count()} ({(merged_df['sex'][(merged_df['age_p5'] >= 20) & (merged_df['age_p5'] < 40)] == 'Female').sum()})",
        f"{(merged_df['age_p5'][(merged_df['age_p5'] >= 40) & (merged_df['age_p5'] < 60)]).count()} ({(merged_df['sex'][(merged_df['age_p5'] >= 40) & (merged_df['age_p5'] < 60)] == 'Female').sum()})",
        f"{(merged_df['age_p5'][(merged_df['age_p5'] >= 60) & (merged_df['age_p5'] < 80)]).count()} ({(merged_df['sex'][(merged_df['age_p5'] >= 60) & (merged_df['age_p5'] < 80)] == 'Female').sum()})",
        f"{(merged_df['age_p5'][(merged_df['age_p5'] >= 80) & (merged_df['age_p5'] < 100)]).count()} ({(merged_df['sex'][(merged_df['age_p5'] >= 80) & (merged_df['age_p5'] < 100)] == 'Female').sum()})",
        f"{(merged_df['handedness'] == 'Right').sum()}/{(merged_df['handedness'] == 'Left').sum()}/{(merged_df['handedness'] == 'Ambi/Mixed').sum()}",
        f"{merged_df['years_of_education'].mean():.1f} +/- {merged_df['years_of_education'].std():.1f}",
    ]

    table_df.to_csv(demographics_file, sep='\t', index=False)




if __name__ == "__main__":
    main()


