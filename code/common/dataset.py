import os.path as op
import pandas as pd
import numpy as np

def get_agefactors_df(datadir):
    """
    Generates a DataFrame containing subject, session, and age factors (A0 and deltaAge) for each subject and session.

    Returns:
        pd.DataFrame: DataFrame containing subject, session, and age factors.
    """
    # Load subjects and age info
    age_df = pd.read_csv(op.join(datadir, 'meglong_rest_age.tsv'), sep='\t')

    # Create DataFrame with A0 and deltaAge for each subject and session
    age_df.rename(columns={'ccid':'subject', 'p2_meg_age': 'A0'}, inplace=True)
    age_df['dA'] = age_df['p5_meg_age'] - age_df['A0']  # Compute deltaAge
    age_df.drop(columns=['p5_meg_age', 'p3_meg_age'], inplace=True)  # Drop the original age column
    age_df['session'] = 'p5'
    age_df_p2 = age_df.copy()
    age_df_p2['session'] = 'p2'
    age_df_p2['dA'] = 0  # Set deltaAge to 0 for p2 session
    agefactors_df = pd.concat([age_df_p2, age_df], ignore_index=True)

    return agefactors_df

def get_subjects(datadir, also_return_arm=False):
    """
    Generates a list of subjects and sessions based on the age factors DataFrame.

    Returns:
        tuple: A tuple containing a list of subjects and a list of sessions.
    """
    subjectsfile = op.join(datadir, 'meglong_rest_subjects.tsv')
    subjects_df = pd.read_csv(subjectsfile, sep='\t')
    subjects = subjects_df['subject'].tolist()

    if also_return_arm:
        arms = subjects_df['arm'].tolist()
        return subjects, arms

    return subjects

def get_source_subjects(datadir):
    """
    Generates a list of subjects included in source analyses.

    """
    subjects = get_subjects(datadir)
    exclude_subject="CC410091"
    return [subject for subject in subjects if subject != exclude_subject]

def get_age_groups(datadir, subjects=None):
    if subjects is None:
        subjects = get_subjects(datadir)

    agefactors_df = get_agefactors_df(datadir)
    agefactors_df = agefactors_df[agefactors_df.session == 'p2']  # Use only the p2 session for age grouping
    agefactors_df = agefactors_df.set_index('subject')
    agefactors_df.drop(columns=['dA'], inplace=True)  # Drop the session column as it's no longer needed

    age_groups = ['Young', 'Middle', 'Old']

    agedf = agefactors_df.loc[subjects].copy()

    # --- Define age groups based on age in phase 2
    age_bins = np.percentile(agedf['A0'], [0, 100/3, 2*100/3, 100])
    agedf['Age_group'] = pd.cut(agedf['A0'], bins=age_bins, labels=age_groups, include_lowest=True)

    groups_dict = {group: agedf[agedf['Age_group'] == group].index.tolist() for group in age_groups}

    return groups_dict
