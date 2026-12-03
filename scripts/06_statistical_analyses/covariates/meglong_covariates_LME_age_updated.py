"""Test age effects on head position, head movement, and TIV.

Extracted from section 4 of meglong_covariates_correlations.ipynb.
Fit head position and movement ~ A0*dA + (1|subject), using demeaned
baseline age (A0) and age change since phase 2 (dA). Fit time-invariant
TIV ~ A0 by OLS with one observation per participant. As in the original
script, these models do not include sex.

Benjamini-Hochberg FDR, Bonferroni and Holm corrections are applied
separately for each effect: five tests for A0, four each for dA and A0:dA.
The three effects are separate comparison families. Raw model coefficient tables and a combined summary
with uncorrected and corrected p-values are saved in the output directory.

Run with the configured CamCAN data directory, or specify paths explicitly:
    python meglong_covariates_LME_age.py --data-dir /path/to/data
"""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


COVARIATES = ('headposx', 'headposy', 'headposz', 'headmov', 'tiv')
EFFECTS = ('A0', 'dA', 'A0:dA')
CORRECTIONS = {'FDR': 'fdr_bh', 'Bonferroni': 'bonferroni', 'Holm': 'holm'}
FAMILY_SIZES = {'A0': 5, 'dA': 4, 'A0:dA': 4}
ALPHA = 0.05


def load_data(data_dir):
    """Join covariates to phase-specific ages and derive baseline/change age."""
    cov = pd.read_csv(data_dir / 'meglong_covariates.tsv', sep='\t')
    required = {'subject', 'phase', *COVARIATES}
    missing = required.difference(cov.columns)
    if missing:
        raise ValueError(f'Missing covariate columns: {sorted(missing)}')
    cov = cov.loc[cov['phase'].isin(['p2', 'p5'])].copy()
    if cov.duplicated(['subject', 'phase']).any():
        raise ValueError('Covariate file has duplicate subject/phase rows.')

    ages = pd.read_csv(data_dir / 'meglong_rest_age.tsv', sep='\t')
    ages = ages.rename(columns={'ccid': 'subject'})
    ages = ages[['subject', 'p2_meg_age', 'p5_meg_age']]
    long_ages = ages.melt(
        id_vars='subject', value_vars=['p2_meg_age', 'p5_meg_age'],
        var_name='phase', value_name='age',
    )
    long_ages['phase'] = long_ages['phase'].map(
        {'p2_meg_age': 'p2', 'p5_meg_age': 'p5'}
    )
    long_ages = long_ages.merge(
        ages[['subject', 'p2_meg_age']].rename(columns={'p2_meg_age': 'A0'}),
        on='subject', validate='many_to_one',
    )
    long_ages['dA'] = long_ages['age'] - long_ages['A0']
    return cov.merge(
        long_ages[['subject', 'phase', 'A0', 'dA']],
        on=['subject', 'phase'], how='left', validate='one_to_one',
    )


def fit_tiv(data, output_dir):
    """Fit participant-level OLS, checking that TIV is time invariant."""
    df = data[['subject', 'A0', 'tiv']].copy()
    df = df.replace([np.inf, -np.inf], np.nan).dropna()
    # Check before deduplicating so inconsistent TIV values are not hidden.
    for col in ('A0', 'tiv'):
        inconsistent = df.groupby('subject')[col].nunique().gt(1)
        if inconsistent.any():
            raise ValueError(f'{col} differs across sessions for subjects: '
                             f'{inconsistent[inconsistent].index.tolist()}')
    df = df.drop_duplicates(subset='subject').copy()
    if len(df) < 3 or df['A0'].nunique() < 2:
        raise ValueError('Insufficient independent TIV observations or age variation.')
    df['A0'] -= df['A0'].mean()
    print(f'Fitting tiv (OLS): {len(df)} observations, {len(df)} subjects')
    model = smf.ols('tiv ~ A0', data=df).fit()
    results = pd.DataFrame({
        'Estimate': model.params,
        'SE': model.bse,
        'DF': model.df_resid,
        'T-stat': model.tvalues,
        'P-val': model.pvalues,
    })
    results.to_csv(output_dir / 'tiv_ols_results.tsv', sep='\t')
    return {
        'Covariate': 'tiv', 'Effect': 'A0', 'Model': 'OLS',
        'Estimate': results.loc['A0', 'Estimate'],
        'SE': results.loc['A0', 'SE'], 'DF': results.loc['A0', 'DF'],
        'T-stat': results.loc['A0', 'T-stat'],
        'p-val': results.loc['A0', 'P-val'],
        'N_observations': len(df), 'N_subjects': len(df),
    }


def correct_pvalues(summary):
    """Correct each effect family independently with all three methods."""
    summary = summary.copy()
    if not np.isfinite(summary['p-val']).all() or not summary['p-val'].between(0, 1).all():
        raise ValueError('A model returned invalid p-values; inspect its fit.')
    summary['N_tests'] = summary['Effect'].map(FAMILY_SIZES)
    for label in CORRECTIONS:
        summary[f'p-val_{label}'] = np.nan
        summary[f'Significant_{label}'] = False
    for effect, expected in FAMILY_SIZES.items():
        mask = summary['Effect'].eq(effect)
        expected_vars = set(COVARIATES if effect == 'A0' else COVARIATES[:-1])
        if mask.sum() != expected or set(summary.loc[mask, 'Covariate']) != expected_vars:
            raise ValueError(f'Unexpected comparison family for {effect}.')
        for label, method in CORRECTIONS.items():
            reject, corrected, _, _ = multipletests(
                summary.loc[mask, 'p-val'], alpha=ALPHA, method=method,
            )
            summary.loc[mask, f'p-val_{label}'] = corrected
            summary.loc[mask, f'Significant_{label}'] = reject
    summary['Correction'] = summary['N_tests'].map(
        lambda n: f'BH-FDR, Bonferroni and Holm across {n} covariates per effect'
    )
    return summary


def run_models(data, output_dir):
    """Fit four LMEs and one participant-level OLS; correct per effect."""
    from pymer4.models import Lmer

    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for var in COVARIATES[:-1]:
        df = data[['subject', 'A0', 'dA', var]].copy()
        df = df.replace([np.inf, -np.inf], np.nan).dropna()
        if df.empty:
            raise ValueError(f'No complete observations for {var}.')
        for age_var in ('A0', 'dA'):
            df[age_var] -= df[age_var].mean()

        print(f'Fitting {var}: {len(df)} observations, '
              f'{df["subject"].nunique()} subjects')
        model = Lmer(f'{var} ~ A0 + dA + A0*dA + (1|subject)', data=df)
        model.fit(verbose=False, summarize=False)
        results = model.coefs
        results.to_csv(output_dir / f'{var}_lme_results.tsv', sep='\t')
        for effect in EFFECTS:
            rows.append({
                'Covariate': var,
                'Effect': effect,
                'Model': 'LME',
                'Estimate': results.loc[effect, 'Estimate'],
                'SE': results.loc[effect, 'SE'],
                'DF': results.loc[effect, 'DF'],
                'T-stat': results.loc[effect, 'T-stat'],
                'p-val': results.loc[effect, 'P-val'],
                'N_observations': len(df),
                'N_subjects': df['subject'].nunique(),
            })

    rows.append(fit_tiv(data, output_dir))
    summary = correct_pvalues(pd.DataFrame(rows))
    summary_file = output_dir / 'meglong_covariates_LME_age_results.tsv'
    summary.to_csv(summary_file, sep='\t', index=False)
    print(summary.to_string(index=False))
    print(f'\nResults saved to {summary_file}')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path,
                        help='Directory containing covariate and age TSV files.')
    parser.add_argument('--output-dir', type=Path,
                        help='Output directory (default: data directory).')
    args = parser.parse_args()
    if args.data_dir is None:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'maipy'))
        import mcgdirs as dirs
        args.data_dir = Path(dirs.mysandboxdatadir)
    output_dir = args.output_dir if args.output_dir is not None else args.data_dir
    run_models(load_data(args.data_dir), output_dir)


if __name__ == '__main__':
    main()
