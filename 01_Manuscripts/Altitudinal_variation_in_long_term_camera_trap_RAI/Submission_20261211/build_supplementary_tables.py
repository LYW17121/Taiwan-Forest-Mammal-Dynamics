"""Build manuscript supplementary tables S1-S5 from archived model outputs."""
import argparse
from pathlib import Path
import pandas as pd

SPECIES = ['Sambar', 'Muntjac', 'Serow', 'Macaque', 'WildBoar']
MAIN = 'main_m9_2016_2023'
REPEAT = [MAIN, 'repeat_ge4_2016_2023', 'repeat_ge5_2016_2023']
EFFORT = [MAIN, 'm6_matched_2016_2023', 'm6_extended_2016_2024', 'total_m9_2016_2023']
ALT = ['robust_speciesEffort_m9_meanMonthlyRAI_zone', 'robust_speciesEffort_m9_annualRAI_altQuintile']
MODELS = ['random_intercept', 'random_intercept_slope']

def select(df, key, levels, count, group=None, groups=None):
    x = df[df[key].isin(levels)].copy()
    keys = [key, 'species'] + ([group] if group else [])
    expected = pd.MultiIndex.from_product([levels, SPECIES] + ([groups] if group else []), names=keys)
    if len(x) != count or x.duplicated(keys).any() or set(x.set_index(keys).index) != set(expected):
        raise ValueError(f'Incomplete or duplicate records: {key}, {levels}')
    return x.set_index(keys).reindex(expected).reset_index()

def ci_text(df, beta, lo, hi):
    if df[[beta, lo, hi]].isna().any().any():
        raise ValueError('Missing slope or confidence interval')
    return [f'{b:.4f} [{l:.4f}, {h:.4f}]' for b,l,h in zip(df[beta], df[lo], df[hi])]

def run(validated, original, annual, random, out):
    validated, original, annual, random, out = map(Path, [validated, original, annual, random, out])
    out.mkdir(parents=True, exist_ok=True)
    def write(x, name):
        x.to_csv(out / (name + '.csv'), index=False)
    tests = pd.read_csv(validated/'03_interaction_tests_REPAIRED.csv')
    slopes = pd.read_csv(validated/'04_zone_slopes.csv')
    zones = ['E1','E2','E3','E4','E5']
    all_settings = REPEAT + EFFORT[1:]
    s1 = select(tests, 'setting', all_settings, 30)
    write(s1[['setting','species','stations','F_value','NumDF','DenDF','TypeIII_p']], 'S1_interaction_tests')
    for settings, name in [(REPEAT,'S2_repeated_stations'),(EFFORT,'S3_effort_and_coverage')]:
        x = select(slopes, 'setting', settings, len(settings)*25, 'Zone', zones)
        x['estimate_95CI'] = ci_text(x,'slope_beta','CI_low','CI_high')
        wide = x.pivot(index=['species','Zone'],columns='setting',values='estimate_95CI')
        wide = wide.reindex(pd.MultiIndex.from_product([SPECIES,zones],names=['species','Zone']))[settings]
        write(wide.reset_index(),name)
    t4 = select(pd.read_csv(original/'05_robustness_interaction_tests_v3.csv'), 'analysis_setting', ALT, 10)
    write(t4[['analysis_setting','species','n_CID','n_obs','F_value','df_num','df_den','p_value']], 'S4a_alternative_interactions')
    s4 = pd.read_csv(original/'06_robustness_zone_or_quintile_slopes_v3.csv')
    parts = [select(s4,'analysis_setting',[setting],25,'group',groups) for setting,groups in zip(ALT,[zones,['Q1','Q2','Q3','Q4','Q5']])]
    s4 = pd.concat(parts, ignore_index=True)
    write(s4[['analysis_setting','species','group','slope_log_RAI_per_year','slope_ci_low','slope_ci_high','slope_p_value']], 'S4b_alternative_slopes')
    q = pd.read_csv(annual/'QC_altitude_quintile_ranges_v3.csv')
    if len(q)!=5 or q.n_camera.sum()!=315 or set(q.alt_quintile)!=set(['Q1','Q2','Q3','Q4','Q5']):
        raise ValueError('Unexpected quintile definition')
    write(q,'S4c_quintile_definition')
    m = select(pd.read_csv(random/'random_slope_model_comparison.csv'), 'model', MODELS, 10)
    if not m.converged.astype(str).str.lower().eq('true').all():
        raise ValueError('Nonconverged MixedLM model')
    m['delta_AIC_vs_intercept'] = m.AIC - m.species.map(m[m.model==MODELS[0]].set_index('species').AIC)
    write(m, 'S5a_random_slope_models')
    s = select(pd.read_csv(random/'random_slope_zone_slopes.csv'),'model',MODELS,50,'zone',zones)
    s['estimate_95CI'] = ci_text(s,'beta_log_RAIPLUS1_per_year','ci_low','ci_high')
    wide = s.pivot(index=['species','zone'],columns='model',values='estimate_95CI')
    wide = wide.reindex(pd.MultiIndex.from_product([SPECIES,zones],names=['species','zone']))[MODELS]
    write(wide.reset_index(),'S5b_random_slope_estimates')

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ['validated','original','annual','random','out']:
        p.add_argument('--'+name, required=True)
    a = p.parse_args()
    run(a.validated,a.original,a.annual,a.random,a.out)
