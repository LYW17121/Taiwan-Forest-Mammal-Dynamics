"""Reconstruction of the documented 2026-12-10 MixedLM sensitivity analysis."""
import argparse, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import chi2, norm
from patsy import build_design_matrices

SPECIES = ['Sambar', 'Muntjac', 'Serow', 'Macaque', 'WildBoar']
ZONES = ['E1', 'E2', 'E3', 'E4', 'E5']

def run(input_csv, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(input_csv, usecols=['species', 'CID', 'year', 'Zone', 'annual_RAI'])
    d = d[d.year.between(2016, 2023) & d.species.isin(SPECIES)].copy()
    if d.isna().any().any() or (d.annual_RAI < 0).any() or d.duplicated(['species', 'CID', 'year']).any() or not d.Zone.isin(ZONES).all():
        raise ValueError('Invalid or duplicate station-year records')
    d['Zone'] = pd.Categorical(d.Zone, categories=ZONES)
    d['year_mid'] = d.year - 2019.5
    d['y'] = np.log1p(d.annual_RAI)
    comparison, slopes = [], []
    for species in SPECIES:
        s = d[d.species == species].copy().reset_index(drop=True)
        if len(s) != 1453 or s.CID.nunique() != 298:
            raise ValueError(f'{species}: expected 1453 records and 298 stations')
        for label, re_formula in [('random_intercept', '1'), ('random_intercept_slope', '1 + year_mid')]:
            model = smf.mixedlm('y ~ year_mid * C(Zone)', s, groups=s.CID, re_formula=re_formula)
            candidates = []
            for method in ([{'Sambar':'powell','Muntjac':'cg','Serow':'lbfgs','Macaque':'lbfgs','WildBoar':'cg'}[species]] if label == 'random_intercept_slope' else ['powell']):
                try:
                    with warnings.catch_warnings(record=True) as caught:
                        warnings.simplefilter('always')
                        fit = model.fit(reml=False, method=method, maxiter=2000, disp=False)
                    if fit.converged and np.isfinite(fit.llf):
                        candidates.append((fit, method, '; '.join(dict.fromkeys(str(w.message) for w in caught))))
                except (ValueError, np.linalg.LinAlgError, RuntimeError) as exc:
                    warnings.warn(f'{species}/{label}/{method}: {exc}')
            if not candidates:
                raise RuntimeError(f'No converged fit: {species}/{label}')
            fit, method, warning = max(candidates, key=lambda t: t[0].llf)
            beta = fit.fe_params.to_numpy()
            k = len(beta)
            cov = np.asarray(fit.cov_params())[:k, :k]
            ix = [i for i, n in enumerate(fit.fe_params.index) if ':' in n]
            if len(ix) != 4:
                raise RuntimeError('Expected four interaction coefficients')
            b = beta[ix]
            wald = float(b @ np.linalg.solve(cov[np.ix_(ix, ix)], b))
            re = np.asarray(fit.cov_re)
            residual = s[['CID', 'year']].copy()
            residual['r'] = np.asarray(fit.resid)
            prev = residual.copy(); prev['year'] += 1; prev = prev.rename(columns={'r': 'previous'})
            pairs = residual.merge(prev, on=['CID', 'year'])
            comparison.append(dict(species=species, model=label, nobs=len(s), stations=s.CID.nunique(), year_center=2019.5,
                optimizer=method, converged=fit.converged, logLik=fit.llf, AIC=fit.aic, BIC=fit.bic,
                random_intercept_var=re[0,0], random_slope_var=re[1,1] if len(re)==2 else np.nan,
                random_intercept_slope_corr=re[0,1]/np.sqrt(re[0,0]*re[1,1]) if len(re)==2 else np.nan,
                smallest_re_eigenvalue=np.linalg.eigvalsh(re).min(), resid_sd=np.sqrt(fit.scale),
                wald_interaction_chisq4=wald, wald_interaction_p=chi2.sf(wald,4),
                conditional_resid_lag1_r=pairs.r.corr(pairs.previous), adjacent_year_pairs=len(pairs), warning=warning))
            for zone in ZONES:
                x = np.asarray(build_design_matrices([model.data.design_info], pd.DataFrame({'year_mid':[0.,1.], 'Zone':[zone,zone]}))[0])
                contrast = x[1]-x[0]
                estimate = float(contrast @ beta); se = np.sqrt(contrast @ cov @ contrast)
                lo, hi = estimate - norm.ppf(.975)*se, estimate + norm.ppf(.975)*se
                slopes.append(dict(species=species, model=label, zone=zone, beta_log_RAIPLUS1_per_year=estimate,
                    se=se, ci_low=lo, ci_high=hi, p_wald=2*norm.sf(abs(estimate/se)), ci_excludes_zero=lo>0 or hi<0))
            print(species, label, method, wald, chi2.sf(wald,4), flush=True)
    pd.DataFrame(comparison).to_csv(out/'random_slope_model_comparison.csv', index=False)
    pd.DataFrame(slopes).to_csv(out/'random_slope_zone_slopes.csv', index=False)

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input_csv', help='Authorized main5 species-effort m9 annual station-year CSV')
    p.add_argument('--out', default='random_slope_outputs')
    a = p.parse_args()
    run(a.input_csv, a.out)
