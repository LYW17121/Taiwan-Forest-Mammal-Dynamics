# Route A — literature-traceable herbivore feeding and demography priors

**Date:** 2026-11-22. **Status:** evidence-audited, runnable **exploratory** model update; not calibrated Taiwan population/forage forecast.

## What was genuinely replaced

1. **Body mass (kg):** Sambar 80–200, muntjac 8–12, serow 25–35. Model illustration centers 150, 10 and 30 kg; these are *not* sex/age weighted means. Sources: [Taiwan sambar](https://scitechvista.nat.gov.tw/Article/C000009/detail?ID=55cce262-3134-4c06-b065-20afe31d4d6), [muntjac](https://www.nricm.edu.tw/gtcm/animals/spage29b1.html?mylang=&pageno=16&subno=25), [serow](https://kmweb.moa.gov.tw/subject/subject.php?id=10407).
2. **Relative intake allometry:** absolute DMI ∝ body mass^0.76 ([Clauss et al. 2007](https://pubmed.ncbi.nlm.nih.gov/17643330/)). Alternative 0.75 metabolic benchmark is NOT a confidence interval. This changes only the *relative feeding demand* among functional types.
3. **Adult-survival proxies:** generalized ungulate integral-projection model estimates 0.91 (small 25 kg), 0.92 (medium 100 kg), 0.93 (large 400 kg) per year ([Traill et al. 2021](https://doi.org/10.1002/ecy.3289)). We use monthly mortality hazard `d=-ln(S)/12`; this **does not estimate whole-population mortality**, and 8–12 kg muntjac is outside the paper's smallest modeled 25-kg class.
4. **Potential demographic growth proxies:** wild sambar in introduced Australian environment had two estimated r values 0.14 and 0.21 per year ([sambar 2020](https://pubmed.ncbi.nlm.nih.gov/33166829/)). Other two types use a **cross-type modeled envelope**, λ=1.11–1.14, from Traill et al. The model's potential monthly `b=(r-ln(S))/12` is a **bridging coefficient chosen to reproduce r only under maximum food, negligible density limitation and no harvest**; it is **not a measured birth rate**.

**Not numerically transferred:** Sambar local fawning interval 369.9 ± 2.3 d ([Taiwan study](https://pubmed.ncbi.nlm.nih.gov/19167746/)), muntjac 0.79 and 1.20 fetuses per female per year across UK environments ([Wäber et al. 2013](https://doi.org/10.1002/jwmg.530)), and serow gestation 210–240 d with one offspring ([Taipei Zoo](https://www.zoo.gov.taipei/News_Content.aspx?n=BD065B2FA7782989&s=42112D6B89D0E2B2&sms=72544237BBE4C5F6)). These are distinct metrics, not interchangeable whole-stock recruitment rates.

## Normalized stock equations and identity used

The original 25-state model retains the same resource-stock and resource-dependent vital-rate structure. Its natural mortality coefficient now uses: 

`d_g = -log(S_g,annual) / 12` (month^-1).

Its potential birth-flow coefficient uses: 

`b_g = (r_g,annual - log(S_g,annual)) / 12` (month^-1) for sambar, or `r_g,annual=log(lambda_g)` for the two other functional-type proxies.

The consumption process retains `C_g = q0 × (M_g/30)^a × N_g × observed_activity_g × f(Resource)` where `a` varies between the published 0.76 fit and 0.75 theoretical benchmark. **q0 = 0.016/month and the prior range 0.006–0.033/month remain exploratory**, because neither density in animals per area nor edible forage biomass in kg DM per area is identified. Do not convert the above DMI source directly into normalized q0.

## Results, same model structure but with updated parameters

Last three simulated years (25-year runs; normalized stocks). The difference OLD→NEW is not causal evidence for any real Taiwan population.

| Zone | Old Rtail | Updated Rtail | Old Ntail | Updated Ntail |
|---|---:|---:|---:|---:|
| E1 | 0.7354 | 0.7791 | 0.4097 | 0.1106 |
| E2 | 0.7340 | 0.7787 | 0.4110 | 0.1106 |
| E3 | 0.7325 | 0.7781 | 0.4080 | 0.1102 |
| E4 | 0.7332 | 0.7753 | 0.4141 | 0.1099 |
| E5 | 0.7389 | 0.7786 | 0.4238 | 0.1113 |

192 source-aware Latin-hypercube draws were paired between gamma=0 and gamma=0.5. The bounds below are the **5th–95th percentiles of a synthetic scenario distribution, not statistical confidence intervals**.

| Zone | Median ΔRtail | 5th percentile | 95th percentile |
|---|---:|---:|---:|
| E1 | -0.0015 | -0.0023 | -0.0007 |
| E2 | -0.0020 | -0.0029 | -0.0009 |
| E3 | -0.0023 | -0.0033 | -0.0011 |
| E4 | -0.0046 | -0.0069 | -0.0021 |
| E5 | -0.0018 | -0.0026 | -0.0009 |

The updated N states decline to ~0.11, versus ~0.41 in the earlier model. This underscores how profoundly the uncalibrated forage feedback `hF`, scarcity mortality `dscarcity`, and capacity `K_N` affect results. The demographic priors **must not** be interpreted as a successful calibration.

## Parameters that remain unidentified

`q0`, species-to-resource allocation weights `W_REF`, `hC`, `hF`, `dscarcity`, `K_N`, hunting, inter-zone exchange, `rP`, `rM`, maturation, plant losses, and the IRG-to-growth conversion. The included Excel workbook lists the evidence needed for each.

## Scientific caution

The authors of the generalized ungulate IPM explicitly caution against using its body-mass-only demographic projections for decision making; predictions for reproductive recruitment and generation times can be poor. Their values are used here **only as transfer-prone prior comparisons**, not as proof of demographic parameters in Taiwanese populations. Source: [Traill et al. 2021](https://doi.org/10.1002/ecy.3289).

## Reproduction

Place `routeA_full25_literature_model.py`, `animal_RAI_2015_2024_monthly_long_v3(2).csv`, `CTS_IRG_monthly_EVI_based_fitOK(3).csv`, and `Table_zone_slopes_main_for_manuscript_v3(2).csv` in the same folder. Run `python routeA_full25_literature_model.py`. Outputs are in `RouteA_Literature_Updated_20261122/`. The earlier model's CSV sources and the new evidence matrices are included in the ZIP for comparison.

## Parameter ablation: isolate what changed (same new mathematical code)

The literature update changed both demographic coefficients and the serow reference mass. To distinguish these two causes, we re-ran the same updated code four times, holding all other input values fixed. E4 last-three-year averages:

| Demographic priors | Reference body masses | Ntail | Rtail |
|---|---|---:|---:|
| Original | Original [150,10,35] kg | 0.4053 | 0.7253 |
| Original | Updated [150,10,30] kg | 0.4064 | 0.7278 |
| Updated | Original [150,10,35] kg | 0.1096 | 0.7749 |
| Updated | Updated [150,10,30] kg | 0.1099 | 0.7753 |

The demographic-bridge replacement explains most of the shift; changing just the serow illustrative mass has a much smaller effect in E4. **These comparisons are internal model interventions**, not identified causal effects in Taiwanese forests. The first row is within the *new* code's 30-kg normalization and therefore differs slightly from the archived original code's 35-kg normalization. The two archived/new outputs should not be interpreted as a strictly controlled one-parameter comparison.
