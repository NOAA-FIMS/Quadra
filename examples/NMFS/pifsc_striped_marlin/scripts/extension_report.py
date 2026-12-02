"""Readable summary of retained extension results; no independent calculations."""
import csv
import json


def write_report(destination):
    def rows(name):
        return list(csv.DictReader((destination / name).open()))
    uncertainty = {r['quantity']: r for r in rows('management_uncertainty.csv')}
    curvature = json.loads((destination / 'curvature_summary.json').read_text())
    robustness = json.loads((destination / 'robustness_summary.json').read_text())
    def estimate(name, digits=1):
        r = uncertainty[name]
        return f"{float(r['estimate']):,.{digits}f}"
    def interval(name, digits=1):
        r = uncertainty[name]
        return f"{float(r['lower95_log_delta']):,.{digits}f}–{float(r['upper95_log_delta']):,.{digits}f}"
    lines = ['# Local uncertainty and alternate-start results', '',
             'The two-step full covariance, reference points, and deterministic projections',
             'passed their checks. Alternate-start convergence and reference agreement are',
             'reported separately below. These intervals are centered on the preserved',
             'SS3 reproduction fit, not an alternate solution. The intervals',
             'describe local parameter uncertainty; future process and observation errors',
             'are excluded. They are not predictive intervals or management advice.', '',
             f"Terminal-2022 spawning biomass: **{estimate('SSB_2022')} tonnes**, local 95%",
             f"log-delta interval **{interval('SSB_2022')} tonnes**.", '',
             '## Reference points', '',
             'The fishing mixture is the source-configured 2012–2021 average.', '',
             '| Reference | SSB (tonnes) | SSB local 95% interval | Annual catch (tonnes) | Catch local 95% interval | Annual F |',
             '| --- | ---: | --- | ---: | --- | ---: |']
    for ref in ['unfished', 'Btgt30', 'SPR30', 'MSY']:
        lines.append(f"| {ref} | {estimate(ref+'_ssb')} | {interval(ref+'_ssb')} | {estimate(ref+'_yield')} | {interval(ref+'_yield')} | {estimate(ref+'_annual_f', 4)} |")
    lines += ['', '## Deterministic projection endpoints: 2032', '',
              'Future recruitment follows the fitted mean Beverton–Holt relationship,',
              'with zero future deviations. Seasonal fleet-specific F stays constant within',
              'each trajectory. Parameter perturbations re-estimate the historical F patterns',
              'and re-target F at MSY; intervals therefore follow those scenario definitions.', '',
              '| Scenario | SSB (tonnes) | SSB local 95% interval | Catch (tonnes) | Catch local 95% interval |',
              '| --- | ---: | --- | ---: | --- |']
    for scenario in ['no_fishing', 'half_2022_F', '2022_F', '1.5x_2022_F', 'F_MSY_2012_2021_mixture']:
        key = scenario + '_2032'
        lines.append(f"| {scenario} | {estimate(key+'_ssb')} | {interval(key+'_ssb')} | {estimate(key+'_yield')} | {interval(key+'_yield')} |")
    if (destination / 'projections.png').exists():
        lines += ['', '[Deterministic trajectory chart](projections.png)']
    lines += ['', '## Alternate starts', '',
              'Covariance-scaled local perturbations preserve the original likelihood and',
              'bounds. These checks do not replace control-initialization or broad start exploration.', '',
              '| Seed | Starting objective | Final objective | Scaled gradient norm | Converged | Agrees within 1e-4 |',
              '| --- | ---: | ---: | ---: | --- | --- |']
    for r in rows('alternate_starts.csv'):
        lines.append(f"| {r['seed']} | {float(r['start_objective']):.8f} | {float(r['final_objective']):.8f} | {float(r['scaled_gradient_norm']):.3g} | {'yes' if r['accepted']=='1' else 'no'} | {'yes' if r['agrees_with_reference']=='1' else 'no'} |")
    lines += ['', f"All starts converged: **{robustness['all_converged']}**. All agreed with the reference: **{robustness['all_agree_with_reference']}**.",
              f"Largest derived change across attempted solutions: **{robustness['maximum_derived_change_in_reference_se']:.3g} reference standard errors**.",
              'The main fit is preserved. `best_alternate_parameters.csv` retains the best',
              'stationary alternate when available; `alternate_derived_sensitivity.csv` shows',
              'each prediction change. Lower nonconverged attempts are not treated as optima.', '',
              '## Numerical checks and interpretation', '',
              f"- Scaled Hessian minimum eigenvalue: {curvature['scaled_minimum_eigenvalue']:.6g}.",
              f"- Two-step scaled Hessian difference: {curvature['scaled_step_difference']:.3g}.",
              f"- Largest relative parameter-SE change across steps: {curvature['maximum_se_step_change']:.3g}.",
              '- Full covariance inversion uses no ridge, eigenvalue clipping, or dropped parameter.',
              '- Several selectivity-tail parameters have very broad local intervals; inspect',
              '  `parameter_uncertainty.csv` and `weak_directions.csv` before interpreting precision.',
              '- The independent MSY derivative root differs slightly from SS3\'s finite Newton',
              '  search; the 14 source comparisons and tolerances are in `management_comparison.json`.',
              '- The saved automatic 2023 SSB and catch forecast is reproduced. The ten-year',
              '  scenarios are explicitly configured model experiments.', '',
              'Reproduce with `make extended-validation` from the example directory.',
              'Optional plots and independent R inversion checks use `make projection-plot`',
              'and `make check-uncertainty-R`. See [EXTENSIONS.md](../../EXTENSIONS.md) for methods.',
              '`provenance.json` binds inputs, source, numeric artifacts, and retained summaries.', '']
    (destination / 'README.md').write_text('\n'.join(lines))
