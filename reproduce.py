"""One-command reproduction of every number, table and figure in the paper.

    python reproduce.py

Runs the statistics, the Monte Carlo framework and the figures from a clean state, then compares the
key results with the values printed in the paper (tolerance = last reported digit). Exit code 0 = all match.
"""
import json, os, subprocess, sys
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, 'results')
for script in ('stats_simple_effects.py', 'ecoefficiency_mc.py', 'figures.py', os.path.join('tests', 'test_pareto.py')):
    subprocess.run([sys.executable, os.path.join(HERE, script)], check=True, cwd=HERE, stdout=subprocess.DEVNULL)

b = json.load(open(os.path.join(R, 'baseline.json'))); sens = {s['scenario']: s for s in json.load(open(os.path.join(R, 'sensitivity.json')))}
conv = json.load(open(os.path.join(R, 'convergence.json'))); thr = json.load(open(os.path.join(R, 'pareto_threshold_sensitivity.json')))
se = json.load(open(os.path.join(R, 'simple_effects.json'))); an = json.load(open(os.path.join(R, 'anova_two_way.json'))); mb = pd.read_csv(os.path.join(R, 'mass_balance.csv'))
row = {(int(r['rap']), r['binder']): r for r in b['rows']}
pct = lambda x: 100 * x
checks = [  # (label, computed, value in paper, tolerance)
    ('Table 2: F stability_kgf RAP', an['stability_kgf']['RAP'][1], 4.61, 0.005),
    ('Table 2: F stability_kgf binder', an['stability_kgf']['binder'][1], 2.62, 0.005),
    ('Table 2: F stability_kgf interaction', an['stability_kgf']['interaction'][1], 1.05, 0.005),
    ('Table 2: F flow_mm RAP', an['flow_mm']['RAP'][1], 6.51, 0.005),
    ('Table 2: F flow_mm binder', an['flow_mm']['binder'][1], 24.86, 0.005),
    ('Table 2: F flow_mm interaction', an['flow_mm']['interaction'][1], 10.24, 0.005),
    ('Table 2: F its_mpa RAP', an['its_mpa']['RAP'][1], 59.85, 0.005),
    ('Table 2: F its_mpa binder', an['its_mpa']['binder'][1], 13.77, 0.005),
    ('Table 2: F its_mpa interaction', an['its_mpa']['interaction'][1], 7.83, 0.005),
    ('Sec. 4.2: cost 0 % RAP (BRL/t)', mb.query('rap_pct==0').cost_brl_t.iloc[0], 376.66, 0.01),
    ('Sec. 4.2: cost 50 % RAP, D = 1 (BRL/t)', mb.query('rap_pct==50 and binder_pct==6.0 and D==1.0').cost_brl_t.iloc[0], 208.24, 0.01),
    ('Sec. 4.2: CO2e 50 % RAP, D = 1 (kg/t)', mb.query('rap_pct==50 and binder_pct==6.0 and D==1.0').co2e_kg_t.iloc[0], 36.9, 0.05),
    ('Sec. 4.3: CI 20 % RAP', b['levels']['20']['ci_med'], 50.6, 0.05),
    ('Sec. 4.3: CI 50 % RAP', b['levels']['50']['ci_med'], 29.5, 0.05),
    ('Sec. 4.3: CI reduction 20->50 % (%)', pct(b['same_base']['ci_red_20_50']), 42, 0.5),
    ('Sec. 4.3: emission reduction per tonne 20->50 % (%)', pct(b['same_base']['em_red_20_50']), 13, 0.5),
    ('Sec. 4.3: ITS increase 20->50 % (%)', pct(b['same_base']['its_inc_20_50']), 49, 0.5),
    ('Table 3: P_V 50/6,0 (%)', pct(row[(50, 6.0)]['p_feas']), 44, 0.5),
    ('Table 3: P_P 50/6,0 (%)', pct(row[(50, 6.0)]['p_par3']), 15, 0.5),
    ('Table 3: P_B 50/6,0 (%)', pct(row[(50, 6.0)]['p_best_ci']), 43, 0.5),
    ('Table 3: CI median 50/6,0', row[(50, 6.0)]['ci'][1], 26.0, 0.05),
    ('Table 4: baseline dCI (%)', pct(sens['baseline']['ci_red']), 41.6, 0.05),
    ('Table 4: baseline dE per t 0->50 % (%)', pct(sens['baseline']['em_red50']), 19.4, 0.05),
    ('Table 4: moisture +6 pp dE (%)', pct(sens['RAP moisture +6 %']['em_red50']), 6.2, 0.05),
    ('Sec. 4.4: P_P 50/6,0 at 0,5 % threshold (%)', pct(thr['0.005']['50/6.0']), 17, 0.5),
    ('Sec. 4.4: P_P 50/6,0 at 5 % threshold (%)', pct(thr['0.05']['50/6.0']), 3, 0.5),
    ('Sec. 4.4: convergence min (%)', pct(min(c['p'] for c in conv)), 42.5, 0.05),
    ('Sec. 4.4: convergence max (%)', pct(max(c['p'] for c in conv)), 43.1, 0.05),
    ('Sec. 3.3: pooled ITS SD (MPa)', se['its_mpa']['MSE'] ** 0.5, 0.102, 0.0005),
    ('Simple effects: Tukey HSD for ITS (MPa)', se['its_mpa']['hsd_rap_within_binder'], 0.223, 0.001),
]
bad = 0
for lab, got, ref, tol in checks:
    ok = abs(got - ref) <= tol + 1e-9; bad += not ok
    print(f"{'OK  ' if ok else 'FAIL'} {lab:52s} computed {got:9.3f}   paper {ref}")
for f in ('fig1_en.png', 'fig2_en.png', 'fig3_en.png', 'fig1_pt.png', 'fig2_pt.png', 'fig3_pt.png'):
    ok = os.path.exists(os.path.join(HERE, 'figures', f)); bad += not ok
    print(f"{'OK  ' if ok else 'FAIL'} figure {f}")
print('ALL CHECKS PASSED' if bad == 0 else f'{bad} CHECK(S) FAILED'); sys.exit(1 if bad else 0)
