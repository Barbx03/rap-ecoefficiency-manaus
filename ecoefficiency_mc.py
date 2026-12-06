"""
Probabilistic eco-efficiency framework for high-RAP asphalt mixtures (Manaus, Brazil).

Inputs : data/mixtures_summary.csv (means and SDs of three independently mixed specimens per combination)
Outputs: results/*.json with indicators, probabilities, convergence and sensitivity results.

Model
-----
Mass balance per tonne (RAP binder credited; blending degree D):
    B_v = B_v,full + (1 - D) * p_RAP * M_RAP
Cost      C = sum(m_i * p_i)
Emissions E = E0 * [(1 - k*R) + f_d * m_w * dw * R/100] + EF_b * (B_v - B_v,full)
          (literature model at full blending; + drying penalty for extra RAP moisture dw, scenario variable;
           + production of the extra virgin binder required when only a fraction D of the RAP binder is active)
Intensities CI = E / ITS ,  CC = C / ITS                      (tensile-strength-based eco-efficiency)
Volumetric feasibility: 3 % <= Vv <= 5 %, with Vv uncertainty from Gmb scatter, Rice reading
resolution, Gmm estimation error and a common systematic shift (see VOL below).
"""
import numpy as np, pandas as pd, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
D = pd.read_csv(os.path.join(HERE, 'data', 'mixtures_summary.csv'))
RAP = D.rap_pct.values.astype(float); BIN = D.binder_pct.values.astype(float)
NMIX = len(D); N_SPEC = 3; DF_E = 40
P_RAP = 0.0592                      # RAP binder content (centrifuge extraction)
PRICE_AGG, PRICE_BIN = 81.51, 5000.67   # BRL/t (SINAPI 104361, Sept 2026; DER-PR, Mar 2025)
E0_MEAN, K_MEAN = 51.2, 0.0056
F_DRY, M_W = 0.40, 0.11             # share of heating/drying in E0 [Frota 2023]; +11 % drying energy per 1 % moisture [NAPA]
EF_B = 0.530                        # kg CO2e per kg of paving bitumen, cradle-to-gate [Eurobitume LCA 4.0, 2025]
EF_B_RANGE = (0.205, 1.098)         # range reported in the literature review of De Bortoli et al. (2024)
MSE_ITS = float((D.its_mpa_sd ** 2).mean())   # pooled within-cell variance (two-way ANOVA, 40 df)

PARETO_TOL = 0.01                   # 1 % indifference threshold (baseline); 0 = strict dominance

BASE = dict(its='pooled', price_rel=0.20, proc=(0, 50), D=(0.5, 1.0), k_rel=0.30, e0_cv=0.10,
            dw=0.0, shape='uniform', k_nonlinear=False, lab_bias=0.0, efb=EF_B_RANGE)

def masses(r, b, dob):
    """kg per tonne of mixture: virgin binder, RAP, virgin aggregate, virgin binder under full blending.
    RAP mass is fixed by the design proportions; the extra virgin binder needed when D < 1 replaces
    virgin aggregate so that the total remains 1 000 kg."""
    rr = r / 100
    bv_full = (10 * b - 1000 * P_RAP * rr) / (1 - P_RAP * rr)
    m_rap = rr * (1000 - bv_full)
    bv = bv_full + (1 - dob) * P_RAP * m_rap
    m_agg = 1000 - bv - m_rap
    return bv, m_rap, m_agg, bv_full

def draw(rng, lo, hi, n, shape):
    if shape == 'triangular':
        return rng.triangular(lo, (lo + hi) / 2, hi, n)
    return rng.uniform(lo, hi, n)

def simulate(N=20000, seed=2027, **over):
    c = dict(BASE, **over); rng = np.random.default_rng(seed)
    sh = c['shape']
    pa = PRICE_AGG * draw(rng, 1 - c['price_rel'], 1 + c['price_rel'], N, sh)
    pb = PRICE_BIN * draw(rng, 1 - c['price_rel'], 1 + c['price_rel'], N, sh)
    pr = draw(rng, c['proc'][0], c['proc'][1], N, sh)
    dob = draw(rng, c['D'][0], c['D'][1], N, sh)
    k = K_MEAN * draw(rng, 1 - c['k_rel'], 1 + c['k_rel'], N, sh)
    e0 = rng.normal(E0_MEAN, E0_MEAN * c['e0_cv'], N)
    efb = c['efb'] if np.isscalar(c['efb']) else draw(rng, c['efb'][0], c['efb'][1], N, sh)
    dw = c['dw'] if np.isscalar(c['dw']) else rng.uniform(c['dw'][0], c['dw'][1], N)
    bias = 1 + c['lab_bias'] * rng.standard_normal(N)       # common-mode laboratory bias on ITS
    # volumetric: common systematic shift (Gse/Gmm bias, Section 3.3 of [16]) applied to all mixtures
    vshift = rng.uniform(-1.2, 0.0, N)
    ITS = np.empty((N, NMIX)); COST = np.empty((N, NMIX)); EM = np.empty((N, NMIX)); VV = np.empty((N, NMIX))
    trunc = 0
    for j in range(NMIX):
        r, b = RAP[j], BIN[j]; m, s = D.its_mpa_mean[j], D.its_mpa_sd[j]
        if c['its'] == 'pooled':      # pooled SD, 40 df: statistically justified by Levene's test
            x = m + np.sqrt(MSE_ITS / N_SPEC) * rng.standard_t(DF_E, N)
        else:                         # cell SD, 2 df (heavy tails); truncated at 0,3 MPa
            x = m + max(s, 0.03) / np.sqrt(N_SPEC) * rng.standard_t(2, N)
            trunc += int((x < 0.3).sum()); x = np.clip(x, 0.3, None)
        ITS[:, j] = x * bias
        bv, mr, ma, bvf = masses(r, b, dob)
        COST[:, j] = (pa * ma + pr * mr + pb * bv) / 1000
        if c['k_nonlinear']:           # diminishing return above 30 % RAP (half slope)
            red = k * min(r, 30) + 0.5 * k * max(r - 30, 0)
        else:
            red = k * r
        EM[:, j] = e0 * ((1 - red) + F_DRY * M_W * dw * r / 100) + efb * (bv - bvf)
        se_v = D.vv_pct_sd[j] / np.sqrt(N_SPEC)
        vv = D.vv_pct_mean[j] + se_v * rng.standard_normal(N)
        if D.gmm_source[j] == 'measured':
            vv += rng.uniform(-0.8, 0.8, N)            # one 5 g division of the Rice balance
        else:
            vv += 0.45 * rng.standard_normal(N)        # Gmm model RMSE 0,011 -> ~0,45 pp
        VV[:, j] = vv + vshift
    CI = EM / ITS; CC = COST / ITS
    FEAS = (VV >= 3.0) & (VV <= 5.0)
    return dict(ITS=ITS, COST=COST, EM=EM, CI=CI, CC=CC, VV=VV, FEAS=FEAS, E0=e0, trunc_frac=trunc / (N * NMIX))

def pareto(minimise, maximise, tol=0.0):
    """Non-dominated mixtures per run.
    minimise / maximise: lists of (N, M) arrays (N runs, M mixtures). Returns (N, M) bool.
    Mixture j dominates mixture i when j is not worse than i in any objective and better in at least one.
    tol is a relative indifference threshold: differences smaller than tol (e.g. 0.01 = 1 %) are treated
    as ties, so that negligible differences (e.g. 0,06 kg CO2e/t) do not keep a mixture on the front."""
    N, M = maximise[0].shape; nd = np.ones((N, M), bool)
    for i in range(M):
        not_worse = np.ones((N, M), bool); better = np.zeros((N, M), bool)
        for a in minimise:                      # j not worse: a_j <= a_i (1 + tol); j better: a_j < a_i (1 - tol)
            ref = a[:, [i]]
            not_worse &= a <= ref * (1 + tol); better |= a < ref * (1 - tol)
        for a in maximise:                      # j not worse: a_j >= a_i (1 - tol); j better: a_j > a_i (1 + tol)
            ref = a[:, [i]]
            not_worse &= a >= ref * (1 - tol); better |= a > ref * (1 + tol)
        dom = not_worse & better; dom[:, i] = False   # dom[:, j]: mixture j dominates mixture i
        nd[:, i] = ~dom.any(1)
    return nd

def best_feasible(X, FEAS):
    Y = np.where(FEAS, X, np.inf); idx = Y.argmin(1); none = ~FEAS.any(1)
    return idx, none

def summarise(S):
    q = lambda a: np.percentile(a, [5, 50, 95], axis=0)
    P3 = pareto([S['COST'], S['EM']], [S['ITS']], tol=PARETO_TOL)
    P3s = pareto([S['COST'], S['EM']], [S['ITS']], tol=0.0)
    P2 = pareto([S['COST']], [S['ITS']], tol=PARETO_TOL)
    bci, none = best_feasible(S['CI'], S['FEAS']); bcc, _ = best_feasible(S['CC'], S['FEAS'])
    rows = []
    for j in range(NMIX):
        rows.append(dict(rap=RAP[j], binder=BIN[j], its=float(D.its_mpa_mean[j]),
                         ci=q(S['CI'][:, j]).tolist(), cc=q(S['CC'][:, j]).tolist(),
                         cost=q(S['COST'][:, j]).tolist(), em=q(S['EM'][:, j]).tolist(),
                         p_feas=float(S['FEAS'][:, j].mean()), p_par3=float(P3[:, j].mean()), p_par3_strict=float(P3s[:, j].mean()), p_par2=float(P2[:, j].mean()),
                         p_best_ci=float(((bci == j) & ~none).mean()), p_best_cc=float(((bcc == j) & ~none).mean())))
    lvl = {}
    for r in (20, 30, 40, 50):
        sl = RAP == r
        lvl[int(r)] = dict(ci_med=float(np.median(S['CI'][:, sl].mean(1))), cc_med=float(np.median(S['CC'][:, sl].mean(1))))
    best_any = S['CI'].argmin(1)
    p50_lowest = float((RAP[best_any] == 50).mean())
    p50_lt_20 = {float(b): float((S['CI'][:, (RAP == 50) & (BIN == b)][:, 0] < S['CI'][:, (RAP == 20) & (BIN == b)][:, 0]).mean()) for b in (4.5, 5.0, 5.5, 6.0, 6.5)}
    j56 = int(np.where((RAP == 50) & (BIN == 6.0))[0][0])
    em_red50 = float(np.median(1 - S['EM'][:, j56] / S['E0']))
    lv = lambda X, R: X[:, RAP == R].mean(1)        # level means over the five binder contents
    same_base = dict(em_red_20_50=float(np.median(1 - lv(S['EM'], 50) / lv(S['EM'], 20))),
                     ci_red_20_50=float(np.median(1 - lv(S['CI'], 50) / lv(S['CI'], 20))),
                     its_inc_20_50=float(np.median(lv(S['ITS'], 50) / lv(S['ITS'], 20) - 1)))
    return dict(rows=rows, levels=lvl, same_base=same_base, p50_lowest_ci=p50_lowest, p50_lt_20=p50_lt_20, p_no_feasible=float(none.mean()),
                trunc_frac=S['trunc_frac'], em_red50=em_red50)

def mass_balance_table():
    """Deterministic memory of calculation: masses, cost and emissions per tonne for D = 1; 0,75; 0,5."""
    rows = [dict(rap_pct=0, binder_pct=6.0, D=1.0, virgin_binder_kg=60.0, rap_kg=0.0, rap_binder_kg=0.0,
                 rap_mineral_kg=0.0, virgin_aggregate_kg=940.0,
                 cost_brl_t=round((940 * PRICE_AGG + 60 * PRICE_BIN) / 1000, 2), co2e_kg_t=E0_MEAN)]
    for j in range(NMIX):
        for dob in (1.0, 0.75, 0.5):
            bv, mr, ma, bvf = masses(RAP[j], BIN[j], dob)
            cost = (ma * PRICE_AGG + mr * 25.0 + bv * PRICE_BIN) / 1000
            em = E0_MEAN * (1 - K_MEAN * RAP[j]) + EF_B * (bv - bvf)
            rows.append(dict(rap_pct=RAP[j], binder_pct=BIN[j], D=dob, virgin_binder_kg=round(bv, 2), rap_kg=round(mr, 2),
                             rap_binder_kg=round(P_RAP * mr, 2), rap_mineral_kg=round((1 - P_RAP) * mr, 2),
                             virgin_aggregate_kg=round(ma, 2), cost_brl_t=round(cost, 2), co2e_kg_t=round(em, 2)))
    return pd.DataFrame(rows)

if __name__ == '__main__':
    os.makedirs(os.path.join(HERE, 'results'), exist_ok=True)
    S = simulate(); base = summarise(S)
    json.dump(base, open(os.path.join(HERE, 'results', 'baseline.json'), 'w'), indent=1)
    np.save(os.path.join(HERE, 'results', 'baseline_CI.npy'), S['CI'][:, [3, 18]])
    np.save(os.path.join(HERE, 'results', 'baseline_ITS_50_6.npy'), S['ITS'][:, 18])
    np.save(os.path.join(HERE, 'results', 'baseline_VV_50_6.npy'), S['VV'][:, 18])
    pb = PRICE_BIN * np.random.default_rng(2027).uniform(0.8, 1.2, 20000)
    np.save(os.path.join(HERE, 'results', 'example_binder_price.npy'), pb)
    # convergence of key probability
    conv = []
    for n in (2500, 5000, 10000, 20000, 40000):
        sm = summarise(simulate(N=n, seed=11))
        top = max(sm['rows'], key=lambda r: r['p_best_ci'])
        conv.append(dict(N=n, mix=f"{int(top['rap'])}/{top['binder']}", p=top['p_best_ci'],
                         se=float(np.sqrt(top['p_best_ci'] * (1 - top['p_best_ci']) / n)), p50=sm['p50_lowest_ci']))
    json.dump(conv, open(os.path.join(HERE, 'results', 'convergence.json'), 'w'), indent=1)
    # sensitivity
    scen = {'baseline': {}, 'ITS cell SD, t(2)': dict(its='cell'), 'triangular inputs': dict(shape='triangular'),
            'prices ±10 %': dict(price_rel=0.10), 'prices ±30 %': dict(price_rel=0.30),
            'D = 1 (full blending)': dict(D=(1.0, 1.0)), 'D ~ U(0,3; 1,0)': dict(D=(0.3, 1.0)),
            'EF_b = 0,530 (fixed)': dict(efb=EF_B), 'k ±50 %': dict(k_rel=0.50),
            'k halved above 30 % RAP': dict(k_nonlinear=True), 'common ITS lab bias 5 %': dict(lab_bias=0.05),
            'RAP moisture +2 %': dict(dw=2.0), 'RAP moisture +4 %': dict(dw=4.0), 'RAP moisture +6 %': dict(dw=6.0)}
    sens = []
    for name, o in scen.items():
        sm = summarise(simulate(**o))
        top = max(sm['rows'], key=lambda r: r['p_best_ci'])
        ci20, ci50 = sm['levels'][20]['ci_med'], sm['levels'][50]['ci_med']
        r56 = [r for r in sm['rows'] if r['rap'] == 50 and r['binder'] == 6.0][0]
        sens.append(dict(scenario=name, ci20=ci20, ci50=ci50, ci_red=1 - ci50 / ci20, p50_lowest=sm['p50_lowest_ci'],
                         em_red_20_50=sm['same_base']['em_red_20_50'],
                         p56_best_ci=r56['p_best_ci'], p56_best_cc=r56['p_best_cc'], p56_feas=r56['p_feas'],
                         top=f"{int(top['rap'])}/{top['binder']}", p_top=top['p_best_ci'], em_red50=sm['em_red50'],
                         trunc=sm['trunc_frac']))
        print(f"{name:28s} CI20 {ci20:5.1f} CI50 {ci50:5.1f} red {1-ci50/ci20:5.1%} P50low {sm['p50_lowest_ci']:.3f} "
              f"top {sens[-1]['top']} {top['p_best_ci']:.3f} 56cc {r56['p_best_cc']:.3f} Ered50 {sens[-1]['em_red50']:.3f} trunc {sm['trunc_frac']:.4f}")
    json.dump(sens, open(os.path.join(HERE, 'results', 'sensitivity.json'), 'w'), indent=1)
    # sensitivity of the Pareto indifference threshold
    names = [f"{int(r)}/{b}" for r, b in zip(RAP, BIN)]
    pts = {}
    for tol in (0.0, 0.005, 0.01, 0.02, 0.05):
        P = pareto([S['COST'], S['EM']], [S['ITS']], tol=tol).mean(0)
        pts[str(tol)] = {n: float(v) for n, v in zip(names, P)}
    json.dump(pts, open(os.path.join(HERE, 'results', 'pareto_threshold_sensitivity.json'), 'w'), indent=1)
    mass_balance_table().to_csv(os.path.join(HERE, 'results', 'mass_balance.csv'), index=False)
    print('baseline em_red50', round(base['em_red50'], 4))
    print('breakeven moisture (pp) where 50 % RAP loses its per-tonne benefit:', round(K_MEAN / (F_DRY * M_W / 100), 1))
