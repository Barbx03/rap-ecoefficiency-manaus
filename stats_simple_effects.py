"""Two-way ANOVA (Table 2), simple effects and Tukey comparisons.

Input: data/specimens_individual.csv (120 individually mixed specimens; balanced design, n = 3 per cell and test).
data/mixtures_summary.csv holds the cell means and SDs derived from it.
"""
import pandas as pd, numpy as np, json
from scipy import stats
from scipy.stats import studentized_range
d = pd.read_csv('data/mixtures_summary.csv')
raw = pd.read_csv('data/specimens_individual.csv')
R = [20, 30, 40, 50]; B = [4.5, 5.0, 5.5, 6.0, 6.5]; n = 3; dfe = 40
def letters(means, hsd):
    # compact letter display (insert-absorb), means sorted ascending -> 'a' = lowest
    # for each sorted start, group subsequent means within hsd; drop groups contained in others
    srt = sorted(range(len(means)), key=lambda i: means[i])
    cand = []
    for a in range(len(srt)):
        grp = [srt[a]]
        for b in range(a + 1, len(srt)):
            if means[srt[b]] - means[srt[a]] <= hsd: grp.append(srt[b])
        if not any(set(grp) <= set(c) for c in cand): cand.append(grp)
    lab = {i: '' for i in range(len(means))}
    for k, grp in enumerate(cand):
        for i in grp: lab[i] += 'abcdefgh'[k]
    return [lab[i] for i in range(len(means))]
def anova2(df, var):
    """Balanced two-way ANOVA with interaction; returns {term: (df, F, p)}."""
    y = df[var].values; gm = y.mean()
    mA = df.groupby('rap_pct')[var].mean(); mB = df.groupby('binder_pct')[var].mean()
    mAB = df.groupby(['rap_pct', 'binder_pct'])[var].transform('mean')
    nA, nB = len(mA), len(mB); nAB = len(df) / (nA * nB)
    ssA = nB * nAB * ((mA - gm) ** 2).sum(); ssB = nA * nAB * ((mB - gm) ** 2).sum()
    ssE = ((y - mAB) ** 2).sum(); ssAB = ((y - gm) ** 2).sum() - ssA - ssB - ssE
    dA, dB = nA - 1, nB - 1; dAB = dA * dB; dE = len(y) - nA * nB; mse = ssE / dE
    return {t: (dd, (ss / dd) / mse, stats.f.sf((ss / dd) / mse, dd, dE))
            for t, ss, dd in (('RAP', ssA, dA), ('binder', ssB, dB), ('interaction', ssAB, dAB))} | {'residual_df': dE}
import os; os.makedirs('results', exist_ok=True)
out = {}
anova = {}
for var, test in (('stability_kgf', 'marshall'), ('flow_mm', 'marshall'), ('its_mpa', 'its')):
    anova[var] = anova2(raw[raw.test == test], var)
    print('ANOVA', var, {k: (v if k == 'residual_df' else (v[0], round(v[1], 2), round(v[2], 4))) for k, v in anova[var].items()})
json.dump(anova, open('results/anova_two_way.json', 'w'), indent=1, default=float)
for var in ['its_mpa', 'flow_mm', 'stability_kgf']:
    m = d[var + '_mean'].values.reshape(4, 5); s = d[var + '_sd'].values.reshape(4, 5)
    MSE = (s ** 2).mean(); q = studentized_range.ppf(0.95, 4, dfe); hsd = q * np.sqrt(MSE / n)
    res = []
    for j, b in enumerate(B):
        col = m[:, j]; SS = n * ((col - col.mean()) ** 2).sum(); F = SS / 3 / MSE; p = stats.f.sf(F, 3, dfe)
        res.append(dict(binder=b, F=F, p=p, letters=letters(list(col), hsd)))
    resR = []
    q5 = studentized_range.ppf(0.95, 5, dfe); hsd5 = q5 * np.sqrt(MSE / n)
    for i, r in enumerate(R):
        row = m[i, :]; SS = n * ((row - row.mean()) ** 2).sum(); F = SS / 4 / MSE; p = stats.f.sf(F, 4, dfe)
        resR.append(dict(rap=r, F=F, p=p))
    out[var] = dict(MSE=MSE, hsd_rap_within_binder=hsd, rap_at_binder=res, binder_at_rap=resR)
    print(var, 'MSE', round(MSE, 4), 'HSD', round(hsd, 3))
    for x in res: print('  b', x['binder'], 'F', round(x['F'], 2), 'p', f"{x['p']:.4f}", x['letters'], m[:, B.index(x['binder'])])
    for x in resR: print('  R', x['rap'], 'F', round(x['F'], 2), 'p', f"{x['p']:.4f}")
json.dump(out, open('results/simple_effects.json', 'w'), indent=1, default=float)
