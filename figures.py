"""Figures for the paper (EN and PT). Run after ecoefficiency_mc.py."""
import sys, json, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, 'results'); FIG = os.path.join(HERE, 'figures')
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({'font.family': 'Carlito', 'font.size': 8, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
                     'ytick.major.width': 0.5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5})
fmt = lambda v, d=1: f'{v:.{d}f}'.replace('.', ',')
COL = {20: '#9ecae1', 30: '#4292c6', 40: '#2171b5', 50: '#08306b'}; MK = {20: 'o', 30: 's', 40: '^', 50: 'D'}
D = pd.read_csv(os.path.join(HERE, 'data', 'mixtures_summary.csv'))
base = json.load(open(os.path.join(RES, 'baseline.json')))
TXT = {
 'en': dict(inp='Inputs (examples)', out='Output', a='(a) ITS, 50/6,0 (MPa)', b='(b) Binder price (10³ BRL/t)', c='(c) Air voids, 50/6,0 (%)',
            d='(d) Carbon intensity CI', unit='kg CO$_2$e t$^{-1}$ MPa$^{-1}$', band='design range', par='+ Pareto and\n   feasibility screening',
            xb='Total binder content (%)', yits='ITS (MPa)', minits='DNIT minimum', xr='RAP content (%)',
            cb='Median CI (kg CO$_2$e t$^{-1}$ MPa$^{-1}$)'),
 'pt': dict(inp='Entradas (exemplos)', out='Saída', a='(a) RTCD, 50/6,0 (MPa)', b='(b) Preço do ligante (mil R$/t)', c='(c) Vazios, 50/6,0 (%)',
            d='(d) Intensidade de carbono CI', unit='kg CO$_2$e t$^{-1}$ MPa$^{-1}$', band='faixa de projeto', par='+ triagens de Pareto\n   e de viabilidade',
            xb='Teor de ligante total (%)', yits='RTCD (MPa)', minits='Mínimo DNIT', xr='Teor de RAP (%)',
            cb='CI mediana (kg CO$_2$e t$^{-1}$ MPa$^{-1}$)')}

def fig1(L):
    T = TXT[L]; plt.rcParams['font.size'] = 7
    its = np.load(os.path.join(RES, 'baseline_ITS_50_6.npy')); vv = np.load(os.path.join(RES, 'baseline_VV_50_6.npy'))
    pb = np.load(os.path.join(RES, 'example_binder_price.npy')); CI = np.load(os.path.join(RES, 'baseline_CI.npy'))
    fig = plt.figure(figsize=(80 / 25.4, 62 / 25.4), dpi=300)
    def ax_at(x, y, w, h, title):
        a = fig.add_axes([x, y, w, h]); a.spines[['top', 'right', 'left']].set_visible(False); a.set_yticks([])
        a.tick_params(labelsize=6.3, pad=1); a.set_title(title, fontsize=6.5, loc='left', pad=1.5); return a
    g = '#8c8c8c'
    fig.text(0.03, 0.94, T['inp'], weight='bold')
    a = ax_at(0.04, 0.70, 0.30, 0.14, T['a']); a.hist(its, bins=40, color=g, lw=0); a.set_xticks([1.4, 1.6, 1.8]); a.set_xlim(1.35, 1.85)
    a.xaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt(v)))
    a = ax_at(0.04, 0.40, 0.30, 0.14, T['b']); a.hist(pb / 1000, bins=25, color=g, lw=0); a.set_xticks([4, 5, 6])
    a.xaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt(v, 0)))
    a = ax_at(0.04, 0.10, 0.30, 0.14, T['c']); a.axvspan(3, 5, color='#e5f5e0', lw=0); a.hist(vv, bins=40, color=g, lw=0)
    a.set_xlim(2, 8); a.set_xticks([3, 5, 7]); a.text(3.1, a.get_ylim()[1] * 0.8, '3–5%', ha='left', fontsize=5.5, color='#31a354')
    bx = fig.add_axes([0, 0, 1, 1], facecolor='none'); bx.axis('off'); bx.set_xlim(0, 1); bx.set_ylim(0, 1)
    bx.add_patch(Rectangle((0.405, 0.42), 0.16, 0.18, fill=False, lw=0.6, ec='k'))
    bx.text(0.485, 0.535, 'Monte Carlo', ha='center', va='center', fontsize=6.8)
    bx.text(0.485, 0.475, 'N = 20 000', ha='center', va='center', fontsize=6.3)
    for y in (0.77, 0.47, 0.17):
        bx.add_patch(FancyArrowPatch((0.355, y), (0.403, 0.51 + (y - 0.47) * 0.2), arrowstyle='-|>', mutation_scale=5, lw=0.5, color='k'))
    bx.add_patch(FancyArrowPatch((0.567, 0.51), (0.615, 0.51), arrowstyle='-|>', mutation_scale=5, lw=0.5, color='k'))
    fig.text(0.63, 0.94, T['out'], weight='bold')
    a = ax_at(0.63, 0.30, 0.35, 0.52, T['d']); bins = np.linspace(14, 62, 50)
    a.hist(CI[:, 0], bins=bins, color=COL[20], lw=0, label='20/6,0'); a.hist(CI[:, 1], bins=bins, color=COL[50], lw=0, label='50/6,0')
    a.set_xticks([20, 30, 40, 50, 60]); a.legend(fontsize=6, frameon=False, loc='upper right', handlelength=0.8, borderaxespad=0.2)
    a.text(0.0, -0.2, T['unit'], transform=a.transAxes, fontsize=6.2)
    fig.text(0.63, 0.04, T['par'], fontsize=6.3)
    fig.savefig(os.path.join(FIG, f'fig1_{L}.png'), dpi=300); plt.close(); plt.rcParams['font.size'] = 8

def fig2(L):
    T = TXT[L]
    mse = (D.its_mpa_sd ** 2).mean(); hw = stats.t.ppf(0.975, 40) * np.sqrt(mse / 3)
    fig, ax = plt.subplots(figsize=(80 / 25.4, 58 / 25.4), dpi=300)
    for i, r in enumerate((20, 30, 40, 50)):
        s = D[D.rap_pct == r]; x = s.binder_pct.values + (i - 1.5) * 0.04
        ax.errorbar(x, s.its_mpa_mean, yerr=hw, marker=MK[r], ms=3.5, lw=0.9, capsize=1.8, color=COL[r], label=f'{r}% RAP')
    ax.axhline(0.65, ls='--', lw=0.7, color='#a50f15'); ax.text(4.42, 0.68, T['minits'] + ' (0,65 MPa)', fontsize=6.5, color='#a50f15')
    ax.set_xlabel(T['xb']); ax.set_ylabel(T['yits']); ax.set_xticks([4.5, 5.0, 5.5, 6.0, 6.5]); ax.set_ylim(0.5, 2.0)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt(v))); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt(v)))
    ax.legend(ncol=4, fontsize=6.5, loc='upper center', frameon=False, handlelength=1.2, columnspacing=0.8)
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(pad=0.3); fig.savefig(os.path.join(FIG, f'fig2_{L}.png'), dpi=300); plt.close()

def fig3(L):
    T = TXT[L]; R = [20, 30, 40, 50]; B = [4.5, 5.0, 5.5, 6.0, 6.5]
    rows = {(int(r['rap']), r['binder']): r for r in base['rows']}
    M = np.array([[rows[(r, b)]['ci'][1] for r in R] for b in B]); F = np.array([[rows[(r, b)]['p_feas'] for r in R] for b in B])
    fig, ax = plt.subplots(figsize=(80 / 25.4, 64 / 25.4), dpi=300)
    im = ax.imshow(M, cmap='Blues', aspect='auto', origin='lower', vmin=15, vmax=60)
    for i in range(5):
        for j in range(4):
            lab = fmt(M[i, j]) + ('*' if F[i, j] >= 0.40 else '')
            ax.text(j, i, lab, ha='center', va='center', fontsize=8.5, color='white' if M[i, j] > 44 else 'black')
    ax.set_xticks(range(4)); ax.set_xticklabels(R); ax.set_yticks(range(5)); ax.set_yticklabels([fmt(b) for b in B])
    ax.set_xlabel(T['xr']); ax.set_ylabel(T['xb']); ax.tick_params(length=0)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.set_xticks(np.arange(-0.5, 4, 1), minor=True); ax.set_yticks(np.arange(-0.5, 5, 1), minor=True)
    ax.grid(which='minor', color='white', lw=1.2); ax.tick_params(which='minor', length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.set_label(T['cb'], fontsize=6.5); cb.ax.tick_params(labelsize=6.5); cb.outline.set_linewidth(0.4)
    fig.tight_layout(pad=0.3); fig.savefig(os.path.join(FIG, f'fig3_{L}.png'), dpi=300); plt.close()

if __name__ == '__main__':
    for L in ('en', 'pt'):
        fig1(L); fig2(L); fig3(L)
