"""Figures for G2-b from runs/g2b_results.json (no FIREWALL runs). Writes figs/g2b_k1.png and figs/g2b_oat.png."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *

R = json.loads((RUNS / 'g2b_results.json').read_text())
FIGS = CODE / 'figs'
FIGS.mkdir(exist_ok=True)
BLUE, ORANGE, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
A_EVT = 100.0          
FLOOR = 1.0            
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})


def style(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.axhline(A_EVT, color=INK2, lw=1, ls='--', zorder=1)


# figure 1: melted area vs deposited energy 
E_nom, k1s = R['E_nom_MJ'], R['k1_star']
E = np.array(R['k1']['grid']) * E_nom
A = np.array([r['A_cm2'] for r in R['k1']['res']])
fig, ax = plt.subplots(figsize=(6, 3.6))
style(ax)
ax.plot(E, np.maximum(A, FLOOR), color=BLUE, lw=2, marker='o', ms=4)
ax.set_yscale('log')
ax.set_ylim(FLOOR * 0.8, A.max() * 2)
ax.axvline(E_nom, color=INK2, lw=1, ls=':')
ax.text(E_nom, A.max() * 1.4, ' J2 nominal\n %.1f MJ' % E_nom, color=INK2, va='top', fontsize=8)
if k1s == k1s:
    ax.axvline(k1s * E_nom, color=INK, lw=1)
    ax.text(k1s * E_nom, FLOOR * 1.3, ' melt threshold\n %.1f MJ' % (k1s * E_nom), color=INK, fontsize=8)
ax.text(E.max(), A_EVT * 0.75, 'melt event: 100 cm2', color=INK2, fontsize=8, ha='right', va='top')
ax.set_xlabel('runaway-electron energy deposited on the wall [MJ]  (J2 geometry, other inputs nominal)')
ax.set_ylabel('melted area [cm2]  (0 drawn at 1)')
ax.set_title('Melted first-wall area vs deposited energy', loc='left', color=INK)
fig.tight_layout()
fig.savefig(FIGS / 'g2b_k1.png', dpi=200)

# figure 2: one-at-a-time sweeps, two energy levels 
panels = [('k2', 'electron mean energy T [MeV]', 'linear'), ('k3', 'incidence-angle factor', 'linear'),
          ('k4', 'pulse duration [ms]', 'log'), ('k5', 'initial wall temperature [K]', 'linear'),
          ('k6k', 'conductivity factor', 'linear'), ('k6c', 'heat-capacity factor', 'linear'),
          ('k7a', 'model error: source factor', 'linear'), ('k7b', 'model error: near-surface F', 'linear')]
titles = {'k2': 'K2 spectrum', 'k3': 'K3 angles', 'k4': 'K4 duration', 'k5': 'K5 start temperature',
          'k6k': 'K6k conductivity', 'k6c': 'K6c heat capacity', 'k7a': 'K7a source error', 'k7b': 'K7b near-surface error'}
nominal_x = {'k3': 1.0, 'k4': 0.239, 'k5': 300.0, 'k6k': 1.0, 'k6c': 1.0, 'k7a': 1.0, 'k7b': 1.0}
levels = list(R['k2'].keys())
colors = dict(zip(levels, (BLUE, ORANGE)))
fig, axes = plt.subplots(2, 4, figsize=(12, 5.6), sharey=True)
for ax, (key, xlabel, scale) in zip(axes.flat, panels):
    style(ax)
    for lev in levels:
        vals, res = R[key][lev]['values'], R[key][lev]['res']
        pts = [(v, r['A_cm2']) for v, r in zip(vals, res) if v is not None and not (key == 'k3' and v == 0.3)]
        x = np.array([p[0] for p in pts], dtype=float)
        if key == 'k4':
            x = x * 0.239                                    
        y = np.maximum([p[1] for p in pts], FLOOR)
        ax.plot(x, y, color=colors[lev], lw=2, marker='o', ms=4, label=lev)
        if key == 'k2':
            mono = [r['A_cm2'] for v, r in zip(vals, res) if v is None][0]
            ax.plot([26], [max(mono, FLOOR)], marker='o', ms=6, mfc='white', mec=colors[lev], mew=1.5, ls='none')
            two = R['k2_2MeV'][lev]['A_cm2']
            ax.plot([2], [max(two, FLOOR)], marker='D', ms=5, color=colors[lev], ls='none')
            ax.annotate('2 MeV (flagged)' if lev == levels[0] else '', (2, max(two, FLOOR)), xytext=(6, 0),
                        textcoords='offset points', va='center', fontsize=7, color=INK2)
            ax.annotate('J2 mono' if lev == levels[0] else '', (26, max(mono, FLOOR)), xytext=(0, 8),
                        textcoords='offset points', ha='center', fontsize=7, color=INK2)
        if key == 'k3':
            r03 = [r['A_cm2'] for v, r in zip(vals, res) if v == 0.3][0]
            ax.plot([0.3], [max(r03, FLOOR)], marker='o', ms=5, mfc='white', mec=colors[lev], mew=1.2, ls='none')
    if key != 'k2':
        ax.axvline(nominal_x[key], color=INK2, lw=1, ls=':')
    ax.set_xscale(scale)
    ax.set_yscale('log')
    ax.set_xlabel(xlabel, fontsize=8)
    ax.set_title(titles[key], loc='left', fontsize=9, color=INK)
for ax in axes[:, 0]:
    ax.set_ylabel('melted area [cm2]  (0 drawn at 1)')
axes[0, 0].set_ylim(FLOOR * 0.8, None)
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, [f'energy {x}' for x in l], loc='upper right', ncol=2, frameon=False, fontsize=8)
fig.suptitle('One-at-a-time sweeps: dashed line = melt event (100 cm2), dotted = nominal; hollow = reference/robustness points',
             x=0.01, ha='left', fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(FIGS / 'g2b_oat.png', dpi=200)
print('wrote', FIGS / 'g2b_k1.png', 'and', FIGS / 'g2b_oat.png')
