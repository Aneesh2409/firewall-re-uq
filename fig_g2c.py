"""Figures for G2-c from runs/g2c_results.json (no FIREWALL runs): figs/g2c_tornado.png and figs/g2c_estar.png."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from common import *

out = json.loads((RUNS / 'g2c_results.json').read_text())
E0 = out['nominal']['E_star_MJ']
S = out['sweeps']
FIGS = CODE / 'figs'
FIGS.mkdir(exist_ok=True)
BLUE, ORANGE, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
label = {'k2': 'K2 spectrum, T 10-20 MeV', 'k3': 'K3 angles x0.5-2.5', 'k4': 'K4 duration 0.24-96 ms',
         'k5': 'K5 start temperature 300-600 K', 'k6k': 'K6k conductivity +-5%', 'k6c': 'K6c heat capacity +-5%',
         'k7a': 'K7a source error 0.8-1.2', 'k7b': 'K7b near-surface error F 0.67-1.2', 'k3n': 'K3 angles x0.5-2 (narrower)'}
unit = {'k2': 'T={:g}', 'k3': 'x{:g}', 'k3n': 'x{:g}', 'k4': '{:.3g} ms', 'k5': '{:g} K', 'k6k': '{:g}', 'k6c': '{:g}',
        'k7a': '{:g}', 'k7b': 'F={:.2f}'}


def nice_ticks(lo, hi):
    base = np.array([1, 1.5, 2, 3, 4, 5, 6, 8])
    cand = np.concatenate([base * 10.0**k for k in range(-4, 4)])
    t = cand[(cand >= lo) & (cand <= hi)]
    return t if len(t) <= 9 else t[::2]


# tornado rows from the sweeps: E* at each end of the range, span = max/min over all sweep points
tor = []
for key, rows in S.items():
    e = np.array([r['E_star_MJ'] for r in rows])
    tor.append(dict(key=key, lo_val=rows[0]['value'], hi_val=rows[-1]['value'], E_lo=rows[0]['E_star_MJ'],
                    E_hi=rows[-1]['E_star_MJ'], span=float(np.nanmax(e) / np.nanmin(e))))
r3 = {r['value']: r['E_star_MJ'] for r in S['k3']}
tor.append(dict(key='k3n', lo_val=0.5, hi_val=2.0, E_lo=r3[0.5], E_hi=r3[2.0], span=max(r3[0.5], r3[2.0]) / min(r3[0.5], r3[2.0])))
tor.sort(key=lambda t: t['span'])

fig, ax = plt.subplots(figsize=(8, 4.8))
for i, t in enumerate(tor):
    segs = sorted([(t['E_lo'], BLUE, t['lo_val']), (t['E_hi'], ORANGE, t['hi_val'])], key=lambda s: -abs(np.log(s[0] / E0)))
    for e, c, v in segs:                                  # longer segment first so the shorter stays visible
        ax.barh(i, e - E0, left=E0, height=0.6, color=c, alpha=0.55 if t['key'] == 'k3n' else 1.0)
    big = [sg for sg in segs if abs(np.log(sg[0] / E0)) > 0.01]       # label only ends that visibly move
    same_side = len(big) == 2 and (big[0][0] > E0) == (big[1][0] > E0)
    for j, (e, c, v) in enumerate(big):
        txt = unit[t['key']].format(v * 0.239 if t['key'] == 'k4' else v)
        right = e > E0
        if same_side and j == 1:                          # shorter segment on the same side: label it across the axis
            ax.annotate(txt, (E0, i), xytext=(-4 if right else 4, 0), textcoords='offset points',
                        ha='right' if right else 'left', va='center', fontsize=7, color=INK2)
        else:
            ax.annotate(txt, (e, i), xytext=(3 if right else -3, 0), textcoords='offset points',
                        ha='left' if right else 'right', va='center', fontsize=7, color=INK2)
ax.axvline(E0, color=INK, lw=1)
ax.set_yticks(range(len(tor)))
ax.set_yticklabels([label[t['key']] for t in tor])
ax.set_xscale('log')
allE = [x for t in tor for x in (t['E_lo'], t['E_hi'])] + [E0]
lo_x, hi_x = min(allE) / 1.25, max(allE) * 1.35
ax.set_xlim(lo_x, hi_x)
ticks = nice_ticks(lo_x, hi_x)
ax.set_xticks(ticks)
ax.set_xticklabels([f'{v:g}' for v in ticks])
ax.minorticks_off()
ax.grid(True, axis='x', color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.set_xlabel(f'melt-threshold energy E* [MJ], log scale  (energy at which 100 cm2 melts; nominal {E0:.2g} MJ)')
ax.legend(handles=[Patch(color=BLUE, label='input at low end of range'), Patch(color=ORANGE, label='input at high end of range')],
          loc='lower right', frameon=False, fontsize=8)
two = out['extras']['k2 T = 2 MeV (flagged)']['E_star_MJ']
ax.set_title(f'How far each input moves the melt threshold (one at a time, others nominal)\n'
             f'not shown: flagged 2 MeV spectrum, E* = {two:.2g} MJ ({two / E0:.2f} x nominal)', loc='left', fontsize=9, color=INK)
fig.tight_layout()
fig.savefig(FIGS / 'g2c_tornado.png', dpi=200)

fig, axes = plt.subplots(2, 4, figsize=(12, 5.6), sharey=True)
for ax, key in zip(axes.flat, ('k2', 'k3', 'k4', 'k5', 'k6k', 'k6c', 'k7a', 'k7b')):
    rows = S[key]
    x = np.array([r['value'] for r in rows]) * (0.239 if key == 'k4' else 1.0)
    ax.plot(x, [r['E_star_MJ'] for r in rows], color=BLUE, lw=2, marker='o', ms=4)
    ax.axhline(E0, color=INK2, lw=1, ls='--')
    if key == 'k2':
        ax.plot([26], [E0], marker='o', ms=6, mfc='white', mec=BLUE, mew=1.5, ls='none')
        ax.annotate('J2 mono', (26, E0), xytext=(0, 7), textcoords='offset points', ha='center', fontsize=7, color=INK2)
    if key == 'k4':
        ax.set_xscale('log')
        ax.set_xlabel('pulse duration [ms]', fontsize=8)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title(label[key], loc='left', fontsize=9, color=INK)
for ax in axes[:, 0]:
    ax.set_ylabel('E* [MJ]')
fig.suptitle('Melt-threshold energy vs each input (others nominal); dashed = nominal E*', x=0.01, ha='left', fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(FIGS / 'g2c_estar.png', dpi=200)
print('wrote', FIGS / 'g2c_tornado.png', 'and', FIGS / 'g2c_estar.png')
