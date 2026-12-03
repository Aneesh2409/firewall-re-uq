"""G2-c: melt-threshold energy E* (deposited energy at which melted area reaches 100 cm2) for every oat
knob value, along with tornado chart.
Results: runs/g2c_results.json; figures drawn by fig_g2c.py (figs/g2c_tornado.png, figs/g2c_estar.png)."""
import json
from knobs import *

b = Base()
E_nom = float(np.sum(b.P['w'][b.hit] * b.E0[b.hit]) * MEV_TO_J / 1e6)
print(f'melt event threshold {A_EVENT*1e4:.0f} cm2, J2 deposited energy {E_nom:.2f} MJ, threads {NCPU}')
t0 = time.time()
k0, n0 = find_k1star({}, b)
E0 = k0 * E_nom
print(f'nominal: K1* = {k0:.4f}  ->  E* = {E0:.2f} MJ   ({n0} runs)\n')

sweeps = {'k2': [10.0, 12.0, 14.0, 16.0, 18.0, 20.0],
          'k3': [0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0, 2.5],
          'k4': [float(x) for x in np.geomspace(1.0, 400.0, 7)],
          'k5': [300.0, 375.0, 450.0, 525.0, 600.0],
          'k6k': [0.95, 0.975, 1.0, 1.025, 1.05],
          'k6c': [0.95, 0.975, 1.0, 1.025, 1.05],
          'k7a': [0.8, 0.9, 1.0, 1.1, 1.2],
          'k7b': [float(x) for x in np.r_[np.geomspace(1 / 1.5, 1.0, 4), 1.1, 1.2]]}
extras = {'k3 x0.3 (robustness)': {'k3': 0.3}, 'k2 T = 2 MeV (flagged)': {'k2': 2.0}}
label = {'k2': 'K2 spectrum, T 10-20 MeV', 'k3': 'K3 angles x0.5-2.5', 'k4': 'K4 duration 0.24-96 ms',
         'k5': 'K5 start temperature 300-600 K', 'k6k': 'K6k conductivity +-5%', 'k6c': 'K6c heat capacity +-5%',
         'k7a': 'K7a source error 0.8-1.2', 'k7b': 'K7b near-surface error F 0.67-1.2'}
unit = {'k2': 'T={:g}', 'k3': 'x{:g}', 'k4': '{:.3g} ms', 'k5': '{:g} K', 'k6k': '{:g}', 'k6c': '{:g}', 'k7a': '{:g}', 'k7b': 'F={:.2f}'}

out = {'E_nom_MJ': E_nom, 'A_event_cm2': A_EVENT * 1e4, 'nominal': {'k1_star': k0, 'E_star_MJ': E0}, 'sweeps': {}, 'extras': {}}
print(f'{"knob":6s} {"value":>10s} {"E* [MJ]":>8s} {"E*/E*nom":>8s} {"runs":>5s}')
for key, vals in sweeps.items():
    guess, rows = k0, []
    for x in vals:
        k, n = (k0, 0) if (key not in ('k2',) and x == NOMINAL[key]) else find_k1star({key: x}, b, guess=guess)
        if k == k:
            guess = k
        rows.append({'value': x, 'E_star_MJ': k * E_nom, 'ratio': k / k0, 'runs': n})
        shown = x * 0.239 if key == 'k4' else x
        print(f'{key:6s} {shown:10.4g} {k * E_nom:8.2f} {k / k0:8.3f} {n:5d}')
    out['sweeps'][key] = rows
for name, kn in extras.items():
    k, n = find_k1star(kn, b, guess=k0)
    out['extras'][name] = {'E_star_MJ': k * E_nom, 'ratio': k / k0, 'runs': n}
    print(f'{name:28s} E* = {k * E_nom:.2f} MJ  ({k / k0:.3f} x nominal, {n} runs)')
print(f'\nK7a check (must be ~1/k7a since K7a scales energy exactly like K1): ' +
      '  '.join(f'{r["value"]:g}: {r["ratio"]:.3f} vs {1 / r["value"]:.3f}' for r in out['sweeps']['k7a']))

# tornado table
tor = []
for key, rows in out['sweeps'].items():
    e = np.array([r['E_star_MJ'] for r in rows])
    tor.append({'key': key, 'label': label[key], 'lo_val': rows[0]['value'], 'hi_val': rows[-1]['value'],
                'E_lo': rows[0]['E_star_MJ'], 'E_hi': rows[-1]['E_star_MJ'], 'span': float(np.nanmax(e) / np.nanmin(e))})
r3 = {r['value']: r['E_star_MJ'] for r in out['sweeps']['k3']}
tor.append({'key': 'k3n', 'label': 'K3 angles x0.5-2 (narrower)', 'lo_val': 0.5, 'hi_val': 2.0,
            'E_lo': r3[0.5], 'E_hi': r3[2.0], 'span': max(r3[0.5], r3[2.0]) / min(r3[0.5], r3[2.0])})
tor.sort(key=lambda t: t['span'])
out['tornado'] = tor
print(f'\n{"tornado (sorted by span)":40s} {"E* at low end":>14s} {"E* at high end":>15s} {"span":>6s}')
for t in tor[::-1]:
    print(f'{t["label"]:40s} {t["E_lo"]:10.2f} MJ {t["E_hi"]:11.2f} MJ {t["span"]:6.2f}x')
(RUNS / 'g2c_results.json').write_text(json.dumps(out, indent=1, default=float))
print(f'\ntotal time {(time.time() - t0) / 60:.1f} min')

sh(f'{sys.executable} {CODE / "fig_g2c.py"}', quiet=False)
