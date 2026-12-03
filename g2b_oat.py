"""
G2-b: one-at-a-time knob sweeps on the 3538-triangle subset.
"""
import json
from scipy.stats import spearmanr
from knobs import *

b = Base()
E_nom = float(np.sum(b.P['w'][b.hit] * b.E0[b.hit]) * MEV_TO_J / 1e6)
print(f'subset {len(b.sub)} triangles, nominal deposited energy {E_nom:.2f} MJ, threads {NCPU}')

res0, r0 = run_case({}, b)
ref = load_run(RUNS / 'nominal_sub1000.h5')
dmax = float(np.max(np.abs(r0['surf_temp'] - ref['surf_temp'])))
same = dmax < 1e-6          
print(f'knobs nominal -> matches port-check run: {same} (max diff {dmax:.1e} K)   ({res0["n_melt"]} melting, {res0["A_cm2"]:.0f} cm2, '
      f'onset at 100 cm2 {res0["t100_ms"]*1e3:.1f} us, spike-only {res0["n_spike"]} ({res0["A_spike_cm2"]:.1f} cm2), {res0["runtime"]:.1f} s)')
assert same, 'hooks changed the nominal result - stop'


def row(label, res):
    t = f'{res["t100_ms"]:9.4f}' if not np.isnan(res['t100_ms']) else '        -'
    extra = '   '.join(f'{k} {v:.3f}' for k, v in res.items() if k.startswith(('energy share', 'markers below')))
    return (f'{label:>10s} {res["Tcap_K"]:8.1f} {res["A_cm2"]:10.1f} {"yes" if res["event"] else "no":>5s} {t} '
            f'{res["n_melt"]:6d} {res["n_spike"]:6d} {res["A_spike_cm2"]:8.1f}   {extra}')


HEAD = f'{"value":>10s} {"Tcap [K]":>8s} {"A [cm2]":>10s} {"event":>5s} {"t100 [ms]":>9s} {"n_melt":>6s} {"spike":>6s} {"A_spike":>8s}'
results = {'E_nom_MJ': E_nom, 'nominal': res0}

# K1 sweep
k1_grid = np.geomspace(0.05, 2.0, 25)
print(f'\n== K1 (deposited energy, x nominal) ==\n{HEAD}   E [MJ]')
k1_res = []
for x in k1_grid:
    res, _ = run_case({'k1': float(x)}, b)
    k1_res.append(res)
    print(row(f'{x:.3f}', res) + f'   {x * E_nom:.2f}')
A = np.array([r['A_cm2'] for r in k1_res]) / 1e4
results['k1'] = {'grid': k1_grid.tolist(), 'res': k1_res}
if A[0] >= A_EVENT or A[-1] < A_EVENT:
    k1_star = np.nan
    print('NO TRANSITION inside 0.05-2x: G2 FAILS')
else:
    i = int(np.argmax(A >= A_EVENT))
    lo, hi = np.log(k1_grid[i - 1]), np.log(k1_grid[i])
    k1_star = float(np.exp(lo + (A_EVENT - A[i - 1]) / (A[i] - A[i - 1]) * (hi - lo)))
    print(f'transition (melted area reaches 100 cm2): K1* = {k1_star:.3f} x nominal = {k1_star * E_nom:.2f} MJ')
results['k1_star'] = k1_star

# OAT sweeps at K1 = 1 and K1 = K1*
sweeps = {'k2': [None, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0],           
          'k3': [0.3, 0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0, 2.5],        
          'k4': [float(x) for x in np.geomspace(1.0, 400.0, 7)],
          'k5': [300.0, 375.0, 450.0, 525.0, 600.0],
          'k6k': [0.95, 0.975, 1.0, 1.025, 1.05],
          'k6c': [0.95, 0.975, 1.0, 1.025, 1.05],
          'k7a': [0.8, 0.9, 1.0, 1.1, 1.2],
          'k7b': [float(x) for x in np.r_[np.geomspace(1 / 1.5, 1.0, 4), 1.1, 1.2]]}
names = {'k2': 'K2 spectrum: electron mean T [MeV] (- = J2 mono 26)', 'k3': 'K3 angle factor',
         'k4': 'K4 stretch s (pulse = s x 0.24 ms)', 'k5': 'K5 T_ini [K]', 'k6k': 'K6k conductivity factor',
         'k6c': 'K6c heat-capacity factor', 'k7a': 'K7a source factor', 'k7b': 'K7b near-surface F (lambda 50 um)'}
levels = {'K1=1': 1.0} if np.isnan(k1_star) else {'K1=1': 1.0, f'K1*={k1_star:.3f}': k1_star}
verdict = {}
for key, vals in sweeps.items():
    results[key] = {}
    for lev, k1 in levels.items():
        print(f'\n== {names[key]}   at {lev} ==\n{HEAD}')
        out = []
        for x in vals:
            res, _ = run_case({'k1': k1, key: x}, b)
            out.append(res)
            print(row('-' if x is None else f'{x:.4g}', res))
        results[key][lev] = {'values': vals, 'res': out}
        keep = [i for i, x in enumerate(vals) if x is not None and not (key == 'k3' and x == 0.3)]
        xs = [vals[i] for i in keep]
        parts = []
        for metric, tol, tag in (('A_cm2', 0.01, 'area'), ('Tcap_K', 1e-4, 'heat')):
            ys = [out[i][metric] for i in keep]
            if max(ys) - min(ys) <= tol * max(max(ys), 1.0):
                parts.append(f'{tag} FLAT')
            else:
                rho = spearmanr(xs, ys)[0]
                ok = np.sign(rho) == EXPECTED_SIGN[key] and abs(rho) > 0.5
                parts.append(f'{tag} {"OK" if ok else "CHECK"} ({rho:+.2f})')
        v = '   '.join(parts)
        verdict[(key, lev)] = v

# 2 MeV scenario
print(f'\n== flagged scenario: exponential spectrum, electron mean 2 MeV ==\n{HEAD}')
results['k2_2MeV'] = {}
for lev, k1 in levels.items():
    res, _ = run_case({'k1': k1, 'k2': 2.0}, b)
    results['k2_2MeV'][lev] = res
    print(row(lev, res))

print('\n== direction check: rank correlation of melted area and of mean capped peak T with the knob ==')
for (key, lev), v in verdict.items():
    print(f'  {key:4s} at {lev:12s} expected {"+" if EXPECTED_SIGN[key] > 0 else "-"}  ->  {v}')
results['verdict'] = {f'{k}|{l}': v for (k, l), v in verdict.items()}
(RUNS / 'g2b_results.json').write_text(json.dumps(results, indent=1, default=float))
g2 = not np.isnan(k1_star)
print(f'\nG2 (transition inside the K1 range): {"PASS" if g2 else "FAIL"}   '
      f'direction checks needing a look: {sum("CHECK" in v for v in verdict.values())} of {len(verdict)}')
