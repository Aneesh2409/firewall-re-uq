"""G4 robustness: surrogate of ln E* fitted to the 1280 Sobol searches, used to
recompute Sobol indices and the fragility curve under narrower input ranges, along with the summary of g4_runs.py.

Usage:  python g4_reweight.py [--test]     (--test reads the g4_test log, results meaningless)
Outputs: runs/g4_summary.json, figs/g4_robustness.png"""
import argparse
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from numpy.polynomial import legendre
from common import *
from design import KEYS, NAMES, RANGES, D, to_unit, to_value, load_sobol

ap = argparse.ArgumentParser()
ap.add_argument('--test', action='store_true')
TEST = ap.parse_args().test
TAG = 'g4_test' if TEST else 'g4'
rng = np.random.default_rng(0)
H = [k for k in KEYS if k != 'k7a']          
DEG = 4

# Data
sob, N = load_sobol()
recs = [r for r in sob.values() if r['E_star_MJ'] == r['E_star_MJ']]
X = np.array([[r['knobs'][k] for k in KEYS] for r in recs])
y = np.log([r['E_star_MJ'] for r in recs])
E_nom = recs[0]['E_star_MJ'] / recs[0]['k1_star']
summ = json.loads((RUNS / 'sobol_summary.json').read_text())
print(f'surrogate data: {len(y)} Sobol searches (N = {N}), J2 deposited energy {E_nom:.2f} MJ')


def features(V, ranges=RANGES):
    """V: values (n x 8) in KEYS order -> design matrix for h (k7a excluded)"""
    Z = {k: 2 * to_unit(k, V[:, KEYS.index(k)], ranges) - 1 for k in H}
    cols, names = [np.ones(len(V))], ['1']
    for k in H:
        for d in range(1, DEG + 1):
            c = np.zeros(d + 1); c[d] = 1
            cols.append(legendre.legval(Z[k], c)); names.append(f'{k}^{d}')
    for i, a in enumerate(H):
        for bb in H[i + 1:]:
            cols.append(Z[a] * Z[bb]); names.append(f'{a}*{bb}')
    return np.column_stack(cols), names


def fit(Phi, t):
    return np.linalg.solve(Phi.T @ Phi + 1e-8 * np.eye(Phi.shape[1]), Phi.T @ t)


t = y + np.log(X[:, KEYS.index('k7a')])           
Phi, cname = features(X)
beta = fit(Phi, t)
folds = rng.permutation(len(t)) % 10
pred_cv = np.empty_like(t)
for f in range(10):
    tr = folds != f
    pred_cv[~tr] = Phi[~tr] @ fit(Phi[tr], t[tr])
rmse = float(np.sqrt(np.mean((pred_cv - t)**2)))
r2 = 1 - np.mean((pred_cv - t)**2) / np.var(t)
print(f'surrogate: {Phi.shape[1]} terms, 10-fold CV R2 = {r2:.4f}, residual sd = {rmse:.4f} in ln E* '
      f'(= {np.exp(rmse) - 1:.1%} in E*; total sd of ln E* = {np.std(y):.3f})')


def sample(spec, n):
    R = dict(RANGES, **spec)
    U = rng.random((n, D))
    return np.column_stack([[to_value(k, x, R) for x in U[:, i]] for i, k in enumerate(KEYS)]), R


def h_of(V, scale=None):
    P, _ = features(V)
    bb = beta.copy()
    if scale:                                       
        key, s = scale
        bb[[i for i, n in enumerate(cname) if key in n]] *= s
    return P @ bb


def lnE(V, scale=None):
    return h_of(V, scale) - np.log(V[:, KEYS.index('k7a')])


def check_inside(spec):
    for k, (lo, hi, _) in spec.items():
        if k == 'k7a':
            continue
        assert RANGES[k][0] - 1e-12 <= lo and hi <= RANGES[k][1] + 1e-12, f'{k} range {lo}-{hi} outside the sampled range'


def sobol_surrogate(spec, M=2**14, scale=None):
    """Saltelli pick-freeze on the surrogate (mean function); returns S, ST, Var(pred), residual share"""
    check_inside(spec)
    A, _ = sample(spec, M)
    B, _ = sample(spec, M)
    fA, fB = lnE(A, scale), lnE(B, scale)
    mu = np.mean(np.r_[fA, fB])
    fA, fB = fA - mu, fB - mu
    var = np.var(np.r_[fA, fB], ddof=1)
    S, ST = np.zeros(D), np.zeros(D)
    for i in range(D):
        ABi = A.copy()
        ABi[:, i] = B[:, i]
        fAB = lnE(ABi, scale) - mu
        S[i] = np.mean(fB * (fAB - fA)) / var
        ST[i] = 0.5 * np.mean((fA - fAB)**2) / var
    return S, ST, var, rmse**2 / (var + rmse**2)


def frag(spec, M=200_000, scale=None):
    check_inside(spec)
    V, _ = sample(spec, M)
    E = np.exp(lnE(V, scale) + rng.normal(0, rmse, M))
    return E, {q: float(np.quantile(E, q)) for q in (0.05, 0.5, 0.95)}


# Validation against direct Sobol run
S0, ST0, var0, res0 = sobol_surrogate({})
E0s, q0 = frag({})
print(f'\nvalidation (surrogate at the original ranges vs the direct Saltelli result):')
print(f'{"input":32s} {"S surrogate":>11s} {"S direct [95%]":>22s} {"ST surrogate":>12s} {"ST direct [95%]":>22s}')
ok_val = True
for i, k in enumerate(KEYS):
    s_in = summ['S_ci'][0][i] - 0.02 <= S0[i] <= summ['S_ci'][1][i] + 0.02
    st_in = summ['ST_ci'][0][i] - 0.02 <= ST0[i] <= summ['ST_ci'][1][i] + 0.02
    ok_val &= s_in and st_in
    print(f'{NAMES[k]:32s} {S0[i]:11.3f} {summ["S"][i]:8.3f} [{summ["S_ci"][0][i]:5.2f},{summ["S_ci"][1][i]:5.2f}] '
          f'{ST0[i]:12.3f} {summ["ST"][i]:8.3f} [{summ["ST_ci"][0][i]:5.2f},{summ["ST_ci"][1][i]:5.2f}]  {"" if s_in and st_in else "<- outside"}')
print(f'unexplained (residual) share of variance: {res0:.3f}')
for q in (0.05, 0.5, 0.95):
    d = summ['quantiles_MJ'][str(q)]
    print(f'  E at P(melt) = {q:4.0%}: surrogate {q0[q]:6.2f} MJ   direct {d[0]:6.2f} [{d[1]:5.2f}-{d[2]:5.2f}]')
print(f'SURROGATE VALIDATION: {"PASS" if ok_val else "FAIL - range variants below are not trustworthy"}')

# Range variations
F_half = (float(np.exp(-0.258)), float(np.exp(0.035)), True)       
VARIANTS = {'original ranges': {},
            'K3 x0.5-2': {'k3': (0.5, 2.0, False)},
            'K3 log-uniform': {'k3': (0.5, 2.5, True)},
            'K4 0.24-24 ms': {'k4': (1.0, 100.0, True)},
            'K4 0.24-2.4 ms': {'k4': (1.0, 10.0, True)},
            'K2 T 10-15 MeV': {'k2': (10.0, 15.0, False)},
            'model error halved': {'k7a': (0.9, 1.1, False), 'k7b': F_half},
            'K7a +-30%': {'k7a': (0.7, 1.3, False)},
            'K3 0.5-2 + K4 0.24-24 ms + K2 10-15': {'k3': (0.5, 2.0, False), 'k4': (1.0, 100.0, True), 'k2': (10.0, 15.0, False)}}
TOP3 = {'k4', 'k3', 'k2'}
out = {'test': TEST, 'surrogate': {'terms': int(Phi.shape[1]), 'cv_r2': float(r2), 'resid_sd': rmse, 'validated': bool(ok_val)},
       'variants': {}}
print(f'\n{"variant":38s} {"top 3 by ST":28s} {"rule1":>5s} {"K5+K6":>6s} {"rule2":>5s} {"K7":>5s} {"rule3":>5s} '
      f'{"E at 5/50/95% [MJ]":>20s}')
curves = {}
for name, spec in VARIANTS.items():
    S, ST, var, res = sobol_surrogate(spec)
    E, q = frag(spec)
    top3 = [KEYS[i] for i in np.argsort(-ST)[:3]]
    mat = ST[[KEYS.index(k) for k in ('k5', 'k6k', 'k6c')]].sum()
    mod = ST[[KEYS.index(k) for k in ('k7a', 'k7b')]].sum()
    r1, r2_, r3 = set(top3) == TOP3, mat < 0.05, mod < 0.35
    out['variants'][name] = {'S': S.tolist(), 'ST': ST.tolist(), 'resid_share': res, 'quantiles': q, 'rules': [r1, r2_, r3]}
    curves[name] = np.sort(E)
    print(f'{name:38s} {", ".join(top3):28s} {"ok" if r1 else "FAIL":>5s} {mat:6.3f} {"ok" if r2_ else "FAIL":>5s} {mod:5.2f} '
          f'{"ok" if r3 else "FAIL":>5s} {q[0.05]:6.2f} {q[0.5]:6.2f} {q[0.95]:6.2f}')

# Results of g4_runs
LOG = RUNS / f'{TAG}_samples.jsonl'
g4 = {}
if LOG.exists():
    for line in LOG.read_text().splitlines():
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        if 'error' not in r:
            g4[(r['task'], r['id'])] = r
print(f'\n== runs from g4_runs.py ({len(g4)} items in {LOG.name}) ==')
rule4 = []
by = lambda task: [r for (t_, _), r in g4.items() if t_ == task]

A = by('A_dt1e-7')
if A:
    ratio = np.array([r['E_star_MJ'] / sob[(int(r['id']), 'A')]['E_star_MJ'] for r in A])
    print(f'A  dt 1e-7 vs 5e-7 on {len(A)} Sobol points: E* ratio median {np.median(ratio):.4f}, range {ratio.min():.4f}-{ratio.max():.4f}'
          f'  -> 5% melt energy would move ~{(np.median(ratio) - 1):+.1%}')
    rule4.append(('numerics (dt)', abs(np.median(ratio) - 1) < 0.10))
    out['A'] = {'ratios': ratio.tolist()}

frag_area = {}
for task, label in (('B_area10', '10 cm2'), ('B_area1000', '1000 cm2')):
    rs = by(task)
    if not rs:
        continue
    pts = [(int(r['id'][:-1]), r['id'][-1]) for r in rs]
    E_alt = np.array([r['E_star_MJ'] for r in rs])
    E_100 = np.array([sob[p]['E_star_MJ'] for p in pts])
    V = np.array([[r['knobs'][k] for k in KEYS] for r in rs])
    ok = ~np.isnan(E_alt)
    qa = {q: float(np.nanquantile(E_alt, q)) if ok.any() else np.nan for q in (0.05, 0.5, 0.95)}
    qb = {q: float(np.quantile(E_100, q)) for q in (0.05, 0.5, 0.95)}
    print(f'B  melt event = {label}: {len(rs)} points ({(~ok).sum()} unbracketed). E at 5/50/95%: {qa[0.05]:.2f} / {qa[0.5]:.2f} / {qa[0.95]:.2f} MJ'
          f'   (100 cm2 on the same points: {qb[0.05]:.2f} / {qb[0.5]:.2f} / {qb[0.95]:.2f})')
    frag_area.setdefault('100 cm2 (same points)', np.sort(E_100))
    if ok.any():
        frag_area[label] = np.sort(E_alt[ok])
    if ok.sum() < 2 * (1 + DEG * len(H)):
        print(f'   too few points ({ok.sum()}) for main-effect shares')
        out[task] = {'quantiles': qa, 'quantiles_100_same_points': qb}
        continue
    shares = {}
    for lab, EE in ((label, E_alt), ('100 cm2', E_100)):          
        tt = np.log(EE[ok]) + np.log(V[ok, KEYS.index('k7a')])
        P = features(V[ok])[0][:, :1 + DEG * len(H)]
        bb = fit(P, tt)
        parts = {k: P[:, 1 + j * DEG:1 + (j + 1) * DEG] @ bb[1 + j * DEG:1 + (j + 1) * DEG] for j, k in enumerate(H)}
        parts['k7a'] = -np.log(V[ok, KEYS.index('k7a')])
        tot = sum(np.var(v) for v in parts.values())
        shares[lab] = {k: float(np.var(v) / tot) for k, v in parts.items()}
    top3 = sorted(shares[label], key=lambda k: -shares[label][k])[:3]
    print(f'   main-effect shares ({label} | 100 cm2 same points): ' + '  '.join(
          f'{k} {shares[label][k]:.2f}|{shares["100 cm2"][k]:.2f}' for k in sorted(shares[label], key=lambda k: -shares[label][k])[:5])
          + f'   -> top 3 {"unchanged" if set(top3) == TOP3 else "CHANGED: " + ", ".join(top3)}')
    out[task] = {'quantiles': qa, 'quantiles_100_same_points': qb, 'shares': shares, 'top3_ok': set(top3) == TOP3}

D3 = sorted(by('D_k3_T15'), key=lambda r: float(r['id']))
if D3:
    e = [r['E_star_MJ'] for r in D3]
    msg = f'D  K3 sweep at T = 15 MeV: E* {min(e):.2f} - {max(e):.2f} MJ, span {max(e) / min(e):.2f}x'
    if (RUNS / 'g2c_results.json').exists():
        k3m = [r['E_star_MJ'] for r in json.loads((RUNS / 'g2c_results.json').read_text())['sweeps']['k3']]
        msg += f'   (J2 mono, G2-c: span {max(k3m) / min(k3m):.2f}x)'
    print(msg)
    out['D'] = {'values': [float(r['id']) for r in D3], 'E_star_MJ': e}

E1 = by('E1_lambda')
if E1 and (RUNS / 'g2c_results.json').exists():
    k7b50 = {round(r['value'], 4): r['E_star_MJ'] for r in json.loads((RUNS / 'g2c_results.json').read_text())['sweeps']['k7b']}
    lo50, hi50 = k7b50[round(1 / 1.5, 4)], k7b50[1.2]
    for lam in ('20', '100'):
        rs = {round(float(r['id'].split('_')[1]), 4): r['E_star_MJ'] for r in E1 if r['id'].startswith(lam + '_')}
        if round(1 / 1.5, 4) in rs and 1.2 in rs:
            s = np.log(rs[round(1 / 1.5, 4)] / rs[1.2]) / np.log(lo50 / hi50)
            _, qs = frag({}, scale=('k7b', s))
            shift = qs[0.05] / q0[0.05] - 1
            print(f'E1 lambda = {lam} um: K7b effect {s:.2f}x the 50-um effect -> 5% melt energy {qs[0.05]:.2f} MJ ({shift:+.1%})')
            rule4.append((f'lambda {lam} um', abs(shift) < 0.10))
            out[f'E1_{lam}'] = {'scale': float(s), 'q05': qs[0.05]}

E2 = by('E2_fullwall')
for r in E2:
    print(f'E2 full wall at Sobol point {r["id"]} (E* {r["k1"] * E_nom:.1f} MJ, {r["n_tri_run"]} triangles): melting inside subset '
          f'{r["n_melt_in"]} ({r["A_in_cm2"]:.0f} cm2), outside {r["n_melt_out"]} ({r["A_out_cm2"]:.1f} cm2);  '
          f'at 1.1x: outside {r["n_melt_out_x1.1"]}')
if E2:
    rule4.append(('subset (full wall)', all(r['n_melt_out'] == 0 for r in E2)))
print('\nrule 4: ' + ('   '.join(f'{n}: {"ok" if v else "FAIL"}' for n, v in rule4) if rule4 else 'no g4_runs results yet'))
out['rule4'] = {n: bool(v) for n, v in rule4}
(RUNS / f'{TAG}_summary.json').write_text(json.dumps(out, indent=1, default=float))

# Figure
COL = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
fig = plt.figure(figsize=(13, 4.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.25])
ax1, ax2, ax3 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
for c, name in zip(COL, ['original ranges', 'K3 x0.5-2', 'K4 0.24-24 ms', 'K2 T 10-15 MeV', 'K3 0.5-2 + K4 0.24-24 ms + K2 10-15']):
    E = curves[name]
    ax1.plot(E, np.arange(1, len(E) + 1) / len(E), color=c, lw=2 if name == 'original ranges' else 1.4, label=name)
for c, (name, E) in zip(COL, frag_area.items()):
    ax2.step(E, np.arange(1, len(E) + 1) / len(E), where='post', color=c, lw=1.6, label=f'melt event = {name}')
for ax, ttl in ((ax1, '(a) narrower input ranges (surrogate)'), (ax2, '(b) melt-event definition (direct runs)')):
    ax.set_xscale('log')
    ax.axvline(E_nom, color=INK2, lw=1, ls=':')
    ax.set_xlabel('deposited energy [MJ], log scale')
    ax.set_ylim(0, 1.02)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title(ttl, loc='left', fontsize=9, color=INK)
    ax.legend(loc='upper left', frameon=False, fontsize=7)
ax1.set_ylabel('P(melt event)')
names_v = list(VARIANTS)
M = np.array([out['variants'][v]['ST'] for v in names_v]).T
cmap = LinearSegmentedColormap.from_list('seq', ['#ffffff', '#cce3fd', '#84b9f3', '#338ced', '#1b64be'])
ax3.imshow(M, cmap=cmap, vmin=0, vmax=max(0.5, M.max()), aspect='auto')
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        ax3.text(j, i, f'{M[i, j]:.2f}', ha='center', va='center', fontsize=7, color='white' if M[i, j] > 0.3 else INK)
ax3.set_yticks(range(D))
ax3.set_yticklabels([NAMES[k] for k in KEYS], fontsize=8)
ax3.set_xticks(range(len(names_v)))
ax3.set_xticklabels([v.replace(' + ', '+\n') for v in names_v], rotation=60, ha='right', fontsize=7)
ax3.set_title('(c) total-order Sobol index under each range variant', loc='left', fontsize=9, color=INK)
for s in ('top', 'right', 'left', 'bottom'):
    ax3.spines[s].set_visible(False)
fig.suptitle(f'{"TEST - meaningless. " if TEST else ""}G4 robustness of the melt-threshold results '
             f'(surrogate CV R2 = {r2:.3f}; dotted = J2 deposited energy)', x=0.01, ha='left', fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.95))
FIGS = CODE / 'figs'
FIGS.mkdir(exist_ok=True)
fig.savefig(FIGS / f'{TAG}_robustness.png', dpi=200)
print(f'\nwrote {FIGS / (TAG + "_robustness.png")}')
