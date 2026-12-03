"""Sobol attribution + fragility curve for the melt-threshold energy E* (prereg amendment 4).
All 8 uncertain inputs vary together: K2 spectrum, K3 angles, K4 duration, K5 start temperature, K6k/K6c tungsten
properties, K7a/K7b FIREWALL model error. Output Y = ln E*.

Usage:  python sobol_fragility.py --test --fresh   mechanical + speed check: N = 2 (20 searches, ~2-4 min)
        python sobol_fragility.py --test           same, resuming (use it to check stop/resume: Ctrl+C, rerun)
        python sobol_fragility.py                  full run, N = 128 (1280 searches, ~5-6 h). Resumes by itself.
Re-running after completion only redoes the summary and figures.
Outputs: runs/sobol_samples.jsonl, runs/sobol_summary.json, figs/sobol_indices.png, figs/fragility.png (test: *_test*)"""
import argparse
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import qmc
from knobs import *

ap = argparse.ArgumentParser()
ap.add_argument('--test', action='store_true', help='N = 2, loose tolerance, separate files; results meaningless')
ap.add_argument('--fresh', action='store_true', help='delete this mode\'s sample log first')
args = ap.parse_args()
TEST = args.test
N = int(os.environ.get('FW_SOBOL_N', 2 if TEST else 128))       # env override only for development
TOL = 0.10 if TEST else 0.015
TAG = 'sobol_test' if TEST else 'sobol'
LOG = RUNS / f'{TAG}_samples.jsonl'
if args.fresh and LOG.exists():
    LOG.unlink()

KEYS = ['k2', 'k3', 'k4', 'k5', 'k6k', 'k6c', 'k7a', 'k7b']
NAMES = {'k2': 'K2 spectrum', 'k3': 'K3 angles', 'k4': 'K4 duration', 'k5': 'K5 start temperature',
         'k6k': 'K6k conductivity', 'k6c': 'K6c heat capacity', 'k7a': 'K7a model error: source', 'k7b': 'K7b model error: near-surface'}
RANGES = {'k2': (10.0, 20.0, False), 'k3': (0.5, 2.5, False), 'k4': (1.0, 400.0, True), 'k5': (300.0, 600.0, False),
          'k6k': (0.95, 1.05, False), 'k6c': (0.95, 1.05, False), 'k7a': (0.8, 1.2, False), 'k7b': (1 / 1.5, 1.2, True)}
D = len(KEYS)


def to_knobs(u):
    d = {}
    for k, x in zip(KEYS, u):
        lo, hi, lg = RANGES[k]
        d[k] = float(np.exp(np.log(lo) + x * np.log(hi / lo))) if lg else float(lo + x * (hi - lo))
    return d


m = int(np.log2(N))
assert 2**m == N, 'N must be a power of 2'
U = qmc.Sobol(d=2 * D, scramble=True, seed=3).random_base2(m=m)
UA, UB = U[:, :D], U[:, D:]
WHICH = ['A'] + [f'AB{i}' for i in range(D)] + ['B']


def design(j, w):
    if w == 'A':
        return to_knobs(UA[j])
    if w == 'B':
        return to_knobs(UB[j])
    u = UA[j].copy()
    i = int(w[2:])
    u[i] = UB[j, i]
    return to_knobs(u)


b = Base()
E_nom = float(np.sum(b.P['w'][b.hit] * b.E0[b.hit]) * MEV_TO_J / 1e6)
g2c = RUNS / 'g2c_results.json'
k0 = json.loads(g2c.read_text())['nominal']['k1_star'] if g2c.exists() else 0.35
total = N * (D + 2)
print(f'{"TEST MODE - results meaningless" if TEST else "full run"}: N = {N}, {D} inputs -> {total} threshold searches, '
      f'tolerance {TOL:.1%}, threads {NCPU}, log {LOG.name}')

# Resume
done = {}
if LOG.exists():
    for line in LOG.read_text().splitlines():
        try:
            r = json.loads(line)
        except json.JSONDecodeError:            
            continue
        if 'error' in r:                        
            continue
        want = design(r['j'], r['w'])
        assert all(abs(want[k] - r['knobs'][k]) < 1e-12 * max(1, abs(want[k])) for k in KEYS), \
            'sample log does not match this design (different N or scipy version?) - use --fresh or a new log'
        done[(r['j'], r['w'])] = r
    if LOG.read_bytes()[-1:] not in (b'', b'\n'):
        with open(LOG, 'a') as f:
            f.write('\n')
if done:
    print(f'resuming: {len(done)} of {total} searches already done')

# Runs
t_start, n_new, runs_new = time.time(), 0, 0
for j in range(N):
    for w in WHICH:
        if (j, w) in done:
            continue
        kn = design(j, w)
        ka = done.get((j, 'A'), {}).get('k1_star', np.nan)
        guess = ka if (w.startswith('AB') and ka == ka) else k0       
        t0 = time.time()
        rec = {'j': j, 'w': w, 'knobs': kn}
        for attempt in (1, 2):                                     
            try:
                k, runs = find_k1star(kn, b, guess=guess, tol=TOL)
                rec.update(k1_star=k, E_star_MJ=k * E_nom, runs=runs, sec=time.time() - t0)
                rec.pop('error', None)
                break
            except Exception as e:                                 
                rec['error'] = f'attempt {attempt}: {type(e).__name__}: {e}'[:500]
                print(f'  !! {rec["error"]}', flush=True)
        with open(LOG, 'a') as f:
            f.write(json.dumps(rec) + '\n')
            f.flush()
            os.fsync(f.fileno())
        if 'error' in rec:
            continue
        done[(j, w)] = rec
        n_new += 1
        runs_new += rec['runs']
        el = time.time() - t_start
        eta = el / n_new * (total - len(done)) / 3600
        print(f'[row {j + 1:3d}/{N} {w:4s}] E* = {rec["E_star_MJ"]:6.2f} MJ  ({rec["runs"]} runs, {rec["sec"]:5.1f} s)   '
              f'{len(done)}/{total} done, ~{eta:.1f} h left', flush=True)

if n_new:
    sec_run = (time.time() - t_start) / runs_new
    print(f'\nspeed this session: {sec_run:.2f} s per FIREWALL run, {runs_new / n_new:.1f} runs per search')
    if TEST:
        print(f'projected full run (N = 128, ~4.5 runs per search at 1.5% tolerance): '
              f'~{128 * (D + 2) * 4.5 * sec_run / 3600:.1f} h')

# Sobol indices on Y = lnE*
rows = [j for j in range(N) if all((j, w) in done and done[(j, w)]['E_star_MJ'] == done[(j, w)]['E_star_MJ'] for w in WHICH)]
n_nan = sum(1 for r in done.values() if r['E_star_MJ'] != r['E_star_MJ'])
print(f'\ncomplete rows: {len(rows)} of {N}   (searches with no bracketed threshold: {n_nan})')
if len(rows) < 2:
    raise SystemExit('need at least 2 complete rows for a summary')
Y = {w: np.log(np.array([done[(j, w)]['E_star_MJ'] for j in rows])) for w in WHICH}
fA, fB = Y['A'], Y['B']
fAB = np.array([Y[f'AB{i}'] for i in range(D)])


def indices(idx):
    a, bb, ab = fA[idx], fB[idx], fAB[:, idx]
    mu = np.mean(np.r_[a, bb])                     
    a, bb, ab = a - mu, bb - mu, ab - mu
    var = np.var(np.r_[a, bb], ddof=1)
    S = np.mean(bb * (ab - a), axis=1) / var
    ST = 0.5 * np.mean((a - ab)**2, axis=1) / var
    return S, ST, var


n = len(rows)
S, ST, var = indices(np.arange(n))
rng = np.random.default_rng(0)
bs = [indices(rng.integers(0, n, n)) for _ in range(1000)]
S_ci = np.nanquantile(np.array([x[0] for x in bs]), [0.025, 0.975], axis=0)
ST_ci = np.nanquantile(np.array([x[1] for x in bs]), [0.025, 0.975], axis=0)
print(f'Var(ln E*) = {var:.4f}   (sd {np.sqrt(var):.3f} -> typical factor {np.exp(np.sqrt(var)):.2f})\n')
print(f'{"input":32s} {"first-order S":>20s} {"total-order ST":>20s} {"ST - S":>7s}')
order = np.argsort(-ST)
for i in order:
    print(f'{NAMES[KEYS[i]]:32s} {S[i]:6.3f} [{S_ci[0, i]:6.3f},{S_ci[1, i]:6.3f}] {ST[i]:6.3f} [{ST_ci[0, i]:6.3f},{ST_ci[1, i]:6.3f}] {ST[i] - S[i]:7.3f}')
phys, model = [KEYS.index(k) for k in KEYS[:6]], [KEYS.index(k) for k in ('k7a', 'k7b')]
print(f'\nsum of first-order indices {S.sum():.3f}  (1 - sum = share of variance from interactions: {1 - S.sum():.3f})')
print(f'total-order, physical inputs K2-K6: {ST[phys].sum():.3f}   model error K7a+K7b: {ST[model].sum():.3f}')

# Fragility Curve
Eall = np.exp(np.concatenate([Y[w] for w in WHICH]))
grid = np.geomspace(Eall.min() / 1.2, Eall.max() * 1.2, 300)
cdf = np.mean(Eall[None, :] <= grid[:, None], axis=1)
bands = []
for _ in range(1000):
    idx = rng.integers(0, n, n)
    e = np.exp(np.concatenate([Y[w][idx] for w in WHICH]))
    bands.append(np.mean(e[None, :] <= grid[:, None], axis=1))
lo_b, hi_b = np.quantile(np.array(bands), [0.025, 0.975], axis=0)
qs = {}
for q in (0.05, 0.5, 0.95):
    boot_q = [np.quantile(np.exp(np.concatenate([Y[w][rng.integers(0, n, n)] for w in WHICH])), q) for _ in range(500)]
    qs[q] = (float(np.quantile(Eall, q)), *np.quantile(boot_q, [0.025, 0.975]).tolist())
print('\nfragility (all inputs incl. model error):')
for q, (v, l, h) in qs.items():
    print(f'  P(melt) = {q:4.0%} at E = {v:5.2f} MJ   [95% {l:5.2f} - {h:5.2f}]   = {v / E_nom:.0%} of J2\'s deposited energy')
p_j2 = float(np.mean(Eall <= E_nom))
print(f'  P(melt) at J2\'s deposited energy ({E_nom:.1f} MJ): {p_j2:.3f}')

summary = {'test': TEST, 'N': N, 'complete_rows': n, 'tol': TOL, 'var_lnE': var, 'inputs': KEYS,
           'S': S.tolist(), 'S_ci': S_ci.tolist(), 'ST': ST.tolist(), 'ST_ci': ST_ci.tolist(),
           'quantiles_MJ': {str(q): v for q, v in qs.items()}, 'P_melt_at_J2': p_j2}
(RUNS / f'{TAG}_summary.json').write_text(json.dumps(summary, indent=1, default=float))

# Figures
BLUE, ORANGE, AQUA, INK, INK2, GRID = '#257de0', '#f47230', '#14a37f', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
FIGS = CODE / 'figs'
FIGS.mkdir(exist_ok=True)
pre = 'TEST - meaningless. ' if TEST else ''

fig, ax = plt.subplots(figsize=(7.5, 4.2))
yy = np.arange(D)[::-1]
for k, i in enumerate(order):
    ax.barh(yy[k] + 0.18, ST[i], height=0.34, color=BLUE)
    ax.errorbar(ST[i], yy[k] + 0.18, xerr=[[ST[i] - ST_ci[0, i]], [ST_ci[1, i] - ST[i]]], color=INK, lw=1, capsize=2)
    ax.barh(yy[k] - 0.18, S[i], height=0.34, color=ORANGE)
    ax.errorbar(S[i], yy[k] - 0.18, xerr=[[S[i] - S_ci[0, i]], [S_ci[1, i] - S[i]]], color=INK, lw=1, capsize=2)
ax.set_yticks(yy)
ax.set_yticklabels([NAMES[KEYS[i]] for i in order])
ax.axvline(0, color=INK2, lw=1)
ax.grid(True, axis='x', color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.set_xlabel('share of the variance of ln E* (melt-threshold energy)')
ax.legend(handles=[Patch(color=BLUE, label='total-order (incl. interactions)'), Patch(color=ORANGE, label='first-order (alone)')],
          loc='lower right', frameon=False, fontsize=8)
ax.set_title(f'{pre}What drives the melt threshold: Sobol indices, N = {n} rows, 95% bootstrap intervals', loc='left', fontsize=9, color=INK)
fig.tight_layout()
fig.savefig(FIGS / f'{TAG}_indices.png', dpi=200)

fig, ax = plt.subplots(figsize=(7.5, 4.4))
ax.fill_between(grid, lo_b, hi_b, color=BLUE, alpha=0.2, lw=0)
ax.plot(grid, cdf, color=BLUE, lw=2, label='all inputs incl. FIREWALL model error (95% band)')
g3 = RUNS / 'g3_samples.jsonl'
if g3.exists() and not TEST:
    recs = [json.loads(l) for l in g3.read_text().splitlines() if l.strip()]
    for bt, c, lab in (('A', AQUA, 'physical inputs only (G3 batch A)'), ('B', ORANGE, 'J2 inputs + model error only (G3 batch B)')):
        e = np.sort([r['E_star_MJ'] for r in recs if r['batch'] == bt and r['E_star_MJ'] == r['E_star_MJ']])
        ax.step(e, np.arange(1, len(e) + 1) / len(e), where='post', color=c, lw=1.2, ls='--', label=lab)
E0 = json.loads(g2c.read_text())['nominal']['E_star_MJ'] if g2c.exists() else k0 * E_nom
ax.axvline(E_nom, color=INK2, lw=1, ls=':')
ax.axvline(qs[0.05][0], color=INK, lw=1, ls='-.')
ax.set_xscale('log')
ax.set_ylim(0, 1.02)
ax.text(E_nom, 0.5, f' J2 deposited\n {E_nom:.1f} MJ', fontsize=7, color=INK2, va='center')
ax.text(qs[0.05][0], 0.92, f'5% melt\nprobability\n{qs[0.05][0]:.1f} MJ ', fontsize=7, color=INK, ha='right', va='top')
ax.set_xlabel('runaway-electron energy deposited on the wall [MJ], log scale')
ax.set_ylabel('P(melt event) = P(E* <= E)')
ax.grid(True, color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.legend(loc='upper left', bbox_to_anchor=(0.0, -0.17), frameon=False, fontsize=8, ncol=1)
ax.set_title(f'{pre}Fragility of the ITER first wall to the J2 runaway-electron strike (melt event = 100 cm2)',
             loc='left', fontsize=9, color=INK)
fig.tight_layout()
fig.savefig(FIGS / f'{TAG}_fragility.png', dpi=200)
print(f'\nwrote {FIGS / (TAG + "_indices.png")} and {FIGS / (TAG + "_fragility.png")}')
