"""G3: comparison of spread determined by variation o fphysical inputs vs FIREWALL model error

Usage:  python g3_signal.py --test    1 min mechanical check, 2 samples per batch, loose tolerance, separate files
        python g3_signal.py           full run (2 h). Safe to stop and restart: finished samples are kept and skipped.
Re-running after it has finished just redraws the summary and figure (no new FIREWALL runs).
Outputs: runs/g3_samples.jsonl (one line per sample), runs/g3_summary.json, figs/g3_cdf.png  (test: g3_test_*)"""
import argparse
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import qmc, spearmanr
from knobs import *

ap = argparse.ArgumentParser()
ap.add_argument('--test', action='store_true', help='tiny mechanical check, results meaningless')
TEST = ap.parse_args().test
N_A, N_B = (2, 2) if TEST else (300, 200)
TOL = 0.10 if TEST else 0.015
TAG = 'g3_test' if TEST else 'g3'
LOG = RUNS / f'{TAG}_samples.jsonl'
if TEST and LOG.exists():
    LOG.unlink()

# sampling distributions: uniform, log-uniform where the range is a ratio
RANGES = {'k2': (10.0, 20.0, False), 'k3': (0.5, 2.5, False), 'k4': (1.0, 400.0, True), 'k5': (300.0, 600.0, False),
          'k6k': (0.95, 1.05, False), 'k6c': (0.95, 1.05, False), 'k7a': (0.8, 1.2, False), 'k7b': (1 / 1.5, 1.2, True)}
BATCHES = {'A': (['k2', 'k3', 'k4', 'k5', 'k6k', 'k6c'], N_A, 1), 'B': (['k7a', 'k7b'], N_B, 2)}


def draw(keys, n, seed):
    u = qmc.LatinHypercube(d=len(keys), seed=seed).random(n)
    out = []
    for row in u:
        d = {}
        for k, x in zip(keys, row):
            lo, hi, lg = RANGES[k]
            d[k] = float(np.exp(np.log(lo) + x * np.log(hi / lo))) if lg else float(lo + x * (hi - lo))
        out.append(d)
    return out


b = Base()
E_nom = float(np.sum(b.P['w'][b.hit] * b.E0[b.hit]) * MEV_TO_J / 1e6)
g2c = RUNS / 'g2c_results.json'
k0 = json.loads(g2c.read_text())['nominal']['k1_star'] if g2c.exists() else 0.35
print(f'{"TEST MODE - results meaningless" if TEST else "full run"}: batch A {N_A}, batch B {N_B} samples, '
      f'tolerance {TOL:.1%}, threads {NCPU}, log {LOG.name}')

done = {}
if LOG.exists():
    for line in LOG.read_text().splitlines():
        try:
            r = json.loads(line)
        except json.JSONDecodeError:          
            continue
        done[(r['batch'], r['i'])] = r
    if LOG.read_bytes()[-1:] not in (b'', b'\n'):
        with open(LOG, 'a') as f:
            f.write('\n')
if done:
    print(f'resuming: {len(done)} samples already in {LOG.name}')

t_start, n_new = time.time(), 0
for batch, (keys, n, seed) in BATCHES.items():
    for i, kn in enumerate(draw(keys, n, seed)):
        if (batch, i) in done:
            continue
        t0 = time.time()
        k, runs = find_k1star(kn, b, guess=k0, tol=TOL)
        rec = {'batch': batch, 'i': i, 'knobs': kn, 'k1_star': k, 'E_star_MJ': k * E_nom, 'runs': runs, 'sec': time.time() - t0}
        with open(LOG, 'a') as f:
            f.write(json.dumps(rec) + '\n')
            f.flush()
        done[(batch, i)] = rec
        n_new += 1
        left = sum(BATCHES[x][1] for x in BATCHES) - len(done)
        eta = (time.time() - t_start) / n_new * left / 60
        print(f'[{batch} {i + 1:3d}/{n}] E* = {k * E_nom:6.2f} MJ   ({runs} runs, {time.time() - t0:4.1f} s)   ~{eta:.0f} min left', flush=True)

# Summary
rng = np.random.default_rng(0)
res = {}
for batch in BATCHES:
    E = np.array([done[(batch, i)]['E_star_MJ'] for i in range(BATCHES[batch][1])], dtype=float)
    res[batch] = {'E': E, 'n_nan': int(np.isnan(E).sum())}
    E = E[~np.isnan(E)]
    lnE = np.log(E)
    res[batch].update(median=float(np.median(E)), q05=float(np.quantile(E, 0.05)), q95=float(np.quantile(E, 0.95)),
                      W=float(np.quantile(lnE, 0.95) - np.quantile(lnE, 0.05)), sd_ln=float(np.std(lnE, ddof=1)) if len(E) > 1 else np.nan)


def width(x):
    return np.quantile(x, 0.95) - np.quantile(x, 0.05)


lnA, lnB = np.log(res['A']['E'][~np.isnan(res['A']['E'])]), np.log(res['B']['E'][~np.isnan(res['B']['E'])])
with np.errstate(divide='ignore', invalid='ignore'):
    boot = np.array([width(rng.choice(lnA, len(lnA))) / width(rng.choice(lnB, len(lnB))) for _ in range(2000)])
    ratio = res['A']['W'] / res['B']['W'] if res['B']['W'] > 0 else np.inf
ci = np.nanquantile(boot[np.isfinite(boot)], [0.025, 0.975]) if np.isfinite(boot).any() else [np.nan, np.nan]
passed = bool(ci[0] > 1)

print(f'\n{"batch":44s} {"n":>4s} {"nan":>4s} {"median E*":>10s} {"5-95% range of E* [MJ]":>24s} {"W = ln-width":>12s}')
for batch, name in (('A', 'A: physical inputs K2-K6 (model error off)'), ('B', 'B: model error K7a, K7b (J2 inputs)')):
    r = res[batch]
    print(f'{name:44s} {len(r["E"]):4d} {r["n_nan"]:4d} {r["median"]:8.2f} MJ {r["q05"]:10.2f} - {r["q95"]:6.2f} MJ {r["W"]:12.3f}')
print(f'\nspread ratio W_A / W_B = {ratio:.2f}   bootstrap 95% interval {ci[0]:.2f} - {ci[1]:.2f}')
print(f'G3: {"PASS" if passed else "FAIL"}  (needs the interval lower bound above 1)')

XA = {k: np.array([done[('A', i)]['knobs'][k] for i in range(N_A)]) for k in BATCHES['A'][0]}
okA = ~np.isnan(res['A']['E'])
print('\nrank correlation of each input with ln E* in batch A (a preview only; Sobol is the real attribution):')
rho = {}
for k, x in XA.items():
    rho[k] = float(spearmanr(x[okA], np.log(res['A']['E'][okA]))[0]) if okA.sum() > 2 else np.nan
    print(f'  {k:4s} {rho[k]:+.2f}')
print(f'\nmean runs per sample {np.mean([r["runs"] for r in done.values()]):.1f}, total time this session {(time.time() - t_start) / 60:.1f} min')

summary = {'test': TEST, 'tol': TOL, 'ratio': ratio, 'ci95': [float(c) for c in ci], 'pass': passed, 'spearman_A': rho,
           'A': {k: v for k, v in res['A'].items() if k != 'E'}, 'B': {k: v for k, v in res['B'].items() if k != 'E'}}
(RUNS / f'{TAG}_summary.json').write_text(json.dumps(summary, indent=1, default=float))

# Figure
BLUE, ORANGE, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(7, 4.2))
for batch, c, name in (('A', BLUE, 'physical inputs K2-K6 vary (model error off)'),
                       ('B', ORANGE, 'only FIREWALL model error K7 varies (J2 inputs)')):
    E = np.sort(res[batch]['E'][~np.isnan(res[batch]['E'])])
    ax.step(E, np.arange(1, len(E) + 1) / len(E), where='post', color=c, lw=2, label=name)
E0 = json.loads(g2c.read_text())['nominal']['E_star_MJ'] if g2c.exists() else k0 * E_nom
ax.axvline(E0, color=INK2, lw=1, ls='--')
ax.annotate(f' J2 nominal threshold {E0:.1f} MJ', (E0, 0.03), fontsize=7, color=INK2)
ax.axvline(E_nom, color=INK2, lw=1, ls=':')
ax.annotate(f' J2 deposited {E_nom:.1f} MJ', (E_nom, 0.1), fontsize=7, color=INK2)
ax.set_xscale('log')
ax.set_xlabel('runaway-electron energy deposited on the wall [MJ], log scale')
ax.set_ylabel('P(melt event) = P(E* <= E)')
ax.set_ylim(0, 1.02)
ax.grid(True, color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.legend(loc='lower right', frameon=False, fontsize=8)
ax.set_title(f'{"TEST - meaningless. " if TEST else ""}Melt probability vs deposited energy: inputs vs model error\n'
             f'spread ratio {ratio:.2f} (95% CI {ci[0]:.2f}-{ci[1]:.2f}) -> G3 {"PASS" if passed else "FAIL"}',
             loc='left', fontsize=9, color=INK)
FIGS = CODE / 'figs'
FIGS.mkdir(exist_ok=True)
fig.tight_layout()
fig.savefig(FIGS / f'{TAG}_cdf.png', dpi=200)
print('wrote', FIGS / f'{TAG}_cdf.png')
