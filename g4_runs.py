"""G4 robustness: All checks requiring fresh FIREWALL runs.

Usage:  python g4_runs.py --test --fresh   # 1-2 items per task, loose tolerance, separate log (~5 min)
        python g4_runs.py                  # full (~1.5 h). Resumes by itself; failed items are retried on restart.
Output: runs/g4_samples.jsonl (test: g4_test_samples.jsonl). Summary and figures: python g4_reweight.py"""
import argparse
import json
import knobs as K
from knobs import *
from design import KEYS, load_sobol

ap = argparse.ArgumentParser()
ap.add_argument('--test', action='store_true')
ap.add_argument('--fresh', action='store_true')
args = ap.parse_args()
TEST = args.test
TOL = 0.10 if TEST else 0.015
LOG = RUNS / f'{"g4_test" if TEST else "g4"}_samples.jsonl'
if args.fresh and LOG.exists():
    LOG.unlink()

b = Base()
E_nom = float(np.sum(b.P['w'][b.hit] * b.E0[b.hit]) * MEV_TO_J / 1e6)
sob, N = load_sobol()
g2c = json.loads((RUNS / 'g2c_results.json').read_text()) if (RUNS / 'g2c_results.json').exists() else None
k0 = g2c['nominal']['k1_star'] if g2c else 0.35
DT_NOM, A_NOM, LAM_NOM = b.cfg['dt_small'], K.A_EVENT, K.NS_LAMBDA

# Task List
items = []
nA = 2 if TEST else min(16, N)
for j in range(nA):
    r = sob[(j, 'A')]
    items.append(('A_dt1e-7', f'{j}', r['knobs'], {'dt': 1e-7}, r['k1_star']))
nB = 1 if TEST else min(64, N // 2)
for area, fac in ((0.001, 0.68), (0.1, 1.64)):          
    for j in range(nB):
        for w in ('A', 'B'):
            r = sob[(j, w)]
            items.append((f'B_area{area * 1e4:.0f}', f'{j}{w}', r['knobs'], {'area': area}, r['k1_star'] * fac))
k3_vals = [0.5, 2.5] if TEST else [0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0, 2.5]
for x in k3_vals:
    items.append(('D_k3_T15', f'{x}', {'k2': 15.0, 'k3': x}, {}, k0 * 0.75))
f_vals = [1 / 1.5, 1.2] if TEST else [1 / 1.5, 0.7631, 0.8736, 1.1, 1.2]
for lam in (20e-6, 100e-6):
    for x in f_vals:
        items.append(('E1_lambda', f'{lam * 1e6:.0f}_{x:.4f}', {'k7b': x}, {'lam': lam}, k0))
top = sorted(sob.values(), key=lambda r: -r['E_star_MJ'])[:1 if TEST else 3]
for r in top:
    items.append(('E2_fullwall', f'{r["j"]}{r["w"]}', r['knobs'], {'fullwall': True}, r['k1_star']))

# Resume
done = {}
if LOG.exists():
    for line in LOG.read_text().splitlines():
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        if 'error' not in r:
            done[(r['task'], r['id'])] = r
    if LOG.read_bytes()[-1:] not in (b'', b'\n'):
        with open(LOG, 'a') as f:
            f.write('\n')
print(f'{"TEST MODE - results meaningless" if TEST else "full run"}: {len(items)} items, {len(done)} already done, '
      f'tolerance {TOL:.1%}, threads {NCPU}, log {LOG.name}')


def full_wall(kn, k1):
    """one run on every wall triangle at energy factor k1: melting triangles inside / outside the subset"""
    k = dict(NOMINAL, **dict(kn, k1=k1))
    part, _ = particles_for(k, b)
    cfg_path, cfg = cfg_for(k, b)
    r = run_fw(cfg_path, part=part, walls=None, out=RUNS / 'g4_fullwall.h5', env=env_for(k))
    melt = r['surf_temp'].max(axis=1) >= T_MELT
    ids = r['wall_ids'][melt]
    a = dict(zip(ids, tri_area(ids)))
    inside = np.isin(ids, b.sub)
    return {'n_tri_run': int(len(r['wall_ids'])), 'n_melt_in': int(inside.sum()), 'n_melt_out': int((~inside).sum()),
            'A_in_cm2': float(sum(a[i] for i in ids[inside]) * 1e4), 'A_out_cm2': float(sum(a[i] for i in ids[~inside]) * 1e4),
            'runtime': r['runtime']}


t_start, n_new = time.time(), 0
todo = [it for it in items if (it[0], it[1]) not in done]
for n_i, (task, iid, kn, st, guess) in enumerate(todo):
    t0 = time.time()
    rec = {'task': task, 'id': iid, 'knobs': kn, 'settings': st}
    for attempt in (1, 2):
        try:
            b.cfg['dt_small'] = st.get('dt', DT_NOM)
            K.A_EVENT = st.get('area', A_NOM)
            K.NS_LAMBDA = st.get('lam', LAM_NOM)
            if st.get('fullwall'):
                rec.update(full_wall(kn, guess), k1=guess)
                hi = full_wall(kn, guess * 1.1)               
                rec.update({f'{k}_x1.1': v for k, v in hi.items()})
            else:
                k, runs = find_k1star(kn, b, guess=guess, tol=TOL)
                rec.update(k1_star=k, E_star_MJ=k * E_nom, runs=runs)
            rec['sec'] = time.time() - t0
            rec.pop('error', None)
            break
        except Exception as e:                                   
            rec['error'] = f'attempt {attempt}: {type(e).__name__}: {e}'[:500]
            print(f'  !! {rec["error"]}', flush=True)
        finally:
            b.cfg['dt_small'], K.A_EVENT, K.NS_LAMBDA = DT_NOM, A_NOM, LAM_NOM
    with open(LOG, 'a') as f:
        f.write(json.dumps(rec) + '\n')
        f.flush()
        os.fsync(f.fileno())
    if 'error' in rec:
        continue
    done[(task, iid)] = rec
    n_new += 1
    eta = (time.time() - t_start) / n_new * (len(todo) - n_i - 1) / 60
    res = (f'E* = {rec["E_star_MJ"]:6.2f} MJ ({rec["runs"]} runs)' if 'E_star_MJ' in rec else
           f'melting in subset {rec["n_melt_in"]}, outside {rec["n_melt_out"]} (x1.1 energy: outside {rec["n_melt_out_x1.1"]})')
    print(f'[{task:12s} {iid:12s}] {res}   {rec["sec"]:5.1f} s   ~{eta:.0f} min left', flush=True)

missing = [it[:2] for it in items if (it[0], it[1]) not in done]
print(f'\n{len(done)} of {len(items)} items done' + (f'; {len(missing)} missing - rerun to retry' if missing else '. Next: python g4_reweight.py' + (' --test' if TEST else '')))
