"""Shared definition of the 8 uncertain inputs and the Sobol design"""
import json
import numpy as np
from scipy.stats import qmc
from common import RUNS

KEYS = ['k2', 'k3', 'k4', 'k5', 'k6k', 'k6c', 'k7a', 'k7b']
NAMES = {'k2': 'K2 spectrum', 'k3': 'K3 angles', 'k4': 'K4 duration', 'k5': 'K5 start temperature',
         'k6k': 'K6k conductivity', 'k6c': 'K6c heat capacity', 'k7a': 'K7a model error: source', 'k7b': 'K7b model error: near-surface'}
RANGES = {'k2': (10.0, 20.0, False), 'k3': (0.5, 2.5, False), 'k4': (1.0, 400.0, True), 'k5': (300.0, 600.0, False),
          'k6k': (0.95, 1.05, False), 'k6c': (0.95, 1.05, False), 'k7a': (0.8, 1.2, False), 'k7b': (1 / 1.5, 1.2, True)}
D = len(KEYS)
WHICH = ['A'] + [f'AB{i}' for i in range(D)] + ['B']


def to_value(k, x, ranges=RANGES):
    lo, hi, lg = ranges[k]
    return float(np.exp(np.log(lo) + x * np.log(hi / lo))) if lg else float(lo + x * (hi - lo))


def to_unit(k, v, ranges=RANGES):
    lo, hi, lg = ranges[k]
    return (np.log(v / lo) / np.log(hi / lo)) if lg else (v - lo) / (hi - lo)


def to_knobs(u):
    return {k: to_value(k, x) for k, x in zip(KEYS, u)}


def sobol_matrices(N):
    U = qmc.Sobol(d=2 * D, scramble=True, seed=3).random_base2(m=int(np.log2(N)))
    return U[:, :D], U[:, D:]


def load_sobol(tag='sobol'):
    """finished Sobol searches: {(j, w): record}, and N"""
    N = json.loads((RUNS / f'{tag}_summary.json').read_text())['N']
    done = {}
    for line in (RUNS / f'{tag}_samples.jsonl').read_text().splitlines():
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        if 'error' not in r:
            done[(r['j'], r['w'])] = r
    return done, N
