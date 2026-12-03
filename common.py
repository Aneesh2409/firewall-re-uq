"""Shared paths, constants and helpers. """

import os, sys, subprocess, time, shutil
from pathlib import Path
import numpy as np
import h5py

CODE = Path(__file__).resolve().parent
WORK = Path(os.environ.get('FW_WORK', '~/fw_work')).expanduser()
REPO, DATA, RUNS = WORK / 'FIREWALL', WORK / 'data', WORK / 'runs'
for d in (WORK, DATA, RUNS):
    d.mkdir(parents=True, exist_ok=True)
COMMIT = '88e99fc'                       
NCPU = int(os.environ.get('FW_THREADS', os.cpu_count()))
FW = REPO / 'build' / 'firewall'         
FW_ORIG = REPO / 'build' / 'firewall_orig'
MAT, WALL = DATA / '3deg7T.mat', DATA / 'newiterwall_offset10cm.h5'
PART, INTERP = DATA / 'part_out_eta_10x_fo.h5', DATA / 'interpolation_data.h5'
REF = Path(os.environ.get('FW_REF', REPO / 'tests/results/pipeline_results.h5'))
CFG_REF = REPO / 'examples/config.txt'

C, M_E_U = 299792458.0, 0.000548579909
AMU_TO_MEV = 6.24150907e12 * 1.66053906660e-27
MEV_TO_J = 1.602176634e-13
T_MELT = 3695.0


def sh(cmd, cwd=None, quiet=True):
    r = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-3000:]); print(r.stderr[-3000:])
        raise RuntimeError(f'command failed: {cmd}')
    if not quiet:
        print(r.stdout[-2000:])
    return r.stdout


def read_cfg(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if ':' in line and not line.strip().startswith('#'):
            k, v = line.split(':', 1)
            out[k.strip()] = float(v)
    return out


def write_cfg(path, cfg):
    Path(path).write_text('\n'.join(f'{k}: {v!r}' for k, v in cfg.items()) + '\n')
    return Path(path)


def energy_mev(v):
    """per-electron kinetic energy from the marker 'v'"""
    pc = np.linalg.norm(v, axis=1) * C
    m0c2 = M_E_U * C * C
    return (np.sqrt(pc**2 + m0c2**2) - m0c2) * AMU_TO_MEV


def load_particles(path=None):
    with h5py.File(path or PART, 'r') as f:
        g = f['groups/001']
        return {'wid': -g['i_elm'][()].astype(np.int64), 't': g['t_loss'][()],
                'w': g['weight'][()], 'v': g['v'][()].reshape(-1, 3)}


def write_particles(path, P):
    with h5py.File(path, 'w') as f:
        g = f.create_group('groups/001')
        g.create_dataset('i_elm', data=(-P['wid']).astype(np.int32))
        g.create_dataset('t_loss', data=P['t'].astype(np.float64))
        g.create_dataset('weight', data=P['w'].astype(np.float64))
        g.create_dataset('v', data=P['v'].reshape(-1, 3).astype(np.float64))
    return Path(path)


def run_fw(cfg_path, part=None, walls=None, out=None, all_times=True, threads=None, binary=None, env=None):
    """all_times=True by default"""
    out = Path(out or RUNS / 'tmp.h5')
    cmd = f'{binary or FW} --config {cfg_path} --wall {WALL} --part {part or PART} --interp {INTERP} --out {out}'
    if walls is not None:
        cmd += ' --walls ' + ','.join(str(int(w)) for w in walls)
    if all_times:
        cmd += ' --store_all_times'
    t0 = time.time()
    pre = ' '.join(f'{k}={v!r}' for k, v in (env or {}).items())
    sh(f'OMP_NUM_THREADS={threads or NCPU} {pre} {cmd}')
    res = load_run(out)
    res['runtime'] = time.time() - t0
    return res


def load_run(path):
    res = {}
    with h5py.File(path, 'r') as f:
        for k in ('wall_ids', 'surf_temp', 'energy_fraction', 'times'):
            if k in f:
                res[k] = f[k][()]
    res['wall_ids'] = res['wall_ids'].astype(np.int64)
    return res


def melt_time(T_hist, times, T_m=T_MELT):
    """first time the surface reaches T_m (linear interpolation between steps), nan if never"""
    out = np.full(T_hist.shape[0], np.nan)
    for i, Tr in enumerate(T_hist):
        k = np.argmax(Tr >= T_m)
        if Tr[k] >= T_m:
            out[i] = times[k] if k == 0 else times[k-1] + (T_m - Tr[k-1]) / (Tr[k] - Tr[k-1]) * (times[k] - times[k-1])
    return out


def load_ref():
    with h5py.File(REF, 'r') as f:
        return f['wall_ids'][()].astype(np.int64), f['surf_temp'][()]


def tri_area(ids):
    with h5py.File(WALL, 'r') as f:
        tri = f['nodes'][()].reshape(-1, 9)
    t = tri[np.asarray(ids)]
    return 0.5 * np.linalg.norm(np.cross(t[:, 3:6] - t[:, 0:3], t[:, 6:9] - t[:, 0:3]), axis=1)


def probe_ids():
    """40 probe triangles used on Colab """
    ref_ids, ref_T = load_ref()
    rng = np.random.default_rng(1)
    near = ref_ids[(ref_T >= 2500) & (ref_T < 8000)]
    warm = ref_ids[(ref_T >= 1000) & (ref_T < 2500)]
    return np.sort(np.r_[rng.choice(near, min(30, len(near)), replace=False), rng.choice(warm, min(10, len(warm)), replace=False)])


def subset_ids(cut=1000.0):
    ref_ids, ref_T = load_ref()
    return np.sort(ref_ids[ref_T >= cut])


def impact_window(P=None):
    if P is None:
        with h5py.File(PART, 'r') as f:
            P = {'wid': -f['groups/001/i_elm'][()].astype(np.int64), 't': f['groups/001/t_loss'][()]}
    t = P['t'][P['wid'] > 0]
    return float(t.min()), float(t.max())


def nominal_cfg(P=None):
    """locked in G1b: dt 5e-7, fine cells 1.5 um to 0.24 mm, coarse cells 300 um, full J2 impact window"""
    t_first, t_last = impact_window(P)
    return dict(read_cfg(CFG_REF), dt_small=5e-7, t_start=t_first - 1e-5, t_end=t_last + 2e-5, L_sub=100.0, delta_x2=3e-4)


CFG_NOM = RUNS / 'cfg_nominal.txt'
if REPO.exists() and CFG_REF.exists() and PART.exists():
    write_cfg(CFG_NOM, nominal_cfg())
