"""Knob layer. A knob setting -> (particle file, config, hook environment) for one FIREWALL run, and a run -> the
outputs we report. Each knob changes exactly one thing."""
from scipy.stats import gamma
from common import *

E_LO, E_HI = 0.5, 50.0         
A_EVENT = float(os.environ.get('FW_A_EVENT', 0.01))   
NS_LAMBDA = 50e-6              
NOMINAL = dict(k1=1.0, k2=None, k3=1.0, k4=1.0, k5=300.0, k6k=1.0, k6c=1.0, k7a=1.0, k7b=1.0)
EXPECTED_SIGN = dict(k1=+1, k2=-1, k3=-1, k4=-1, k5=+1, k6k=-1, k6c=-1, k7a=+1, k7b=+1)   


def speed_from_energy(E):
    m0c2 = M_E_U * C * C
    e = np.asarray(E) / AMU_TO_MEV
    return np.sqrt((e + m0c2)**2 - m0c2**2) / C


def fw_angle(v, n):
    c = np.einsum('ij,ij->i', v, n) / np.linalg.norm(v, axis=1)
    return np.abs(np.degrees(np.arccos(np.clip(c, -1, 1))) - 90.0)


class Base:
    def __init__(self):
        self.P = load_particles()
        self.hit = self.P['wid'] > 0
        self.t0, self.t_last = impact_window(self.P)
        self.E0 = energy_mev(self.P['v'])
        with h5py.File(WALL, 'r') as f:
            tri = f['nodes'][()].reshape(-1, 9)
        th = tri[self.P['wid'][self.hit]]
        n = np.cross(th[:, 3:6] - th[:, 0:3], th[:, 6:9] - th[:, 0:3])
        self.n = n / np.linalg.norm(n, axis=1)[:, None]
        self.theta0 = fw_angle(self.P['v'][self.hit], self.n)
        self.u = np.random.default_rng(0).random(len(self.E0))      
        self.sub = subset_ids()
        self.area_of = dict(zip(self.sub, tri_area(self.sub)))
        self.cfg = read_cfg(CFG_NOM)
        self.part_tmp = DATA / 'part_knob.h5'


def particles_for(k, b):
    if k['k1'] == 1.0 and k['k2'] is None and k['k3'] == 1.0 and k['k4'] == 1.0 and k['k7a'] == 1.0:
        return None, {}
    P, info = b.P, {}
    w, v, t = P['w'].copy(), P['v'].copy(), P['t'].copy()
    if k['k2'] is not None:
        h = b.hit
        E_raw = gamma.ppf(b.u[h], a=2.0, scale=k['k2'])
        E_new = np.clip(E_raw, E_LO, E_HI)
        info['energy share clamped at 50 MeV'] = float(np.mean(E_raw > E_HI))
        w[h] *= b.E0[h] / E_new
        v[h] *= (speed_from_energy(E_new) / np.linalg.norm(v[h], axis=1))[:, None]
        assert np.allclose(energy_mev(v[h]), E_new, rtol=1e-9)
    if k['k3'] != 1.0:
        vh = v[b.hit]
        sp = np.linalg.norm(vh, axis=1)
        vu = vh / sp[:, None]
        c = np.einsum('ij,ij->i', vu, b.n)
        tang = vu - c[:, None] * b.n
        tn = np.linalg.norm(tang, axis=1)
        tang = tang / np.where(tn > 1e-12, tn, 1.0)[:, None]   
        th_new = np.radians(np.clip(k['k3'] * b.theta0, 0.0, 89.0))
        v[b.hit] = sp[:, None] * (np.sign(c)[:, None] * np.sin(th_new)[:, None] * b.n + np.cos(th_new)[:, None] * tang)
        assert np.allclose(fw_angle(v[b.hit], b.n), np.degrees(th_new), atol=1e-6)
        info['markers below 1 deg'] = float(np.mean(np.degrees(th_new) < 1.0))
    if k['k4'] != 1.0:
        t = b.t0 + k['k4'] * (t - b.t0)
    w *= k['k1'] * k['k7a']
    path = write_particles(b.part_tmp, {'wid': P['wid'], 't': t, 'w': w, 'v': v})
    return path, info


def cfg_for(k, b):
    s = k['k4']
    c = dict(b.cfg, T_ini=float(k['k5']))
    if s != 1.0:   
        c.update(t_start=b.t0 + s * (b.cfg['t_start'] - b.t0), t_end=b.t0 + s * (b.cfg['t_end'] - b.t0),
                 t_dep=s * b.cfg['t_dep'], dt_small=s * b.cfg['dt_small'])
    return write_cfg(RUNS / 'cfg_knob.txt', c), c


PICARD_TOL = 1e-8   


def env_for(k):
    env = {'FW_PICARD_TOL': PICARD_TOL}
    if k['k6k'] != 1.0: env['FW_K_SCALE'] = k['k6k']
    if k['k6c'] != 1.0: env['FW_CP_SCALE'] = k['k6c']
    if k['k7b'] != 1.0: env.update(FW_NS_F=k['k7b'], FW_NS_LAMBDA=NS_LAMBDA)
    return env


def outputs(r, b, t_dep):
    T, times, ids = r['surf_temp'], r['times'], r['wall_ids']
    a = np.array([b.area_of[w] for w in ids])
    melt = T.max(axis=1) >= T_MELT
    tm = melt_time(T, times)
    ok = ~np.isnan(tm)
    o = np.argsort(tm[ok])
    cum = np.cumsum(a[ok][o])
    j = np.searchsorted(cum, A_EVENT)
    t100 = (tm[ok][o][j] - b.t0) * 1e3 if j < len(cum) else np.nan
    above = ((T[:, 1:] >= T_MELT) * np.diff(times)).sum(axis=1)      
    spike = melt & (above < t_dep)                                    
    tcap = float(np.mean(np.minimum(T.max(axis=1), T_MELT)))
    return {'Tcap_K': tcap, 'A_cm2': float(a[melt].sum() * 1e4), 'event': bool(a[melt].sum() >= A_EVENT), 't100_ms': float(t100),
            'n_melt': int(melt.sum()), 'n_spike': int(spike.sum()), 'A_spike_cm2': float(a[spike].sum() * 1e4)}


def run_case(knobs, b, out=None):
    k = dict(NOMINAL, **knobs)
    part, info = particles_for(k, b)
    cfg_path, cfg = cfg_for(k, b)
    r = run_fw(cfg_path, part=part, walls=b.sub, out=out or RUNS / 'knob_tmp.h5', env=env_for(k))
    res = outputs(r, b, cfg['t_dep'])
    res.update(info, runtime=r['runtime'])
    return res, r


def find_k1star(knobs, b, guess=0.35, tol=0.015, k_lo=0.005, k_hi=20.0, slope=4.5, max_runs=16):
    target = np.log(A_EVENT * 1e4)
    n = [0]

    def f(x):
        n[0] += 1
        res, _ = run_case(dict(knobs, k1=float(np.exp(x))), b)
        return np.log(max(res['A_cm2'], 1.0)) - target

    x = np.log(guess)
    fx = f(x)
    lo = hi = None
    while True:
        if fx >= 0:
            hi = (x, fx)
        else:
            lo = (x, fx)
        if lo is not None and hi is not None:
            break
        if n[0] >= max_runs:
            return np.nan, n[0]
        step = float(np.clip(-fx / slope, -np.log(3), np.log(3)))
        if abs(step) < 0.01:
            step = -0.01 if fx >= 0 else 0.01
        x_new = float(np.clip(x + step, np.log(k_lo), np.log(k_hi)))
        if x_new == x:                     
            return np.nan, n[0]
        x, fx = x_new, f(x_new)
    while hi[0] - lo[0] > np.log(1 + tol) and n[0] < max_runs:
        w = hi[0] - lo[0]
        xm = lo[0] - lo[1] * w / (hi[1] - lo[1])
        if not (lo[0] + 0.1 * w < xm < hi[0] - 0.1 * w):
            xm = lo[0] + 0.5 * w
        fm = f(xm)
        if fm >= 0:
            hi = (xm, fm)
        else:
            lo = (xm, fm)
    return float(np.exp(lo[0] - lo[1] * (hi[0] - lo[0]) / (hi[1] - lo[1]))), n[0]
