"""G2-a: (1) where the 109 us onset outlier came from; (2) particle writer round-trip; (3) K4 pulse-duration check."""

from common import *

P = load_particles()
t0, t_last = impact_window(P)
probe = probe_ids()
nom = read_cfg(CFG_NOM)
base = read_cfg(CFG_REF)

# Onset outlier
r5, r1 = load_run(RUNS / 'nominal_sub1000.h5'), load_run(RUNS / 'nominal_sub1000_dt1e-7.h5')
pk1 = r1['surf_temp'].max(axis=1)
tm5, tm1 = melt_time(r5['surf_temp'], r5['times']), melt_time(r1['surf_temp'], r1['times'])
both = ~np.isnan(tm5) & ~np.isnan(tm1)
d_on = np.abs(tm5 - tm1) * 1e6
bad = both & (d_on > 2)
print(f'triangles with onset shift > 2 us (dt 5e-7 vs 1e-7): {bad.sum()} of {both.sum()} melting in both')
for i in np.where(bad)[0][:10]:
    T = r1['surf_temp'][i]
    n_cross = np.sum((T[1:] >= T_MELT) & (T[:-1] < T_MELT))
    print(f'  wall {r1["wall_ids"][i]}: peak {pk1[i]:.0f} K   onset 1e-7 {(tm1[i]-t0)*1e6:7.1f} us   5e-7 {(tm5[i]-t0)*1e6:7.1f} us   upward crossings of melting: {n_cross}')
print(f'earliest onset anywhere on the wall: dt 1e-7 {(np.nanmin(tm1)-t0)*1e6:.2f} us   dt 5e-7 {(np.nanmin(tm5)-t0)*1e6:.2f} us')

# Writer round trip
pp = write_particles(DATA / 'part_copy.h5', P)
r_chk = run_fw(CFG_NOM, part=pp, walls=probe, out=RUNS / 'chk.h5')
r_ori = run_fw(CFG_NOM, walls=probe, out=RUNS / 'chk0.h5')
print('\nparticle writer round-trip identical:', np.array_equal(r_chk['surf_temp'], r_ori['surf_temp']))


# K4
def stretch_particles(P, s):
    Q = dict(P); Q['t'] = t0 + s * (P['t'] - t0)
    return Q


def stretch_cfg(cfg, s, dt_div=1.0, grid=None):
    c = dict(cfg, t_start=t0 + s * (cfg['t_start'] - t0), t_end=t0 + s * (cfg['t_end'] - t0),
             t_dep=s * cfg['t_dep'], dt_small=s * cfg['dt_small'] / dt_div)
    return dict(c, **(grid or {}))


GRID_ORIG = {'L_sub': base['L_sub'], 'delta_x2': base['delta_x2']}   # fine cells to 2.4 mm
k4 = {}
for s in (40.0, 400.0):
    ps = write_particles(DATA / f'part_k4_s{int(s)}.h5', stretch_particles(P, s))
    cases = {'reference (dt/10, orig grid)': stretch_cfg(nom, s, 10.0, GRID_ORIG),
             'nominal settings, scaled': stretch_cfg(nom, s),
             'scaled dt, orig grid': stretch_cfg(nom, s, 1.0, GRID_ORIG),
             'dt/10, nominal grid': stretch_cfg(nom, s, 10.0),
             'unscaled t_dep = 1 us, dt 5e-7': dict(stretch_cfg(nom, s), t_dep=nom['t_dep'], dt_small=nom['dt_small'])}
    for name, c in cases.items():
        p = write_cfg(RUNS / f'cfg_k4_{int(s)}_{len(k4)}.txt', c)
        th = min(NCPU, 12) if name.startswith('unscaled') else None
        r = run_fw(p, part=ps, walls=probe, out=RUNS / 'k4_tmp.h5', threads=th)
        k4[(s, name)] = {'peak': r['surf_temp'].max(axis=1), 'rt': r['runtime'], 'steps': len(r['times'])}

print(f'\n{"s":>4s} {"pulse ms":>8s}  {"case":32s} {"steps":>7s} {"peak T vs ref: max rel":>22s} {"median":>9s} {"mean signed":>11s} {"melting":>7s} {"runtime":>8s}')
for s in (40.0, 400.0):
    ref = k4[(s, 'reference (dt/10, orig grid)')]
    for (ss, name), c in k4.items():
        if ss != s:
            continue
        rel = (c['peak'] - ref['peak']) / ref['peak']
        print(f'{s:4.0f} {s * (t_last - t0) * 1e3:8.1f}  {name:32s} {c["steps"]:7d} {np.abs(rel).max():22.2e} {np.median(np.abs(rel)):9.1e} {rel.mean():+11.2e} {np.sum(c["peak"] >= T_MELT):3d}/{len(probe):<3d} {c["rt"]:7.1f}s')
nom_peak = r_ori['surf_temp'].max(axis=1)
for s in (40.0, 400.0):
    ref = k4[(s, 'reference (dt/10, orig grid)')]
    print(f's = {s:.0f}: probe peak T at nominal duration median {np.median(nom_peak):.0f} K  ->  stretched median {np.median(ref["peak"]):.0f} K, max {ref["peak"].max():.0f} K')
