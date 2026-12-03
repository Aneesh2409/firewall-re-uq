from common import *

P = load_particles()
t0, _ = impact_window(P)
sub = subset_ids()
area_of = dict(zip(sub, tri_area(sub)))
r1, r5 = load_run(RUNS / 'nominal_sub1000_dt1e-7.h5'), load_run(RUNS / 'nominal_sub1000.h5')
assert np.array_equal(r1['wall_ids'], r5['wall_ids'])
ids = r1['wall_ids']
tm1, tm5 = melt_time(r1['surf_temp'], r1['times']), melt_time(r5['surf_temp'], r5['times'])

# 5 earliest melters at each dt
for name, tm, r in (('dt 1e-7', tm1, r1), ('dt 5e-7', tm5, r5)):
    order = np.argsort(np.where(np.isnan(tm), np.inf, tm))[:5]
    print(f'earliest melters, {name}: ' + '   '.join(f'{ids[i]} @ {(tm[i]-t0)*1e6:.1f} us' for i in order))

i = int(np.nanargmin(tm1))
w, T, times = ids[i], r1['surf_temp'][i], r1['times']
above = T >= T_MELT
k0 = int(np.argmax(above))
rest = ~above[k0:]
k1 = k0 + int(np.argmax(rest)) if rest.any() else len(T)
m = P['wid'] == w
E_j = energy_mev(P['v'][m]) * P['w'][m] * MEV_TO_J
before = P['t'][m] <= tm1[i]
print(f'\nearliest melter at dt 1e-7: wall {w}, area {area_of[w]*1e4:.2f} cm2')
print(f'  onset dt 1e-7 {(tm1[i]-t0)*1e6:.1f} us, first stay above melting {(times[k1-1]-times[k0])*1e6:.1f} us, '
      f'upward crossings {np.sum(above[1:] & ~above[:-1])}, peak {T.max():.0f} K')
print(f'  same triangle at dt 5e-7: onset {(tm5[i]-t0)*1e6:.1f} us, peak {r5["surf_temp"][i].max():.0f} K')
print(f'  markers on it: {m.sum()}, of which arrived before its onset: {before.sum()}; '
      f'energy per marker {np.median(E_j):.1f} J (median) = {np.median(E_j)/area_of[w]/1e3:.1f} kJ/m2')

# Area based onset
print(f'\n{"melted area reaches":>20s} {"dt 1e-7 [us]":>13s} {"dt 5e-7 [us]":>13s} {"diff [us]":>10s}')
a = np.array([area_of[x] for x in ids])
for thr in (0.001, 0.005, 0.01, 0.05, 0.1, 0.2):
    out = []
    for tm in (tm1, tm5):
        ok = ~np.isnan(tm)
        o = np.argsort(tm[ok])
        cum = np.cumsum(a[ok][o])
        j = np.searchsorted(cum, thr)
        out.append((tm[ok][o][j] - t0) * 1e6 if j < len(cum) else np.nan)
    print(f'{thr*1e4:15.0f} cm2 {out[0]:13.1f} {out[1]:13.1f} {out[1]-out[0]:+10.1f}')
