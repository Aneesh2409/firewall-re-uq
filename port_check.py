from common import *

probe, sub = probe_ids(), subset_ids()
area_of = dict(zip(sub, tri_area(sub)))

# Speed Patch check
a = run_fw(CFG_NOM, walls=probe, out=RUNS / 'port_orig.h5', binary=FW_ORIG)
b = run_fw(CFG_NOM, walls=probe, out=RUNS / 'port_patch.h5')
same = np.array_equal(a['surf_temp'], b['surf_temp'])
print(f'speed patch on {len(probe)} probe triangles: identical {same}   unpatched {a["runtime"]:.1f} s   patched {b["runtime"]:.1f} s')

CFG_NOM_FINE = write_cfg(RUNS / 'cfg_nominal_dt1e-7.txt', dict(read_cfg(CFG_NOM), dt_small=1e-7))
expect = {'dt 5e-7': (CFG_NOM, RUNS / 'nominal_sub1000.h5', 555, 0.4565),
          'dt 1e-7': (CFG_NOM_FINE, RUNS / 'nominal_sub1000_dt1e-7.h5', 567, 0.4659)}
ok = same
for name, (cfg, out, n_c, a_c) in expect.items():
    r = run_fw(cfg, walls=sub, out=out)
    m = r['surf_temp'].max(axis=1) >= T_MELT
    a_m = sum(area_of[w] for w in r['wall_ids'][m])
    good = abs(m.sum() - n_c) <= 1 and abs(a_m - a_c) < 1e-3
    ok &= good
    print(f'nominal {name}: {m.sum()} melting, {a_m:.4f} m2   (Colab {n_c}, {a_c})   {r["runtime"]:.1f} s   {"OK" if good else "MISMATCH"}')

print('thread scaling, nominal run on the subset:')
for th in sorted({8, 16, 24, NCPU}):
    if th <= NCPU:
        r = run_fw(CFG_NOM, walls=sub, out=RUNS / 'tmp.h5', threads=th)
        print(f'  {th:3d} threads: {r["runtime"]:6.1f} s')
print('PORT CHECK:', 'PASS' if ok else 'FAIL')
