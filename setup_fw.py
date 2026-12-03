"""Cloning FIREWALL at the pinned commit."""

import re
from common import *

if not (REPO / '.git').exists():
    sh(f'git clone -q https://github.com/iterorganization/FIREWALL.git {REPO}')
sh(f'git checkout -q {COMMIT}', cwd=REPO)
t_build = time.time()
rebuild = False

# Speed patch
solver = REPO / 'src' / 'Solver.cpp'
if 'speed patch' not in solver.read_text():
    sh('cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j', cwd=REPO)
    shutil.copy(FW, FW_ORIG)
    s = solver.read_text()
    pat = re.compile(r'    for \(size_t i = 1; i < times\.size\(\); \+\+i\) \{\s*// Active mask.*?'
                     r'compute_source\(dE_dx, weights, active_mask, coeff, src\);\n', re.S)
    new_loop = """    // speed patch: markers are sorted by arrival time within a triangle, so the active ones
    // (t_k <= t <= t_k + t_dep) form one contiguous block [lo, hi); sum only that block.
    const size_t n_p = coll_times.size();
    size_t lo = 0, hi = 0;
    for (size_t i = 1; i < times.size(); ++i) {
        const double t = times[i];
        while (hi < n_p && coll_times[hi] <= t) ++hi;
        while (lo < hi && !(t <= (coll_times[lo] + params.t_dep))) ++lo;
        const int n_nodes = static_cast<int>(src.size());
        for (int nd = 0; nd < n_nodes; ++nd) {
            const size_t row = static_cast<size_t>(nd) * n_p;
            double s = 0.0;
            for (size_t j = lo; j < hi; ++j) s += dE_dx[row + j] * weights[j];
            src[nd] = coeff * s;
        }
"""
    assert pat.search(s), 'solver loop not found - FIREWALL version changed?'
    solver.write_text(pat.sub(lambda m: new_loop, s, count=1))
    rebuild = True

# 2. K6 hook: conductivity / heat-capacity multipliers from FW_K_SCALE / FW_CP_SCALE (unset = untouched)
K6_HEAD = """#include <cstdio>
#include <cstdlib>

// K6 hook: thermal conductivity / heat capacity multipliers from FW_K_SCALE / FW_CP_SCALE (unset = untouched)
static double env_scale(const char* n) { const char* v = std::getenv(n); return v ? std::atof(v) : 1.0; }
static const double K_SCALE = env_scale("FW_K_SCALE");
static const double CP_SCALE = env_scale("FW_CP_SCALE");"""
K6_TAIL = """
double Material::getK(double T) const { const double v = getK_raw(T); return K_SCALE == 1.0 ? v : K_SCALE * v; }
double Material::getCp(double T) const { const double v = getCp_raw(T); return CP_SCALE == 1.0 ? v : CP_SCALE * v; }
"""
mat = REPO / 'src' / 'Material.cpp'
s = mat.read_text()
if 'K6 hook' not in s:
    for name in ('getK', 'getCp'):
        old_def = f'double Material::{name}(double T) const {{'
        assert old_def in s, f'{name} not found in Material.cpp'
        s = s.replace(old_def, f'static double {name}_raw(double T) {{')
    s = s.replace('#include <cstdio>', K6_HEAD, 1) + K6_TAIL
    mat.write_text(s)
    rebuild = True

# 3. K7b hook: near-surface shape factor 1 + (F-1) exp(-x/lambda) on each marker's deposition profile,
#    renormalised so the marker's deposited energy (depth integral) is unchanged. FW_NS_F unset = untouched.
K7_HEAD = """#include "NormVec.h"
#include <cstdlib>

// K7b hook: near-surface shape factor 1 + (F-1) exp(-x/lambda) on each deposition profile, renormalised to
// keep the depth integral. FW_NS_F unset = untouched; FW_NS_LAMBDA in metres (default 50 um).
static double env_or(const char* n, double d) { const char* v = std::getenv(n); return v ? std::atof(v) : d; }
static const double NS_F = env_or("FW_NS_F", 1.0);
static const double NS_LAMBDA = env_or("FW_NS_LAMBDA", 50e-6);
static void apply_ns(std::vector<double>& prof, const std::vector<double>& x) {
    std::vector<double> q(prof.size());
    for (size_t d = 0; d < prof.size(); ++d) q[d] = prof[d] * (1.0 + (NS_F - 1.0) * std::exp(-x[d] / NS_LAMBDA));
    double before = 0.0, after = 0.0;
    for (size_t d = 0; d + 1 < prof.size(); ++d) {
        const double dx = x[d + 1] - x[d];
        before += 0.5 * (prof[d] + prof[d + 1]) * dx;
        after += 0.5 * (q[d] + q[d + 1]) * dx;
    }
    const double c = after > 0.0 ? before / after : 1.0;
    for (size_t d = 0; d < prof.size(); ++d) prof[d] = q[d] * c;
}"""
K7_CALL = 'std::vector<double> prof = interpolator.getProfile(particles.energy[j], particles.angle[j], target_depths);'
main = REPO / 'src' / 'main.cpp'
s = main.read_text()
if 'K7b hook' not in s:
    assert '#include "NormVec.h"' in s and K7_CALL in s, 'main.cpp anchors not found'
    s = s.replace('#include "NormVec.h"', K7_HEAD, 1)
    s = s.replace(K7_CALL, K7_CALL + '\n            if (NS_F != 1.0) apply_ns(prof, target_depths);', 1)
    main.write_text(s)
    rebuild = True

# 4. Picard tolerance hook. FIREWALL iterates each implicit step to 1e-11 K, which is below round-off once the time step
#    is long (stretched pulses): every step then burns all 50 iterations. FW_PICARD_TOL unset = default 1e-11.
s = solver.read_text()
if 'PICARD hook' not in s:
    old_tol = 'double tol = 1e-11;'
    assert old_tol in s, 'Picard tolerance not found in Solver.cpp'
    s = s.replace(old_tol, '''// PICARD hook: convergence tolerance [K] from FW_PICARD_TOL (unset = FIREWALL default 1e-11)
    static const double tol = [] { const char* v = std::getenv("FW_PICARD_TOL"); return v ? std::atof(v) : 1e-11; }();''')
    if '#include <cstdlib>' not in s:
        s = '#include <cstdlib>\n' + s
    solver.write_text(s)
    rebuild = True

if rebuild:
    if not (REPO / 'build').exists():
        sh('cmake -S . -B build -DCMAKE_BUILD_TYPE=Release', cwd=REPO)
    sh('cmake --build build -j', cwd=REPO)
    print(f'built FIREWALL in {time.time() - t_build:.0f} s')
print(f'FIREWALL patched: {FW.exists()}   original kept: {FW_ORIG.exists()}   knob + Picard hooks: on   threads: {NCPU}')

if not os.environ.get('FW_SKIP_FETCH') and not PART.exists():
    sh(f'{sys.executable} {REPO}/scripts/fetch_data.py --dest {DATA}', quiet=False)
if not INTERP.exists():
    sh(f'{sys.executable} {REPO}/scripts/prepare_data.py {MAT} {INTERP}')
for p in (MAT, WALL, PART, INTERP, REF, CFG_REF):
    print(f'{p.name:32s} ' + (f'OK {p.stat().st_size / 1e6:8.1f} MB' if p.exists() else 'MISSING'))
