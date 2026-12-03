# Uncertainty quantification of runaway-electron melt damage on the ITER first wall

A pilot uncertainty-quantification (UQ) study built on [FIREWALL](https://github.com/iterorganization/FIREWALL), the open-source
surrogate for runaway-electron (RE) energy deposition and heating of plasma-facing components. Using the public ITER
**J2** scenario (mitigated disruption, mono-energetic 26 MeV runaway beam), it studies how much RE energy the first wall can take before melting, treating the properties of the beam as uncertain, and it determines which uncretainties are significant drivers in this scenario.

The answer is given as a **fragility curve**, the probability of a melt event as a function of deposited RE energy,
and as **Sobol sensitivity indices** that attribute the uncertainty in the melt threshold to each input.

Author: Aneesh Chatterjee. All runs were done on a laptop (Intel i9-14900HX, 32 threads, WSL2 Ubuntu).

---

## Headline results

For the J2 strike geometry, with the melt event defined as **at least 100 cm² of first-wall surface reaching the
tungsten melting point (3695 K)**:

| | deposited RE energy | fraction of J2's 25.2 MJ |
|---|---|---|
| P(melt) = 5 % | **6.2 MJ** (95 % CI 6.0-6.4) | 24 % |
| P(melt) = 50 % | **10.9 MJ** (10.6-11.2) | 43 % |
| P(melt) = 95 % | **17.8 MJ** (17.3-18.2) | 71 % |

- J2 itself exceeds the melt threshold with P = 0.999.
- **Approximately 80 % of the uncertainty in the melt threshold comes from properties of the runaway beam.** Total-order
  Sobol indices: pulse duration 0.40, incidence angle 0.23, energy spectrum 0.16. **Approximately 16 % comes from FIREWALL's
  own model error** (source magnitude 0.13, near-surface shape 0.03). Tungsten thermal properties and the initial
  wall temperature together contribute under 0.02.
- The inputs act almost independently. First-order indices sum to 0.95, so in log space the threshold is close to a
  product of one-dimensional factors.
- **Robustness Analysis.**
  - The 5 % melt energy stays within 5.3-6.4 MJ under every alternative input range tested, and moves by at most
    1 % under solver refinement and model-error settings.
  - Wall properties do not display singificant influence in any of the cases tested, and model error stays a minority share (0.05-0.30) in every variant.
  - The influence of duration depends strongly on how widely the termination time is assumed to vary, 0.04-0.51 across
    variants.
  - Third place is a near-tie between the spectrum and FIREWALL's source error.
  - The absolute energies depend strongly on the melt-event definition: at P = 5 %, 3.9 MJ for 10 cm² and 9.4 MJ
    for 1000 cm².

![fragility](figs/sobol_fragility.png)
![sobol](figs/sobol_indices.png)

All numbers are **conditional on the input ranges in [Inputs](#the-uncertain-inputs-knobs)** and on the limitations
listed [below](#limitations).

---

## Contents
- [Scope](#scope)
- [The uncertain inputs (knobs)](#the-uncertain-inputs-knobs)
- [What is computed](#what-is-computed)
- [Method and results](#method-and-results)
- [Limitations](#limitations)
- [Reproducing the study](#reproducing-the-study)
- [Repository layout](#repository-layout)
- [Changes to FIREWALL](#changes-to-firewall)
- [References and credits](#references-and-credits)

---

## Scope

The roadmap on runaway-electron damage to plasma-facing components (Ratynskaia et al. 2026) identifies the
uncertain parameters of the runaway beam, including the energy-pitch degeneracy of infrared diagnostics, among the
open issues, and points to fast surrogate tools and to the question of tolerable runaway-electron loads. FIREWALL's
speed makes it practical to run the same scenario thousands of times, and its published Geant4/MEMENTO benchmarks
give a quantitative handle on its own deposition accuracy. This project treats the beam parameters and
FIREWALL's benchmarked deposition error as uncertain inputs, propagating them jointly for one public ITER scenario,
and reports the resulting melt-threshold distribution and its attribution.

**Scenario.** J2 (mitigated, mono-energetic 26 MeV), public particle file `part_out_eta_10x_fo.h5`
(Zenodo 18391920). As checked here:

| | |
|---|---|
| markers / hitting a wall triangle | 1,000,000 / 999,933 |
| wall triangles hit | 15,421 |
| energy per electron | 26.00 MeV (median) |
| incidence angle | median 13.6°, 90 % below 19.9° |
| impacts | 51.161-51.400 ms (0.24 ms) |
| RE kinetic energy reaching the wall | 25.23 MJ |

---
## The uncertain inputs (knobs)

Each knob changes exactly one physical quantity, so that the Sobol attribution is clean.

| Knob | Physical meaning | Range | Sampling | Implementation |
|---|---|---|---|---|
| K1 | deposited RE energy | 0.05-2 × 25.23 MJ | x-axis, not sampled | all marker weights × K1 |
| K2 | energy spectrum | exponential electron spectrum, mean T = 10-20 MeV | uniform | marker energies drawn from Gamma(2, T) and clamped to the table's 0.5-50 MeV; each marker keeps its energy (w·E fixed) |
| K3 | incidence angle (pitch) | × 0.5-2.5 of each marker's angle, capped at 89° | uniform | velocity rotated in the plane of velocity and wall normal |
| K4 | beam-loss duration | J2's 0.24 ms stretched × 1-400 (0.24-96 ms) | log-uniform | arrival times stretched about the first impact; deposition pulse and time step stretched with them |
| K5 | initial wall temperature | 300-600 K | uniform | config `T_ini` |
| K6k | tungsten thermal conductivity | × 0.95-1.05 | uniform | C++ hook `FW_K_SCALE` |
| K6c | tungsten heat capacity | × 0.95-1.05 | uniform | C++ hook `FW_CP_SCALE` |
| K7a | FIREWALL model error: deposited energy | × 0.8-1.2 | uniform | marker weights × K7a |
| K7b | FIREWALL model error: near-surface shape | F = 1/1.5-1.2, λ = 50 µm | log-uniform | profile × [1 + (F-1)e^(-x/λ)], renormalised to keep each marker's deposited energy (C++ hook `FW_NS_F`, `FW_NS_LAMBDA`) |

Notes on the choices:

- **K2.** Avalanche-dominated runaway populations are roughly exponential in energy. Each marker keeps its energy, so
  the electrons it represents are w·E₀/E′. The energy carried at E is then proportional to E·exp(-E/T), so marker
  energies are drawn from Gamma(2, T), which makes the *electron* spectrum exactly exponential with mean T.
  - **Why T stops at 20 MeV.** The public deposition table stops at 50 MeV, and the share of energy above 50 MeV is
    (1+50/T)·exp(-50/T): 4 % at T = 10, 29 % at T = 20, 43 % at T = 26. That tail is clamped to 50 MeV.
  - **Reference cases outside the family.** J2's mono-energetic 26 MeV beam is a reference curve. An electron mean of
    2 MeV (cf. the J3/J4 spectra of the ITER tungsten paper) is a separate, flagged scenario.
- **K3** represents pitch-angle uncertainty at fixed field geometry. Changing pitch moves landing points by at most a
  gyroradius (≤ 1.1 cm at 26 MeV and 8.2 T, a few mm typically), small compared with the ~4.5 cm wall triangles, so
  the footprint is held fixed. At × 0.5, 4 % of markers fall below the table's 1° edge (7 % at × 0.3, used only as a
  robustness check).
- **K7.** In FIREWALL's own benchmarks against Geant4/MEMENTO:
  - total deposited energy per element agreed within 10 % for 3 of 4 elements, and was off by about 20 % for one,
    with errors in both directions;
  - near the surface, FIREWALL over-predicted by up to 1.5× for a spread spectrum, and under-predicted for the
    mono-energetic case.

  K7a covers the first, K7b the second. K7a is mathematically identical to K1; it is kept separate so that Sobol can
  distinguish unknown beam energy from the model mis-depositing it.

---

## What is computed

**Melt event.** Melted area ≥ 100 cm², about 12 average wall triangles. This uses the area of triangles whose surface
reaches 3695 K at any time during the event, since FIREWALL is valid up to melt onset, only onset is used.
- An area threshold was chosen because the earliest-melting single triangle is unreliable as a damage measure. One macro-particle
  landing on a small triangle can push its surface over 3695 K for a single time step. Wall 556759, 2.2 cm², was above
  melting for 0.1 µs at about 116 kJ/m² per marker.
- Area-based onset times agree to 0.2 µs between time steps of 1e-7 and 5e-7 s.

**Melt-threshold energy E\*.** For a given setting of all inputs, E\* is the smallest deposited RE energy at which the
melt event occurs.
- **Method:** All marker weights are scaled by K1 (deposited energy, as a factor of J2's 25.23 MJ). Melted
  area rises steadily with K1, so `knobs.find_k1star` searches in log K1. It brackets the target, then refines by
  regula falsi to 1.5 % (about 4-6 FIREWALL runs).
- **Check:** K7a scales energy exactly like K1, so E\* must scale as 1/k7a. Measured: 0.829-1.248 against 0.833-1.250.

**Fragility curve.** If the uncertain inputs are random, E\* is a random variable and P(melt | E) = P(E\* ≤ E). The
fragility curve is the cumulative distribution function (CDF) of E\*. K1 (energy) is the x-axis, not a sampled input.

**Sobol indices** of ln E\*:
- **first-order S_i:** the share of variance due to input i alone;
- **total-order ST_i:** the share including all interactions involving i.

---

## Method and results


### Reproduction of FIREWALL's published reference
*In `fw_pilot.ipynb`.*

FIREWALL's committed regression result, `tests/results/pipeline_results.h5`, was produced by commit `dfb1981`
(rebuilding it reproduces the file exactly). That version recrods the peak surface temperature of each triangle
and stops solving a triangle once it exceeds 1e4 K. This study uses commit `88e99fc`, which writes the final surface
temperature under the same name and continues past 1e4 K with clamped properties. All runs here therefore use
`--store_all_times` and take the peak temperature, and the first crossing of 3695 K, from the full history.

Against the reference, on 200 triangles spanning low, intermediate and above-1e4 K peak temperatures (the 20 above
1e4 K are not comparable, since the reference stopped solving them), with the example configuration: peak surface
temperature agrees to a maximum relative difference of 3.9e-3 (median 6.0e-5), and all 180 melt flags agree.

### Numerics, speed and working subset
*`fw_pilot.ipynb`, then `port_check.py`.*

**Speed patch.** All runs use a patched FIREWALL source loop. Within a triangle, markers are sorted by arrival time,
so the markers inside their deposition window at any time step form one contiguous block; the patched loop sums the
source over that block only, instead of over every marker of the triangle. The output is bit-identical to the
unpatched code (checked on both machines used, `port_check.py`), and it is 5.4× faster at the example
configuration's resolution.

**Time step: 5e-7 s** (example config: 1e-7).
- **Accuracy.** Peak temperature is biased low by a median 0.34 % (worst 2.9 %).
- **Effect on melt counts.** 12 of 567 melting triangles drop out, all within 1.9 % of the melting point: 555 instead
  of 567, melted area 0.4565 against 0.4659 m².
- **Effect on the headline.** Re-searching 16 Sobol points at 1e-7 s lowers E\* by a median of 1.0 %. The
  headline energies are therefore about 1 % optimistic.

**Depth grid.**
- **Near-surface cells: 1.5 µm, unchanged.** 3 µm already flips melt calls, because grazing electrons deposit in a
  thin surface layer.
- **Fine zone shortened from 2.4 mm to 0.24 mm** (`L_sub` 10 → 100), with coarse cells of 300 µm. Heat diffuses only
  ~0.1-0.2 mm during the pulse.
  - Effect on peak temperature: below 4e-6.
  - The 0.1 mm option was rejected: its error was 200× larger.

**Window.** The example config starts at 51.25 ms and so ignores 1.6 % of J2's markers (0.4 MJ) that arrive earlier.
All runs here use the full impact window, 51.151-51.420 ms.

**Working subset: 3538 triangles (3.07 m²)**, those with reference peak temperature ≥ 1000 K. This was checked for robustness:
at the three highest-threshold points of the whole design, a run on all 15,421 triangles finds no melting triangle
outside the subset, at E\* or at 1.1 E\*.

**Nominal run:** about 2.3 s on 32 threads for the 3538-triangle subset. Laptop results reproduce the Colab results
exactly: 555 and 567 melting triangles, identical areas.

### Long Pulses (K4)
*`g2a_k4.py`.*

Stretching arrival times by s with a fixed 1 µs deposition pulse turns each marker (about 25 J) into an isolated
hammer blow: **macro-particle shot noise**, which reads up to 6.5 % hot. Stretching the deposition pulse and the time
step with s keeps the marker overlap of the nominal run.
- **Validation against a 10× finer time step on FIREWALL's original grid:**
  - at s = 40 (9.5 ms): peak-temperature error at most 1.6 %, median 0.4 %;
  - at s = 400 (95 ms): at most 1.4 %, median 0.4 %;
  - the shallow fine zone contributes below 1 %.
- **Cost:** 539 time steps for any duration.
- **Solver tolerance.** FIREWALL's 1e-11 K Picard tolerance is below round-off for long steps, so every step used all
  50 iterations. A hook sets it to 1e-8 K, which makes the process 13-16× faster for long pulses, with an identical threshold result (16.51 MJ
  in both cases).

### One-at-a-time sweeps
*`g2b_oat.py`, figures `figs/g2b_*.png`.*

**K1 sweep.** The first triangle melts at 3.7 MJ. Melted area reaches 100 cm² at approximately 9 MJ, rising from 37 cm²
at 6.8 MJ to 615 cm² at 12.6 MJ. 

**Other knobs.** Each was swept at 1× and near-threshold energy. All 16 direction checks (melted area and a continuous
heat index against physical expectation) pass.

![oat](figs/g2b_oat.png)

### Threshold energy per knob (tornado plot)
*`g2c_tornado.py`, `fig_g2c.py`.*

**Nominal E\* = 8.66 MJ** (K1\* = 0.343). Ratio of the highest to lowest E\* over each knob's range, others nominal:

| knob | E\* at low end → high end | span |
|---|---|---|
| K3 angles × 0.5-2.5 (× 0.5-2) | 6.61 → 17.00 (14.84) MJ | 2.57× (2.24×) |
| K4 duration 0.24-96 ms | 8.66 → 17.93 MJ | 2.07× |
| K2 spectrum T 10-20 MeV | 4.99 → 8.09 MJ | 1.62× (1.73× vs J2 mono) |
| K7b near-surface F 0.67-1.2 | 11.58 → 7.64 MJ | 1.52× |
| K7a source 0.8-1.2 | 10.80 → 7.18 MJ | 1.50× |
| K6c heat capacity ± 5 % | 8.22 → 9.02 MJ | 1.10× |
| K5 start temperature 300-600 K | 8.66 → 8.06 MJ | 1.07× |
| K6k conductivity ± 5 % | 8.65 → 8.65 MJ | 1.00× |
| flagged: 2 MeV spectrum | 1.49 MJ | 0.17× nominal |

![tornado](figs/g2c_tornado.png)

### Input uncertainty versus model error
*`g3_signal.py`.*

| Batch | Samples | E\* 5-95 % range | Width of ln E\* (5-95 %) |
|---|---|---|---|
| A: physical inputs K2-K6, model error off | 300 | 6.1-16.1 MJ | 0.974 |
| B: model error K7a + K7b, J2 inputs | 200 | 7.3-12.6 MJ | 0.548 |

Both batches use Latin-hypercube samples. The width ratio is **1.78** (bootstrap 95 % CI 1.56-2.19). The input-driven spread is resolvable above model error.

### Sobol attribution and fragility
*`sobol_fragility.py`.*

**Design.** Saltelli design with N = 128 rows of a scrambled Sobol sequence, so 1280 threshold searches (about 6000
FIREWALL runs, ~5 h).
- **Estimators.** First-order: Saltelli 2010 on centred output. Total-order: Jansen. 1000 bootstrap resamples over
  rows.
- **Check.** Both estimators reproduce the Ishigami test function's analytic indices to three decimals.
- **Variance.** Var(ln E\*) = 0.104 (sd 0.32, a typical factor of 1.38).

| input | first-order S [95 %] | total-order ST [95 %] |
|---|---|---|
| K4 duration | 0.41 [0.27, 0.56] | 0.40 [0.32, 0.50] |
| K3 angles | 0.21 [0.11, 0.31] | 0.23 [0.18, 0.30] |
| K2 spectrum | 0.15 [0.04, 0.25] | 0.16 [0.13, 0.21] |
| K7a model error, source | 0.13 [0.04, 0.23] | 0.13 [0.10, 0.17] |
| K7b model error, near-surface | 0.05 [0.01, 0.09] | 0.03 [0.02, 0.04] |
| K6c heat capacity | 0.01 | 0.006 |
| K5 start temperature | 0.01 | 0.004 |
| K6k conductivity | 0.00 | 0.000 |

- **Interactions are small.** Sum of first-order indices 0.954, so interactions account for about 5 %.
- **Physics against model error.** Physical inputs K2-K6 have total 0.81; model error 0.16.
- **The fragility curve** is the empirical CDF of all 1280 E\* values with bootstrap bands. Its quantiles are in the
  headline table above.

### Robustness
*`g4_runs.py`, `g4_reweight.py`, figure `figs/g4_robustness.png`.*

**Surrogate.** ln E\* is fitted on the 1280 Sobol searches. K7a enters exactly (ln E\* = h(others) − ln k7a); h uses
degree-4 Legendre terms per input plus pairwise products, 50 terms in all.
- **Fit quality:** 10-fold cross-validated R² = 0.998, residual 1.4 % in E\*.
- **Validation:** it reproduces every direct Sobol index within its interval, and the fragility quantiles within
  0.5 %.
- **Use:** narrower input ranges are re-evaluated on the surrogate, without new FIREWALL runs.

| variant | top 3 (total-order) | K5+K6 | K7a+K7b | E at P = 5 / 50 / 95 % [MJ] |
|---|---|---|---|---|
| original ranges | K4, K3, K2 | 0.011 | 0.17 | 6.22 / 10.83 / 17.71 |
| K3 × 0.5-2 | K4, K3, K2 | 0.011 | 0.18 | 5.95 / 10.09 / 16.47 |
| K3 log-uniform | K4, K3, K2 | 0.010 | 0.17 | 5.78 / 10.03 / 16.77 |
| K4 0.24-24 ms | K3, K4, K2 | 0.013 | 0.22 | 5.98 / 9.89 / 15.60 |
| K4 0.24-2.4 ms | K3, K2, K7a | 0.014 | 0.26 | 5.48 / 8.74 / 13.97 |
| K2 T 10-15 MeV | K4, K3, K7a | 0.012 | 0.19 | 5.73 / 9.66 / 15.48 |
| model error halved | K4, K3, K2 | 0.013 | 0.05 | 6.42 / 10.78 / 17.08 |
| K7a ± 30 % | K4, K7a, K3 | 0.009 | 0.30 | 6.02 / 10.87 / 18.85 |
| K3 + K4 + K2 narrowed together | K4, K3, K7a | 0.017 | 0.28 | 5.33 / 8.25 / 12.28 |

**Checks with new FIREWALL runs:**

| check | result |
|---|---|
| time step 1e-7 s, 16 Sobol points | E\* lower by 1.0 % (median; range 0.4-1.5 %) |
| melt event = 10 cm², 128 points | E at P = 5 / 50 / 95 %: 3.91 / 7.14 / 11.94 MJ (100 cm² on the same points: 5.99 / 10.97 / 17.40); main-effect top 3 unchanged |
| melt event = 1000 cm², 128 points | 9.43 / 17.53 / 28.12 MJ; main-effect top 3 unchanged |
| K3 sweep at T = 15 MeV | E\* span 2.06× (J2 mono: 2.57×) |
| K7b at λ = 20 / 100 µm | 5 % melt energy +1.0 % / −0.1 % |
| full wall at the 3 highest-E\* points | 0 melting triangles outside the subset, at E\* and at 1.1 E\* |

**Assessment.** Each claim was tested against a fixed criterion across the nine input-range variants, the two
alternative melt-event definitions, and the numerical and model-error checks.

| claim | criterion | observed | status |
|---|---|---|---|
| 5 % melt energy ≈ 6.2 MJ | within ± 15 % under all range variants | 5.33-6.42 MJ (−14 % to +3 %) | holds |
| insensitive to numerics and model-error settings | 5 % melt energy changes < 10 % | time step −1.0 %; λ = 20 / 100 µm +1.0 % / −0.1 % | holds |
| working subset is sufficient | no melting triangle outside it | 0 at E\* and 1.1 E\* (3 highest-E\* points, full wall) | holds |
| wall properties are negligible | K5 + K6k + K6c total-order < 0.05 | ≤ 0.017 in all variants | holds |
| model error is a minority contribution | K7a + K7b total-order < 0.35 | 0.05-0.30 | holds |
| ranking independent of the melt-event definition | same top three at 10 and 1000 cm² | unchanged (main-effect shares) | holds |
| top three are {duration, angle, spectrum} | in every range variant | 5 of 9 variants | conditional |
| duration is the largest contribution | — | total-order 0.04-0.51 depending on its assumed range | conditional |
| absolute threshold energies | — | 5 % melt energy 3.9 / 6.0 / 9.4 MJ for 10 / 100 / 1000 cm² (same points) | definition-dependent |

The top-three ranking fails in two ways:
- **If all terminations are fast** (0.24-2.4 ms), duration's share falls to 0.04 and the order becomes angle,
  spectrum, source error.
- **Spectrum and FIREWALL's source error are close** (0.16 and 0.13 at the original ranges). Narrowing the spectrum
  range to T = 10-15 MeV, or widening the source error to ± 30 %, puts source error in third place.

![robustness](figs/g4_robustness.png)

---

## Limitations

- **One geometry.** All results are for the J2 strike pattern. The
  footprint (electrons land) is not varied. That is arguably the largest real-world uncertainty, and a natural
  next step.
- **K3 represents pitch angle only.** Changes in field-line inclination would also concentrate or spread the flux
  (heating per area), partly offsetting the depth effect. That is not modelled.
- **Deposition table.** The public table covers 0.5-50 MeV and 1-90° and was computed for 3° field inclination at
  7 T, J2 has about 11° at 8.2 T. Energies above 50 MeV are clamped (up to 29 % of the energy at T = 20). Angles below
  1° use the table edge.
- **The input ranges are judgement calls**, documented above and stress-tested. All probabilities are
  conditional on them.
- **FIREWALL's validity** ends at melt onset: no melt depth, melt motion or vapour shielding. Lateral conduction
  between triangles is neglected.
- **Numerical bias.** The coarser time step makes thresholds about 1 % optimistic.

---

## Reproducing the study

**Requirements.**
- Linux, or WSL2 on Windows, with build tools, CMake ≥ 3.20, HDF5 and Python 3.10+.
- Many cores help: FIREWALL parallelises over wall triangles with OpenMP.
- On WSL2, raise the memory cap in `%USERPROFILE%\.wslconfig` (for example `memory=24GB`, `processors=32`).

```bash
git clone <this repository> fw_pilot && cd fw_pilot
bash setup.sh                     # apt packages, venv in ~/fw_work/.venv, FIREWALL build + patches, J2 data (~5 min)
source ~/fw_work/.venv/bin/activate
```

Heavy files (FIREWALL build, data, run outputs) go to `$FW_WORK` (default `~/fw_work`); this folder holds only code
and figures. Run in this order. The runtimes are on an i9-14900HX with 32 threads.

| step | script | what it does | runtime |
|---|---|---|---|
| port check | `port_check.py` | speed patch identical; nominal run reproduces 555 / 567 melting triangles | ~1 min |
| G2-a | `g2a_k4.py` | long-pulse (K4) numerics check | ~1 min |
| onset | `onset_check.py` | earliest-melter diagnosis, area-based onset | seconds |
| G2-b | `g2b_oat.py`, `fig_g2b.py` | one-at-a-time sweeps, direction checks | ~6 min |
| G2-c | `g2c_tornado.py` (calls `fig_g2c.py`) | E\* per knob value, tornado | ~15 min |
| G3 | `g3_signal.py` | inputs against model error | ~2.3 h |
| Sobol | `sobol_fragility.py` | Sobol indices and fragility curve | ~5 h |
| G4 | `g4_runs.py`, then `g4_reweight.py` | robustness checks | ~75 min + 1 min |

**How the long scripts behave** (`g3_signal.py`, `sobol_fragility.py`, `g4_runs.py`):
- **Test mode.** Each has a `--test` flag: a few-minute mechanical and speed check that writes to separate `*_test*`
  files and gives meaningless results. `--fresh` (Sobol, Robustness) clears that mode's log first.
- **Resume.** Each finished search is appended to a `.jsonl` log and flushed to disk, so an interrupted run resumes
  where it stopped. A half-written last line is detected and redone.
- **Failures.** A failed search is retried once, then logged and retried on the next start.
- **Rerunning a finished script** only redraws its summary and figures.

Environment variables used only for development:
- `FW_A_EVENT`: melt-event area, used to exercise the code on small synthetic data;
- `FW_SOBOL_N`: Sobol design size.

`FW_THREADS` sets the OpenMP thread count; the default is all cores.

---

## Repository layout

| file/folder | role |
|---|---|
| `setup.sh`, `setup_fw.py` | environment, FIREWALL clone at `88e99fc`, patches and hooks, data download |
| `common.py` | paths, FIREWALL runner, config and particle I/O, fixed triangle sets, nominal config |
| `knobs.py` | the knob layer (knob setting → particle file, config, hook environment), outputs, `find_k1star` |
| `design.py` | input distributions and the Sobol design, shared by `sobol_fragility.py` and the robustness scripts |
| `port_check.py`, `g2a_k4.py`, `onset_check.py` | numerics and port checks |
| `g2b_oat.py`, `fig_g2b.py`, `g2c_tornado.py`, `fig_g2c.py` | one-at-a-time analysis |
| `g3_signal.py`, `sobol_fragility.py`, `g4_runs.py`, `g4_reweight.py` | Inputs vs model error, Sobol and fragility, robustness |
| `fw_pilot.ipynb` | Reproduction and Convergence studies (Google Colab) |
| `figs/` | all figures referenced above |
| `results/` | logs and summaries behind every number in this README. |
| `LICENSE` | MIT License |

---

## Changes to FIREWALL

The study uses FIREWALL at commit `88e99fc`. `setup_fw.py` applies four changes at build time; FIREWALL source is not
redistributed here. With the hook variables unset, the patched code reproduces the unpatched output **bit for bit**.

1. **Speed patch** (`Solver.cpp`). Sums the source only over the contiguous block of active markers. Bit-identical,
   3-5× faster.
2. **K6 hook** (`Material.cpp`). `FW_K_SCALE` and `FW_CP_SCALE` multiply conductivity and heat capacity.
3. **K7b hook** (`main.cpp`). `FW_NS_F` and `FW_NS_LAMBDA` apply the near-surface shape factor to each deposition
   profile, renormalised to keep the depth integral.
4. **Picard tolerance hook** (`Solver.cpp`). `FW_PICARD_TOL` sets the convergence tolerance; this study uses 1e-8 K
   instead of 1e-11 K.

---

## References and credits

- **FIREWALL** (ITER Organization): https://github.com/iterorganization/FIREWALL, LGPL-3.0. The FIREWALL paper
  describes the method and its Geant4/MEMENTO benchmarks.
- **J2 data** (wall mesh, JOREK runaway-electron markers, deposition maps): Zenodo, doi:10.5281/zenodo.18391920.
- **ITER first-wall tungsten study:** Plasma Phys. Control. Fusion 68, 025024, doi:10.1088/1361-6587/ae41e5.
- **Roadmap on runaway-electron damage to plasma-facing components:** Ratynskaia et al., Plasma Phys. Control. Fusion
  68, 053501.
- **Sensitivity analysis methods:**
  - A. Saltelli et al., *Variance based sensitivity analysis of model output*, Comput. Phys. Commun. 181 (2010) 259;
  - M. J. W. Jansen, Comput. Phys. Commun. 117 (1999) 35;
  - Ishigami and Homma (1990), the test function used to check the estimators.

The code in this repository is released under the MIT License. FIREWALL itself, which `setup_fw.py` downloads and
patches at build time, remains under the GNU LGPL-3.0, as does the patched build.
