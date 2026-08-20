# Finite-Size Scaling and Critical Phenomena in the 2D Ising Model

**Question:** Can independently implemented Monte Carlo simulations recover
the known critical temperature and critical exponents of the two-dimensional
Ising universality class, and how do finite lattice size, sampling algorithm,
and sample budget bias the estimates?

This repository simulates the 2D Ising model (periodic boundary conditions,
J=1, h=0) with both single-spin-flip Metropolis and Wolff cluster updates
across L = 16, 32, 64, 128, 256, and extracts the critical temperature and
critical exponents from finite-size scaling, cross-checking against the
exact Onsager solution.

## Results summary

- **T_c estimate (Binder-cumulant crossings, Wolff data, L=16-128):**
  **2.2636 ± 0.0070**, vs. exact T_c = 2.269185 (within 0.8σ).
- **γ/ν estimate (χ_max(L) power-law fit, Wolff data, L=16-128):**
  **1.660**, vs. exact γ/ν = 1.750 (~5% low).
- **Finite-size scaling collapse** of |m| and χ using the exact exponents
  (β=1/8, γ=7/4, ν=1) as the ansatz: L=16-128 curves collapse cleanly;
  L=256 does not (see Limitations).
- **Critical slowing down:** Wolff's integrated autocorrelation time near
  T_c is 2-3 orders of magnitude smaller than Metropolis's at every L
  tested (e.g. at L=64: τ_Metropolis ≈ 59 sweeps vs τ_Wolff ≈ 0.3 cluster
  updates).

Full numeric writeup: [`data/critical_results.txt`](data/critical_results.txt).
Technical report: [`REPORT.md`](REPORT.md).

## Repository layout

```
cpp/src/ising.hpp       Lattice class: PBC, Metropolis sweep, Wolff cluster update
cpp/src/verify.cpp       Correctness suite (analytic energy checks, brute-force dE, PBC)
cpp/src/simulate.cpp     Temperature-sweep runner -> raw per-sample CSV

fortran/src/ising_mod.f90  Independent Fortran port of the same algorithm
fortran/src/verify.f90     Fortran correctness suite (mirrors cpp/src/verify.cpp)
fortran/src/simulate.f90   Fortran temperature-sweep runner (same CSV schema)
fortran/Makefile

python/analysis.py          Per-(L,method) observables: autocorrelation time,
                             <|m|>, χ, C_V, Binder cumulant, block-bootstrap CIs
python/critical_analysis.py Combines summaries -> figures, Tc estimate,
                             exponent fit, scaling collapse

data/raw_L*_*.csv       Raw per-sample time series (generated, gitignored)
data/summary_L*_*.csv   Per-temperature observable summaries (generated)
data/critical_results.txt  Final numeric results + limitations
figures/                Generated plots (gitignored; regenerate via commands below)
```

## Method

**Hamiltonian:** H = −J Σ_⟨i,j⟩ s_i s_j, J=1, k_B=1, no field.

**Metropolis:** single-spin-flip, ΔE = 2·J·s_i·Σ(neighbors), accept if
ΔE≤0 or with probability exp(−ΔE/T).

**Wolff:** single-cluster algorithm, bond-acceptance probability
p_add = 1 − exp(−2J/T), which eliminates critical slowing down (cluster
size self-adjusts to the correlation length).

**Observables**, computed per temperature from raw (not pre-averaged) MC
time series:
- ⟨|m|⟩ — magnetization per site
- χ = (N/T)(⟨m²⟩ − ⟨|m|⟩²) — susceptibility
- C_V = (1/(N T²))(⟨E²⟩ − ⟨E⟩²) — specific heat
- U_L = 1 − ⟨m⁴⟩/(3⟨m²⟩²) — Binder cumulant

**Autocorrelation:** integrated autocorrelation time τ_int via the
Sokal self-consistent windowing estimator (window M chosen adaptively so
M ≥ c·τ_int(M), c=5) on the FFT-computed autocorrelation function.

**Uncertainty:** block bootstrap with block size ≈ 2τ_int, so error bars
account for sample correlation rather than treating raw MC samples as
independent.

**T_c estimation:** pairwise linear-interpolation root-finding on Binder
cumulant curves U_L(T) for successive L, which should cross near T_c
independent of L (standard finite-size-scaling technique).

**γ/ν estimation:** linear fit of ln(χ_max) vs ln(L) — a genuine fit to
simulation output, not a hardcoded exponent.

## Reproducibility

See [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) for exact build/run commands
and the recorded software environment. Quick start:

```bash
# 1. Build and verify the C++ engine
cd cpp/src
g++ -O3 -std=c++17 -o simulate simulate.cpp
g++ -O2 -std=c++17 -o verify verify.cpp
./verify                                    # must print ALL CHECKS PASSED

# 2. Run a simulation (example: L=64, Metropolis)
./simulate --L 64 --Tmin 1.5 --Tmax 3.5 --Tsteps 61 \
           --equil 3000 --samples 4000 --method metropolis \
           --seed 103 --out ../../data/raw_L64_metropolis.csv

# 3. Analyze
cd ../../python
python3 analysis.py --pattern "raw_L64_*.csv"
python3 critical_analysis.py
```

Fortran build (requires gfortran; not available in the sandbox this repo
was developed in — see Limitations):
```bash
cd fortran
make
./verify
./simulate 64 1.5 3.5 61 3000 4000 metropolis 103 ../data/raw_L64_metropolis_fortran.csv
```

## Limitations (stated plainly, not glossed over)

1. **Fortran was written but not compiled/run in this environment.** The
   sandbox this project was built in has no network access, so `gfortran`
   could not be installed (`apt-get install gfortran` fails with 403s on
   both archive mirrors). The Fortran source mirrors the C++ algorithm
   line-for-line (same neighbor-sum definition, same ΔE formula, same
   Wolff bond-acceptance probability, same CSV schema) and a correctness
   suite (`fortran/src/verify.f90`) mirroring the C++ one is included, but
   neither has actually been executed. **Compile and run it before citing
   Fortran cross-check results anywhere** — see REPRODUCIBILITY.md.
   Because gfortran's intrinsic RNG differs from C++'s `mt19937_64`, even
   a successful cross-check is necessarily statistical (matching observable
   distributions at the same L,T), not bit-identical trajectories.

2. **L=256 statistics are light.** Given this environment's runtime budget,
   L=256 used far fewer equilibration sweeps/samples than L=16-128
   (Metropolis: 500 equil / 800 samples vs. 3000/4000-5000 at smaller L;
   Wolff: 200 equil / 1000 samples). The result is visible under-
   equilibration: ⟨|m|⟩ at L=256, T=1.5 is ≈0.92 instead of the ≈1.0 an
   equilibrated ferromagnetic ground state should show, χ is noisy well
   below T_c, and χ_max(L=256) actually *drops* below χ_max(L=128) — a
   sampling artifact, not physics. L=256 is therefore excluded from the
   quantitative T_c and γ/ν fits (both use L=16-128 only) and from the
   scaling-collapse read as anything but qualitative.

3. **Metropolis effective sample sizes near T_c are small at this sample
   budget.** τ_int for Metropolis near T_c ranges from ≈60 sweeps (L=64)
   to ≈400+ (L=16, ironically — see below), leaving only ~6-30 effective
   independent samples per temperature at the given sample counts. All
   quantitative T_c and exponent estimates in this repo therefore use
   Wolff data, which decorrelates almost every step near T_c. The
   Metropolis-vs-Wolff τ_int(L) comparison figure
   (`figures/fig6_autocorrelation.png`) should be read qualitatively
   (Wolff is 2-3 orders of magnitude faster at every L) rather than as a
   precise measurement of the Metropolis dynamical exponent z, since the
   windowed τ_int estimator itself is biased at low effective sample
   counts — visible as τ_Metropolis *decreasing* with L in that figure,
   which is the opposite of the true critical-slowing-down power law.

4. **T range and grid are fixed, not adaptively refined near T_c.** A
   finer, adaptively-refined temperature grid right at the Binder crossing
   would tighten the T_c estimate further.

None of this invalidates the qualitative result — the physics comes
through clearly (sharp magnetization drop, χ and C_V peaks, Binder
crossings, clean scaling collapse at L≤128, dramatic Wolff speedup) — but
the quantitative numbers above should be read with these caveats, and
tightened with longer runs before going into anything more formal than a
resume bullet or a portfolio repo.

## Next steps to strengthen this further

- Compile and run the Fortran implementation; add a cross-check plot/table
  comparing C++ vs. Fortran observable distributions at fixed (L,T).
- Re-run L=256 with equilibration/sample counts matched to L=128 (needs
  more wall-clock time / a machine, not just more code).
- Refine the temperature grid near T_c for a tighter Binder crossing.
- Fit ν directly (currently fixed at its exact value in the collapse) via
  the T_c(L) shift or a joint fit, rather than only fitting γ/ν.
- Add error bars on the T_c crossings themselves (currently point estimates
  from bootstrap-derived Binder curves, not bootstrapped crossings).

## Figures

<img width="1650" height="1350" alt="fig1-4_observables" src="https://github.com/user-attachments/assets/c86d12ba-b1e9-4bfa-a226-5416d29e0f09" />

<img width="1650" height="675" alt="fig5_scaling_collapse" src="https://github.com/user-attachments/assets/daa41048-fbb1-4ff8-919d-de691f6969bd" />

<img width="900" height="675" alt="fig6_autocorrelation" src="https://github.com/user-attachments/assets/fb08c2f6-21fb-4811-b73a-a72ea3904d83" />

<img width="825" height="675" alt="fig_gamma_fit" src="https://github.com/user-attachments/assets/fa3cc1f3-cdfc-4e66-98d1-1e8fac7a5218" />
