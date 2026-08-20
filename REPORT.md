# Finite-Size Scaling and Critical Phenomena in the 2D Ising Model

## Abstract

We implement Metropolis and Wolff Monte Carlo simulations of the
two-dimensional Ising model on periodic square lattices (L = 16 to 256) and
ask whether independently-verified simulation code can recover the exact
Onsager critical temperature (T_c = 2.269185...) and critical exponents
(β=1/8, γ=7/4, ν=1) via finite-size scaling. Using Binder-cumulant
crossings we estimate T_c = 2.2636 ± 0.0070 (0.8σ from exact), and from a
power-law fit of the susceptibility peak we estimate γ/ν = 1.660 against
an exact value of 1.750. We show that estimate quality is limited less by
the physics than by Monte Carlo sample budget: Metropolis's integrated
autocorrelation time near T_c leaves only ~6-30 effective independent
samples per temperature at our sample counts, while the Wolff cluster
algorithm — whose acceptance probability we also derive and implement —
decorrelates almost every step, making it the more reliable estimator by
2-3 orders of magnitude. We document a concrete case (L=256) where an
under-equilibrated run produces a susceptibility peak that *decreases*
with system size, the opposite of the true finite-size scaling law, and
exclude it from quantitative fits rather than paper over it.

## 1. Question

Can independently implemented Monte Carlo simulations recover the known
critical temperature and critical exponents of the two-dimensional Ising
universality class, and how do finite lattice size, sampling algorithm,
and finite Monte Carlo sample budget bias the estimates?

## 2. Model and methods

**Hamiltonian.** H = −J Σ_⟨i,j⟩ s_i s_j on an L×L square lattice with
periodic boundary conditions, s_i ∈ {−1,+1}, J=1, k_B=1, no external field.
Every site has exactly 4 neighbors and there are 2L² distinct bonds.

**Metropolis dynamics.** Single-spin-flip attempts, N per sweep. The local
energy change from flipping site i is ΔE = 2·J·s_i·Σ_neighbors(s_j) — an
O(1) formula that we verify against a brute-force before/after
`total_energy()` diff (see §3). Acceptance probability
min(1, exp(−ΔE/T)).

**Wolff dynamics.** A single-cluster update: seed a random site, grow the
cluster by adding same-spin neighbors with probability
p_add = 1 − exp(−2J/T), then flip the entire cluster. This is the standard
construction that satisfies detailed balance for the Ising Hamiltonian and
is specifically designed to suppress critical slowing down, since cluster
size self-adjusts to the diverging correlation length near T_c.

**Observables**, computed from raw per-sample time series (not
pre-averaged, so downstream analysis can properly account for
autocorrelation):
- ⟨|m|⟩, magnetization per site (absolute value used to avoid the
  spontaneous-symmetry-breaking sign ambiguity in a finite simulation)
- χ = (N/T)(⟨m²⟩ − ⟨|m|⟩²)
- C_V = (1/(N T²))(⟨E²⟩ − ⟨E⟩²)
- U_L = 1 − ⟨m⁴⟩/(3⟨m²⟩²), the Binder cumulant

**Autocorrelation.** Integrated autocorrelation time τ_int = 0.5 +
Σ_{t=1}^{M} ρ(t), with ρ computed via FFT and the summation window M
chosen self-consistently (Sokal windowing: smallest M with M ≥ c·τ_int(M),
c=5) so that noise in the ρ(t) tail at large lag does not dominate the sum.

**Uncertainty.** Block bootstrap with block length ≈ 2τ_int: resampling
whole blocks (rather than individual samples) with replacement preserves
short-range correlation structure within a block, giving honest error bars
on correlated MC data rather than treating raw samples as i.i.d.

**T_c estimation.** The Binder cumulant is designed to be (to leading
order) L-independent at T_c, so curves U_L(T) for different L should cross
near the true T_c. We locate pairwise crossings between successive L via
linear interpolation and root-finding, and average.

**γ/ν estimation.** We fit ln(χ_max(L)) = (γ/ν)·ln(L) + const by ordinary
least squares — a genuine fit to simulation output, not a value assumed
in advance.

## 3. Correctness verification (before any physics is trusted)

Both `cpp/src/verify.cpp` and `fortran/src/verify.f90` (source written;
Fortran not yet compiled/run — see Limitations) implement the same suite:

1. **All-up state**, analytically E = −2L², M = L² — checked for
   L = 4, 8, 16.
2. **Checkerboard (Néel) state**, analytically E = +2L², M = 0 — checked
   for the same L (even L only, so the pattern is PBC-consistent).
3. **Brute-force ΔE**: for 50 random sites at L=16 and L=4, we flip the
   spin for real, recompute `total_energy()` from scratch, diff, flip
   back, and compare to the O(1) formula 2·s·Σneighbors. This is a
   genuinely independent check — it does not reuse the formula being
   tested — and confirms the Metropolis accept/reject step is evaluating
   the correct energy change.
4. **PBC wraparound**: confirms that site (0,0)'s neighbor set correctly
   includes the periodic images at (L−1,0) and (0,L−1).

All checks pass (verified in this environment for the C++ implementation;
17/17 checks green as of the last run).

## 4. Results

### 4.1 Observables across lattice sizes (Figure 1)

⟨|m|⟩(T), χ(T), C_V(T), and U_L(T) for Metropolis data at L=16-256 show
the expected qualitative signatures of a continuous phase transition:
a sharp drop in magnetization, peaks in χ and C_V that sharpen with L,
and Binder curves that are flat away from T_c but drop sharply through it.
The L=256 curve is visibly anomalous (see §5).

### 4.2 T_c from Binder crossings

Using Wolff data (see §4.4 for why) restricted to the well-equilibrated
sizes L=16,32,64,128:

| Crossing | T_c estimate |
|---|---|
| L=16,32 | 2.2678 |
| L=32,64 | 2.2694 |
| L=64,128 | 2.2537 |
| **Mean ± std** | **2.2636 ± 0.0070** |

Exact T_c = 2.269185. Our estimate is within 0.8 standard deviations.
Including the under-equilibrated L=256 point shifts the mean to
2.2784 ± 0.0263 — both the shift and the ~4x larger spread are symptoms
of the L=256 sampling problem, not a better or worse physical answer.

### 4.3 γ/ν from susceptibility peak scaling (Figure: `fig_gamma_fit.png`)

Fitting ln(χ_max) vs ln(L) for Wolff data at L=16,32,64,128 (a full decade
in L) gives a fitted slope of **1.660**, against an exact γ/ν = 1.750 — a
clean, nearly perfectly linear fit (visually near-zero scatter around the
regression line) that is ~5% low. Under-equilibrated L=256 is excluded
(§5); including it would produce a spuriously *lower* slope since χ_max
actually decreases at L=256.

### 4.4 Autocorrelation and critical slowing down (Figure 6)

At every lattice size tested, Wolff's integrated autocorrelation time
near T_c is 2-3 orders of magnitude smaller than Metropolis's — e.g. at
L=64, τ_Metropolis ≈ 59 sweeps vs. τ_Wolff ≈ 0.3 cluster updates. This
directly reflects the design intent of the cluster algorithm: it flips
correlated regions in one move rather than requiring O(τ) local flips to
achieve the same decorrelation.

Because of this, Metropolis's effective independent sample count near T_c
(sample count / 2τ_int) at our sample budget is only ~6-30, which is too
few for a reliable Binder crossing or χ_max estimate — this is why §4.2
and §4.3 use Wolff data rather than Metropolis data.

### 4.5 Finite-size scaling collapse

Plotting |m|·L^(β/ν) against (T−T_c)·L^(1/ν), and χ·L^(−γ/ν) against the
same x-axis, using the *exact* exponents as the scaling ansatz (not fitted
values), the L=16,32,64,128 curves collapse onto a single curve to good
visual accuracy — a strong qualitative confirmation that the simulated
system is in the 2D Ising universality class. L=256 does not collapse,
consistent with §5.

## 5. Limitations — an under-equilibrated large lattice, in detail

Given the sandboxed compute environment this project was built in, L=256
runs used substantially reduced equilibration/sample budgets relative to
L≤128 (Metropolis: 500 equil sweeps / 800 samples vs. 3000/4000-5000 at
smaller L; Wolff: 200 equil steps / 1000 samples vs. 1000-3000 elsewhere).
The consequences are visible and diagnosable, not hidden:

- ⟨|m|⟩ at L=256, T=1.5 (deep in the ordered phase, where an equilibrated
  system should show ⟨|m|⟩ ≈ 1) is only ≈0.92, and decays with an
  unphysical shape at low T rather than staying near 1 — a signature of a
  ferromagnetic domain structure that has not finished coarsening from
  the random initial condition.
- χ(T) for L=256 is noisy and elevated well below T_c, where an
  equilibrated system should show χ ≈ 0.
- χ_max(L=256) ≈ 61.6, *below* χ_max(L=128) ≈ 195.9 — finite-size scaling
  predicts χ_max should strictly increase with L (as L^(γ/ν)). A
  decreasing peak is not a physical result at any temperature range or
  algorithm; it is diagnostic of insufficient equilibration/sampling.

Because this artifact is identifiable and its cause understood, we exclude
L=256 from the quantitative T_c and γ/ν fits rather than including it and
degrading the fit. This is a genuine limitation of the compute budget
available when this report was produced, not of the algorithm or model —
REPRODUCIBILITY.md gives the exact commands to re-run L=256 with a larger
budget on a machine with more time available.

A second, related limitation: the Metropolis-vs-Wolff τ_int(L) figure
shows Metropolis τ_int *decreasing* with L near T_c, the opposite of the
expected critical-slowing-down power law τ ~ L^z (z≈2.17 for local
dynamics). We attribute this to the same root cause — the windowed τ_int
estimator is biased low when the available sample count is not large
relative to the true τ, which is precisely the regime our L=128/256
Metropolis runs are in. That figure should therefore be read qualitatively
(Wolff is dramatically faster at every L) rather than as a precise
measurement of the dynamical exponent z.

Finally, the Fortran implementation (`fortran/src/`) was written to
mirror the C++ algorithm exactly but has not been compiled or run in this
environment: no network access was available to install `gfortran`
(`apt-get install gfortran` returned 403 from both Ubuntu archive
mirrors). The correctness suite and simulation runner are ready to build
via the included Makefile; this should be done, and its output compared
statistically (not bit-for-bit, since the PRNGs differ) against the C++
output, before any claim of a cross-language cross-check is made on a
resume or in a portfolio writeup.

## 6. What would strengthen this further

1. Compile and run the Fortran implementation; add the C++/Fortran
   statistical cross-check plot the original project plan called for.
2. Re-run L=256 with equilibration/sample budgets matched to L=128 (this
   is a compute-time constraint, not a code constraint — the same
   `simulate` binary and commands apply, just with larger `--equil` and
   `--samples`).
3. Fit ν independently (e.g. via the L-dependence of the Binder-crossing
   T_c estimates, or a joint 3-parameter collapse fit) rather than fixing
   it at the exact value for the collapse plot.
4. Bootstrap the Binder-crossing T_c estimates themselves, rather than
   only bootstrapping the observables that feed into them.
5. Benchmark C++ vs. Fortran runtime/scaling as originally scoped, once
   both are running.

## 7. Reproducibility

Exact commands, software versions, and observed runtimes are in
[`REPRODUCIBILITY.md`](REPRODUCIBILITY.md).
