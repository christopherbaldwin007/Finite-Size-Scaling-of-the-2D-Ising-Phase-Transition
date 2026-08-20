# Reproducibility

## Environment recorded at the runs described in README.md / REPORT.md

- OS: Ubuntu 24.04 (container)
- C++ compiler: g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0
- Flags: `-O3 -std=c++17` (simulate), `-O2 -std=c++17` (verify)
- Python: 3.12.3 — numpy 2.4.4, scipy 1.17.1, pandas 3.0.2, matplotlib 3.10.8
- Fortran: gfortran was NOT available in this environment (no network
  access to install it — see README Limitations #1). Source is written
  and ready to build with `gfortran` 13.x via the provided Makefile; not
  yet compiled or run.
- All C++ runs used `std::mt19937_64` seeded as given on the command line.

## Build (C++)
```bash
cd cpp/src
g++ -O3 -std=c++17 -o simulate simulate.cpp
g++ -O2 -std=c++17 -o verify verify.cpp
```

## Verify correctness before trusting any physics output
```bash
./verify
```
Checks: analytic energy/magnetization on all-up and checkerboard states for
L=4,8,16; brute-force ΔE consistency for the Metropolis local-update
formula (flip a spin for real, recompute total_energy(), diff, compare to
the O(1) formula); PBC neighbor wraparound. All 17 checks pass as of the
last run in this repo.

## Exact commands used to generate the data in this repo

```bash
cd cpp/src
mkdir -p ../../data

# L=16
./simulate --L 16 --Tmin 1.5 --Tmax 3.5 --Tsteps 61 --equil 3000 --samples 5000 --method metropolis --seed 101 --out ../../data/raw_L16_metropolis.csv
./simulate --L 16 --Tmin 1.5 --Tmax 3.5 --Tsteps 61 --equil 1000 --samples 5000 --method wolff      --seed 201 --out ../../data/raw_L16_wolff.csv

# L=32
./simulate --L 32 --Tmin 1.5 --Tmax 3.5 --Tsteps 61 --equil 3000 --samples 5000 --method metropolis --seed 102 --out ../../data/raw_L32_metropolis.csv
./simulate --L 32 --Tmin 1.5 --Tmax 3.5 --Tsteps 61 --equil 1000 --samples 5000 --method wolff      --seed 202 --out ../../data/raw_L32_wolff.csv

# L=64
./simulate --L 64 --Tmin 1.5 --Tmax 3.5 --Tsteps 61 --equil 3000 --samples 4000 --method metropolis --seed 103 --out ../../data/raw_L64_metropolis.csv
./simulate --L 64 --Tmin 1.5 --Tmax 3.5 --Tsteps 61 --equil 1000 --samples 5000 --method wolff      --seed 203 --out ../../data/raw_L64_wolff.csv

# L=128 (reduced budget — see README Limitations)
./simulate --L 128 --Tmin 1.5 --Tmax 3.5 --Tsteps 41 --equil 1500 --samples 2000 --method metropolis --seed 104 --out ../../data/raw_L128_metropolis.csv
./simulate --L 128 --Tmin 1.5 --Tmax 3.5 --Tsteps 41 --equil 500  --samples 3000 --method wolff      --seed 204 --out ../../data/raw_L128_wolff.csv

# L=256 (light statistics — see README Limitations; treat quantitatively with caution)
./simulate --L 256 --Tmin 1.5 --Tmax 3.5 --Tsteps 25 --equil 500 --samples 800  --method metropolis --seed 105 --out ../../data/raw_L256_metropolis.csv
./simulate --L 256 --Tmin 1.5 --Tmax 3.5 --Tsteps 25 --equil 200 --samples 1000 --method wolff      --seed 205 --out ../../data/raw_L256_wolff.csv

cd ../../python
python3 analysis.py --pattern "raw_L*_*.csv" --n_boot 150
python3 critical_analysis.py
```

Runtimes observed in this environment (single core, no parallelism):
L=16 metropolis ≈12s, L=16 wolff ≈3s, L=32 metropolis ≈37s, L=32 wolff ≈9s,
L=64 metropolis ≈116s, L=64 wolff ≈65s, L=128 metropolis ≈208s,
L=128 wolff ≈102s, L=256 metropolis ≈190s, L=256 wolff ≈80s.
Total simulation wall time ≈14 minutes; analysis ≈2 minutes.

## Fortran (once gfortran is available)
```bash
cd fortran
make
./verify
./simulate 64 1.5 3.5 61 3000 4000 metropolis 103 ../data/raw_L64_metropolis_fortran.csv
```
Cross-check against the C++ output statistically (same L,T -> compare
⟨E⟩, ⟨|m|⟩, χ, C_V within error bars), not bit-for-bit — gfortran's
`random_number()` and C++'s `mt19937_64` are different PRNGs, so identical
seeds do not produce identical spin trajectories.

## Regenerating figures only (if raw/summary CSVs already exist)
```bash
cd python
python3 critical_analysis.py
```
