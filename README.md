# Cayley--Smith SMDE (MATLAB Reproducibility Package)

This standalone MATLAB package reproduces **all** numerical experiments, process-tree memory measurements, and publication figures for:

> *Efficient and Accurate Iterative Algorithms for the Sylvester Matrix Differential Equation*  
> Journal of the Franklin Institute (Manuscript ID: `FI-D-26-00939R1`).

**Repository:** <https://github.com/continuezoz/Cayley-Smith-SMDE>  
**License:** MIT (see [`LICENSE`](LICENSE))

## Software Environment
- **Tested on:** MATLAB R2026b (`26.2.0.3491903`, Update 4) on Windows (Intel Core Ultra 9 185H).
- **Toolboxes:** No extra toolboxes are required for the unified Cayley--Smith solver, fast shift optimizer, Bartels--Stewart (`sylvester` + `expm`), multi-shift ADI, matrix-form BDF2/ROS2, or figure export.

## Repository Structure

```text
Cayley-Smith-SMDE/
├── README.md
├── LICENSE
├── .gitignore
├── setup_paths.m                     # Adds src/** and experiments/** to MATLAB path
├── src/
│   ├── core/                         # Proposed unified Cayley–Smith solver & shift optimization
│   │   ├── solveUnifiedCayleySMDE.m
│   │   ├── optimalJointCayleyShiftFast.m
│   │   ├── optimalJointCayleyShift.m
│   │   ├── evaluateCayleyFactor.m
│   │   └── propagateFromSteadyState.m
│   ├── baselines/                    # Direct, ADI, matrix-form ODE, and Krylov baselines
│   │   ├── solveSylvesterExpm.m
│   │   ├── solveAdiExpm.m
│   │   ├── solveMatrixBDF2.m
│   │   ├── solveMatrixROS2.m
│   │   ├── solveEGAExpGlobal.m
│   │   ├── solveEBAExp.m
│   │   └── materializeTrajectory.m
│   └── utils/                        # Case builders, Matrix Market reader, error metrics
│       ├── buildScalingCase.m
│       ├── buildBoundaryCase.m
│       ├── buildSensitivityCase.m
│       ├── readMatrixMarket.m
│       └── trajectoryErrors.m
├── experiments/
│   ├── verification/
│   │   └── verify_and_pilot.m
│   ├── benchmarks/
│   │   ├── run_r3_unify_all.m
│   │   ├── run_r3_consensus.m
│   │   ├── run_r3_final_closure.m
│   │   ├── run_r3_experiments.m
│   │   └── run_r3_supplements.m
│   ├── memory/
│   │   ├── run_r3_memory.ps1
│   │   └── run_r3_memory_krylov.ps1
│   └── plotting/
│       ├── generate_r3_figures.m
│       └── generate_r3_unified_figures.m
└── data/
    ├── matrices/                     # Six SuiteSparse / Harwell–Boeing .mtx files
    │   ├── 1138_bus.mtx
    │   ├── bcsstk01.mtx
    │   ├── bcsstk02.mtx
    │   ├── bcsstk04.mtx
    │   ├── bcsstk27.mtx
    │   └── bcsstm22.mtx
    └── results/                      # Recorded cold-process memory CSVs (+ generated .mat outputs)
        ├── r3_memory.csv
        └── r3_memory_krylov.csv
```

## Paper Section to Script Mapping

| Paper Section / Artifact | Script(s) | Output |
| --- | --- | --- |
| Shift optimizer verification (62 configs) | `experiments/verification/verify_and_pilot.m` | Console audit ($\max|\Delta\phi| = 2.22\times 10^{-16}$) |
| Sections 5.1–5.3, 5.6, 5.7 (Tables 5.1–5.2, 5.6–5.11; Figs. 5.1, 5.6–5.8) | `experiments/benchmarks/run_r3_unify_all.m` | `data/results/r3_unified_all.mat` |
| Section 5.2 Krylov memory (Table 5.3) | `experiments/memory/run_r3_memory_krylov.ps1` | `data/results/r3_memory_krylov.csv` |
| Sections 5.4–5.5 (Tables 5.4–5.5; Figs. 5.2–5.3) | `experiments/benchmarks/run_r3_consensus.m` | `data/results/r3_consensus.mat` |
| Section 5.4 `Stiff-NS` & cached-Schur switched (Table 5.4 bottom) | `experiments/benchmarks/run_r3_final_closure.m` | `data/results/r3_final_closure.mat` |
| Section 5.4 matrix-form memory (Fig. 5.4) | `experiments/memory/run_r3_memory.ps1` | `data/results/r3_memory.csv` |
| Section 5.5 rounding/conditioning sweep (Fig. 5.5) | `experiments/benchmarks/run_r3_experiments.m` | `data/results/r3_results.mat` |
| Section 5.8 flexible antenna & 14-state LQR (Tables 5.13–5.14; Fig. 5.9) | `experiments/benchmarks/run_r3_supplements.m` | Updates `r3_results.mat` (or `r3_supplements_standalone.mat`) |
| Vector PDF & 300-dpi PNG figures (`Fig. 5.1`–`5.9`) | `experiments/plotting/generate_r3_figures.m`, `generate_r3_unified_figures.m` | `figures/*.pdf`, `figures_png/*.png` |

## Quick Reproduction

Start MATLAB in the repository root and run:
```matlab
setup_paths;                 % Adds src/** and experiments/** to the MATLAB path
verify_and_pilot();          % Shift optimizer verification (62 configs)
run_r3_experiments();        % Rounding/conditioning sweep -> data/results/r3_results.mat
run_r3_supplements();        % Two-switch flexible antenna & 14-state LQR simulation
run_r3_consensus();          % Sections 5.4-5.5 -> data/results/r3_consensus.mat
run_r3_final_closure();      % Stiff-NS & cached-Schur switched -> data/results/r3_final_closure.mat
run_r3_unify_all('all');     % Sections 5.1-5.3, 5.6-5.7 -> data/results/r3_unified_all.mat
```

On Windows PowerShell (override `$env:MATLAB_EXE` if `matlab` is not on `PATH`):
```powershell
powershell -ExecutionPolicy Bypass -File experiments\memory\run_r3_memory.ps1
powershell -ExecutionPolicy Bypass -File experiments\memory\run_r3_memory_krylov.ps1
```

Then export all vector PDF figures and 300-dpi PNG previews:
```matlab
generate_r3_figures();
generate_r3_unified_figures();
```

## Module Overview

### `src/core/`
- `solveUnifiedCayleySMDE.m` — Unified Algorithm 1 supporting `'term'` ($O(n)$), `'block'` ($O(\sqrt{n})$), and `'doubling'` (squared Smith, $O(\log n)$) kernels, single-LU Cayley formation, exact $\phi(q)$ truncation order (Proposition 3.5), scale-invariant relative target $\tau_{\mathrm{rel}}$ (Eq. (3.6)), optional 20-step Arnoldi Ritz shifts, switched-system caching (`precompEigA/B`, `precompExpA/B`), built-in `residualContinue` doubling continuation (`true` by default for `'doubling'`), and stage-by-stage timing breakdown.
- `optimalJointCayleyShiftFast.m` — Exact $O((l+m)\log(l+m))$ upper-envelope global joint Cayley-shift optimizer (Proposition 3.2, Remark 3.3).
- `optimalJointCayleyShift.m` — Exhaustive pairwise baseline optimizer used for independent numerical verification.
- `evaluateCayleyFactor.m` — Evaluates the joint spectral factor $\phi(q)$.
- `propagateFromSteadyState.m` — Propagates trajectories from a steady-state matrix via $e^{A\delta_T}$ and $e^{B\delta_T}$.

### `src/baselines/`
- `solveSylvesterExpm.m` — Bartels--Stewart (`sylvester`) + `expm` baseline (Bouhamidi et al., 2024).
- `solveAdiExpm.m` — Dense multi-shift ADI with joint-interval Wachspress shifts on the union negative-real spectral interval (Wachspress, 2013), conjugate-closed Penzl greedy shifts for complex spectra (Penzl, 2000, Algorithm 5.1), and per-sweep residual checks + `expm`.
- `solveMatrixBDF2.m` — Matrix-form BDF2 with precomputed real Schur decompositions ($O(l^2+m^2+lm)$ storage).
- `solveMatrixROS2.m` — Matrix-form L-stable 2-stage Rosenbrock (ROS2, Verwer et al., 1999; $\gamma = 1-1/\sqrt{2}$) with precomputed real Schur decompositions ($O(l^2+m^2+lm)$ storage).
- `solveEGAExpGlobal.m` — Extended global Arnoldi exponential method (Sadek et al., 2020) with optional `maxWallTime` timeout guard.
- `solveEBAExp.m`, `materializeTrajectory.m` — Extended block-Arnoldi exponential-integral baseline (Hached and Jbilou, 2018).

### `src/utils/`
- `buildScalingCase.m`, `buildBoundaryCase.m`, `buildSensitivityCase.m` — Deterministic benchmark case builders.
- `readMatrixMarket.m` — Matrix Market (`.mtx`) sparse/dense matrix loader.
- `trajectoryErrors.m` — Frobenius/spectral trajectory error metrics (`RFD_F`, `REN`).

## Baseline Solver Settings Summary
- **Unified Algorithm 1 (`term`/`block`/`doubling`):** Single LU factorization per coefficient matrix; exact $O((l+m)\log(l+m))$ joint shift optimizer; exact $\phi(q)$ bound ($M_D=1$ default); scale-invariant target $\tau_{\mathrm{rel}}$; `residualContinue` enabled by default for `'doubling'` (`false` for `'term'`/`'block'`, `maxContinueSteps=8`; pass `'residualContinue', false` to disable for ablation).
- **Bartels--Stewart:** MATLAB `sylvester(A, B, -C)` followed by `expm(A*dt)` / `expm(B*dt)` propagation.
- **Multi-shift ADI:** Dense multi-shift ADI (`numShifts=8`, `12` on N1 audit) using joint-interval Wachspress shifts on the union negative-real spectral interval, conjugate-closed Penzl greedy shifts for complex spectra, and per-sweep residual checks (`checkEvery=nS`).
- **Matrix-form BDF2 / ROS2:** Real Schur forms precomputed once (`schur(A,'real')`, `schur(B,'real')`), solving shifted Sylvester steps in Schur coordinates so principal storage is $O(l^2+m^2+lm)$.
- **EGA-exp / EBA-exp:** Two reorthogonalization passes, differential-residual stopping tolerance `1e-8`, max steps `30` (EGA-exp) / `70` (EBA-exp), quadrature tolerances `1e-10/1e-12`, SVD relative truncation `1e-12` (EBA-exp).
