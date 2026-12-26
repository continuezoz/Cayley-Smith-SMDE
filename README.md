# Cayley--Smith SMDE (MATLAB Reproducibility Package)

This standalone MATLAB package reproduces **all** numerical experiments, process-tree memory measurements, and publication figures for:

> *Efficient and Accurate Iterative Algorithms for the Sylvester Matrix Differential Equation*  
> Journal of the Franklin Institute (Manuscript ID: `FI-D-26-00939R1`).

**Repository:** <https://github.com/continuezoz/Cayley-Smith-SMDE>  
**License:** MIT (see [`LICENSE`](LICENSE))

## Software Environment
- **Tested on:** MATLAB R2026b (`26.2.0.3386108`) on Windows (Intel Core Ultra 9 185H).
- **Toolboxes:** No extra toolboxes are required for the unified Cayley--Smith solver, fast shift optimizer, Bartels--Stewart (`sylvester` + `expm`), multi-shift ADI, matrix-form BDF2/ROS2, or figure export.

## Repository Structure
- `src/`
  - `optimalJointCayleyShiftFast.m` — Exact $O((l+m)\log(l+m))$ upper-envelope global joint Cayley-shift optimizer (Proposition 3.2, Remark 3.3).
  - `optimalJointCayleyShift.m` — Exhaustive pairwise baseline optimizer used for independent numerical verification.
  - `solveUnifiedCayleySMDE.m` — Unified Algorithm 1 supporting `'term'` ($O(n)$), `'block'` ($O(\sqrt{n})$), and `'doubling'` (squared Smith, $O(\log n)$) kernels, single-LU Cayley formation, exact $\phi(q)$ truncation order (Proposition 3.5), scale-invariant relative target $\tau_{\mathrm{rel}}$ (Eq. (3.6)), optional 20-step Arnoldi Ritz shifts, switched-system caching (`precompEigA/B`, `precompExpA/B`), built-in `residualContinue` doubling continuation, and stage-by-stage timing breakdown.
  - `solveSylvesterExpm.m` — Bartels--Stewart (`sylvester`) + `expm` baseline (Bouhamidi et al., 2024).
  - `solveAdiExpm.m` — Dense multi-shift ADI (Simoncini, 2016 formulation with Penzl-style shifts) + `expm`.
  - `solveMatrixBDF2.m` — Matrix-form BDF2 with precomputed real Schur decompositions ($O(l^2+m^2+lm)$ storage).
  - `solveMatrixROS2.m` — Matrix-form L-stable 2-stage Rosenbrock (ROS2, Verwer et al., 1999; $\gamma = 1-1/\sqrt{2}$) with precomputed real Schur decompositions ($O(l^2+m^2+lm)$ storage).
  - `solveEGAExpGlobal.m` — Extended global Arnoldi exponential method (Sadek et al., 2020) with optional `maxWallTime` timeout guard.
  - `solveEBAExp.m`, `materializeTrajectory.m` — Extended block-Arnoldi exponential-integral baseline (Hached and Jbilou, 2018).
  - Problem builders & utilities: `buildScalingCase.m`, `buildBoundaryCase.m`, `buildSensitivityCase.m`, `evaluateCayleyFactor.m`, `propagateFromSteadyState.m`, `readMatrixMarket.m`, `trajectoryErrors.m`.
- `benchmarks/`
  - `verify_and_pilot.m` — Verifies the $O((l+m)\log(l+m))$ shift optimizer against exhaustive enumeration across 62 configurations (max $|\Delta\phi| = 2.22\times 10^{-16}$).
  - `run_r3_unify_all.m` — Reproduces Sections 5.1–5.3, 5.6, and 5.7 in MATLAB R2026b (`'all'`, `'u123'`, `'u45'`, `'u5'`, `'u5_small'`, or `'u5_large'`), saving `data/r3_unified_all.mat`: 100×80 repeatability (Table 5.1), eight-size scaling (Table 5.2), shift & tolerance sensitivity (Fig. 5.1), 12 challenging 20×16 tests (Table 5.6), and all 18 standard matrix benchmark configurations + baselines + `N3` resource probes (Tables 5.7–5.11, Figs. 5.6–5.8).
  - `run_r3_consensus.m` — Reproduces Sections 5.4–5.5 in MATLAB R2026b, saving `data/r3_consensus.mat`: 62-config + multiscale shift audit, `bcsstk01.mtx` N1 forensic audit, symmetric/non-symmetric/strongly rectangular scaling with median stage breakdowns (Table 5.4, Fig. 5.3), 20-step Arnoldi Ritz shifts, five-regime switched-system amortization, work-precision diagrams (Fig. 5.2), and strong nonnormal / defective Jordan / near-imaginary-axis stress tests with $\epsilon$-pseudospectral abscissas (Table 5.5).
  - `run_r3_final_closure.m` — Verifies the `residualContinue` default for `'doubling'` (`Defective-Jordan`), runs stiff non-symmetric `Stiff-NS` scaling (`400×320`, `800×640`, $\alpha=-0.01$, bottom rows of Table 5.4), and benchmarks the 3-way five-regime `1000×800` switched system including custom cached-Schur Bartels--Stewart (`data/r3_final_closure.mat`).
  - `run_r3_experiments.m` — Generates rounding/conditioning sweeps (Fig. 5.5) and auxiliary R2026b results (`data/r3_results.mat`).
  - `run_r3_supplements.m` — Reproduces the two-switch six-mode NASA-TP-2484 flexible-antenna simulation and 14-state closed-loop LQR tracking validation (Section 5.8, Fig. 5.9, Tables 5.13–5.14).
  - `run_r3_memory.ps1` — Portable cold-process Windows process-tree working-set profiling for all six matrix-form solvers at `320×256`, `640×512`, and `1000×800` (Fig. 5.4).
  - `run_r3_memory_krylov.ps1` — Portable cold-process Windows process-tree working-set profiling for `term`, `block`, `doubling`, `EGA-exp`, and `EBA-exp` at `160×128`, `320×256`, and `640×512` (Table 5.3).
  - `generate_r3_figures.m` & `generate_r3_unified_figures.m` — Export vector PDF and 300-dpi PNG figures (9 active figures `Fig. 5.1`–`5.9` appear in the final streamlined manuscript).
- `data/`
  - Six SuiteSparse / Harwell--Boeing Matrix Market files used in Section 5.7: `bcsstk01.mtx` (48×48), `bcsstm22.mtx` (138×138), `1138_bus.mtx` (1138×1138), `bcsstk02.mtx` (66×66), `bcsstk04.mtx` (132×132), and `bcsstk27.mtx` (1224×1224).
  - `r3_memory.csv` — Cold-process working-set measurements for all 18 `(size, method)` pairs in Section 5.4 (Fig. 5.4).
  - `r3_memory_krylov.csv` — Cold-process working-set measurements for all 30 `(size, campaign, method)` pairs in Section 5.2 (Table 5.3).

## Quick Reproduction
```matlab
addpath('src'); addpath('benchmarks');
verify_and_pilot();          % Shift optimizer verification (62 configs)
run_r3_experiments();        % Rounding/conditioning sweep -> data/r3_results.mat
run_r3_supplements();        % Two-switch flexible antenna simulation
run_r3_consensus();          % Sections 5.4-5.5 -> data/r3_consensus.mat
run_r3_final_closure();      % Stiff-NS & cached-Schur switched -> data/r3_final_closure.mat
run_r3_unify_all('all');     % Sections 5.1-5.3, 5.6-5.7 -> data/r3_unified_all.mat
```
On Windows PowerShell (override `$env:MATLAB_EXE` if `matlab` is not on `PATH`):
```powershell
powershell -ExecutionPolicy Bypass -File benchmarks\run_r3_memory.ps1
powershell -ExecutionPolicy Bypass -File benchmarks\run_r3_memory_krylov.ps1
```
Then export all vector PDF figures and 300-dpi PNG previews:
```matlab
generate_r3_figures();
generate_r3_unified_figures();
```

## Baseline Solver Settings Summary
- **Unified Algorithm 1 (`term`/`block`/`doubling`):** Single LU factorization per coefficient matrix; exact $O((l+m)\log(l+m))$ joint shift optimizer; exact $\phi(q)$ bound ($M_D=1$ default); scale-invariant target $\tau_{\mathrm{rel}}$; `residualContinue` enabled by default for `'doubling'` (`false` for `'term'`/`'block'`, `maxContinueSteps=8`; pass `'residualContinue', false` to disable for ablation).
- **Bartels--Stewart:** MATLAB `sylvester(A, B, -C)` followed by `expm(A*dt)` / `expm(B*dt)` propagation.
- **Multi-shift ADI:** Dense Simoncini (2016) formulation with Penzl-style cyclic shifts (`numShifts=8`, `12` on N1 audit).
- **Matrix-form BDF2 / ROS2:** Real Schur forms precomputed once (`schur(A,'real')`, `schur(B,'real')`), solving shifted Sylvester steps in Schur coordinates so principal storage is $O(l^2+m^2+lm)$.
- **EGA-exp / EBA-exp:** Two reorthogonalization passes, differential-residual stopping tolerance `1e-8`, max steps `30` (EGA-exp) / `70` (EBA-exp), quadrature tolerances `1e-10/1e-12`, SVD relative truncation `1e-12` (EBA-exp).
