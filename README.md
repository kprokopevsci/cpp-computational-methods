# C++ Computational Methods for PDEs

[![Build and Sanitizer CI](https://github.com/kprokopevsci/cpp-computational-methods/actions/workflows/ci.yml/badge.svg)](https://github.com/kprokopevsci/cpp-computational-methods/actions/workflows/ci.yml)

A standalone C++17 collection of finite-difference numerical solvers for canonical hyperbolic, parabolic, and elliptic partial differential equations in computational physics and aeromechanics. Built with zero external dependencies using the C++17 standard library.

> **Archival note:** These programs originated as computational physics / aeromechanics coursework solvers and have been cleaned for cross-platform C++17 portability, warning-free compilation, and sanitizer hygiene while preserving the original numerical algorithms and memory layouts intact.

## Implemented Methods

| Module | PDE / Physical Problem | Numerical Methods | Key Properties |
|---|---|---|---|
| `01_advection_1d/` | 1D Linear Advection: $\partial_t u + a\,\partial_x u = 0$ on $[0, 1] \times [0, 0.25]$, $a = -2$ | Explicit upwind (CFL-guarded), Implicit upwind | Method-of-characteristics exact validation & grid-convergence study |
| `02_nozzle_euler_1d/` | Quasi-1D Compressible Euler Equations in a converging-diverging (de Laval) nozzle ($\gamma = 1.4$) | 1-step Lax-Friedrichs, 2-step Lax-Friedrichs, MacCormack, Lapidus-smoothed MacCormack | Steady supersonic expansion & transonic normal-shock capturing with artificial viscosity |
| `03_heat_2d_lod/` | 2D Transient Heat Equation: $\partial_t u = k(\partial_{xx} u + \partial_{yy} u)$ on $[0, 1]^2 \times [0, 1]$ | Locally One-Dimensional (LOD) fractional-step implicit splitting + Thomas tridiagonal algorithm | Unconditionally stable directional sweeps with precomputed elimination pivots |
| `04_poisson_2d_iterative/` | 2D Elliptic Poisson Equation: $\Delta u = f(x, y)$ on $[0, \pi]^2$ with Dirichlet BCs | Jacobi, 5-point Gauss-Seidel, Successive Over-Relaxation (SOR), Compact 9-point Gauss-Seidel | $O(h^2)$ vs. $O(h^4)$ Mehrstellenverfahren convergence & optimal $\omega$ sweep |

## Sample Results

### Quasi-1D de Laval Nozzle — Normal Shock Capturing (`02_nozzle_euler_1d`)
Comparison of numerical dissipation (1-step & 2-step Lax-Friedrichs), post-shock dispersion oscillations (unsmoothed MacCormack), and Lapidus artificial-viscosity damping ($\chi = 0.25$) on a $N = 256$ grid:

![Quasi-1D de Laval nozzle normal-shock Mach number and density comparison](docs/figures/nozzle_shock_comparison.svg)

### 2D Elliptic Poisson Equation — Order of Accuracy & SOR Tuning (`04_poisson_2d_iterative`)
Log-log $L_\infty$ error convergence demonstrating $O(h^2)$ vs. $O(h^4)$ accuracy (5-point vs. compact 9-point Gauss-Seidel up to the $10^{-9}$ solver tolerance floor) alongside the SOR relaxation factor sweep on $N = M = 32$:

![2D Poisson grid convergence and SOR relaxation sweep](docs/figures/poisson_convergence_sor.svg)

## Build & Verification

Requires a C++17 compiler (`clang++` or `g++`) and `make` on macOS or Linux.

```bash
# Build all 5 executables into build/ (defaults to clang++ -std=c++17 -O2 -Wall -Wextra)
make

# Or build with GCC on Linux
CXX=g++ make

# Build and run smoke tests across all 4 solver modules
make test

# Build and run smoke tests under AddressSanitizer + UndefinedBehaviorSanitizer
make test-sanitize

# Remove build artifacts
make clean
```

## Usage Examples

### 1. 1D Linear Advection
```bash
# Compute explicit & implicit upwind profiles on N = 100 spatial intervals, M = 1000 time steps -> Solution.txt
./build/advection_profile 100 1000

# Run grid-refinement error study (N = 10..10240 at M/N = 100) -> Errors.txt
./build/advection_convergence
```

### 2. Quasi-1D Compressible Euler Nozzle Flow
```bash
# Run all 4 schemes over 5 grid levels (N = 16, 64, 256, 1024, 4096) for both smooth and shock regimes
# Outputs are written to output/smooth/, output/shock/, and output/Error.txt
./build/nozzle_euler_1d

# Optional: limit refinement levels for a fast run (e.g., levels = 3 -> N = 16, 64, 256)
./build/nozzle_euler_1d 3
```

### 3. 2D Transient Heat Equation (LOD / Thomas Algorithm)
```bash
# Usage: ./build/heat_2d_lod <mode 0..5> [P N M]
# Modes: 0 = solution + L-inf error, 1 = solution, 2 = L-inf error,
#        3 = 1D cross-section at t=0.5, y=0.5, 4 = relative error, 5 = full error table
./build/heat_2d_lod 0 40 10 10
```

### 4. 2D Elliptic Poisson Equation (Iterative Solvers)
```bash
# Quick comparison of Jacobi, 5-pt Gauss-Seidel, SOR (w = 1.69), and 9-pt Gauss-Seidel on N = M = 32
./build/poisson_2d_iterative

# Mode 0: save 128x128 analytical reference -> Exact_Solution_128.txt
./build/poisson_2d_iterative 0

# Mode 1: save Jacobi, Gauss-Seidel, and SOR fields for grid size N (default 32)
./build/poisson_2d_iterative 1 32

# Mode 2: sweep SOR relaxation factor w in (1, 2) -> SORM_W_32.txt
./build/poisson_2d_iterative 2

# Mode 3: convergence comparison (N = 8..128) for 5-pt vs. 9-pt Gauss-Seidel
./build/poisson_2d_iterative 3
```

## References

- A. Lapidus, *"A Detached Shock Calculation by Second-Order Finite Differences,"* Journal of Computational Physics, 2(2), 154–177 (1967).
- J. D. Anderson, *Computational Fluid Dynamics: The Basics with Applications*, McGraw-Hill (1995).
- A. A. Samarskii, *The Theory of Difference Schemes*, Marcel Dekker (2001).
