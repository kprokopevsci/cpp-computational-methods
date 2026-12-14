/// @file nozzle_solvers.hpp
/// @brief Finite-difference time-marching solvers for the quasi-1D compressible
///        Euler equations in a converging-diverging (de Laval) nozzle.
///
/// Mathematical problem:
///   dQ/dt + dF(Q)/dx = S(x, Q)   on  x in [x_l, x_r],
///   where Q = [rho*A, rho*u*A, E*A]^T is the conservative state vector,
///         P = [rho, u, p]^T           is the primitive state vector,
///         E = p / (gamma - 1) + 0.5 * rho * u^2,  gamma = 1.4 (ideal gas),
///         F = [rho*u*A, (rho*u^2 + p)*A, (E + p)*u*A]^T,
///         S = [0, p * dA/dx, 0]^T.
///
/// Boundary & initial conditions:
///   Fixed Dirichlet primitive states L = {rho_l, u_l, p_l} at x = x_l and
///   R = {rho_r, u_r, p_r} at x = x_r, initialized by linear interpolation.
///   Steady state is reached when |d(rho_mid)/dt| / rho_mid <= tol.
///
/// Implemented schemes:
///   1. one_step_LaxFriedrich_Solver — First-order 1-step Lax-Friedrichs scheme.
///   2. two_step_LaxFriedrich_Solver — Two-step staggered Lax-Friedrichs scheme.
///   3. MacCormack_Solver            — Second-order MacCormack predictor-corrector.
///   4. Smoothed_MacCormack_Solver   — MacCormack with Lapidus (1967) artificial viscosity.

#pragma once

#include <cmath>
#include <fstream>
#include <iostream>

/// @brief Steady-state quasi-1D Euler solver using the 1-step explicit
///        Lax-Friedrichs scheme.
class one_step_LaxFriedrich_Solver
{
    int N = 100;
    double x_l, dx, dt;
    double y = 1.4, tol = 1.e-4, max_iters = 1.e6, dens_ref = 0.66401684489142776;
    double *X = nullptr, **Q = nullptr, **P = nullptr, **F = nullptr, *S = nullptr;
    double **Q1 = nullptr, **P1 = nullptr, **F1 = nullptr, *S1 = nullptr;
    double *A = nullptr, *dA = nullptr, *A1 = nullptr, *dA1 = nullptr;

    double (*pt2A)(double) = nullptr;
    double (*pt2dA)(double) = nullptr;

    /// @brief Allocates solver buffers and linearly initializes primitive variables.
    void Memory_Init(double (&L)[3], double (&R)[3]);

    /// @brief Advances interior conservative states Q[0..2][1..N-1] by one Lax-Friedrichs step.
    void Solver();

    /// @brief Converts primitive variables P = (rho, u, p) to conservative variables Q.
    void P2Q();

    /// @brief Recovers primitive variables P = (rho, u, p) from conservative variables Q.
    void Q2P();

    /// @brief Evaluates flux vector F and geometric source term S at grid nodes.
    void QP2FS();

    /// @brief Releases all heap-allocated arrays.
    void DELETER();

public:
    /// @brief Constructs the solver and marches to steady state.
    /// @param pt2A  Function pointer for nozzle cross-sectional area A(x).
    /// @param pt2dA Function pointer for area derivative dA/dx(x).
    /// @param N     Number of spatial intervals.
    /// @param x_l   Left domain coordinate.
    /// @param x_r   Right domain coordinate.
    /// @param dt    Time step size (must satisfy the CFL condition).
    /// @param L     Left boundary primitive state {rho, u, p}.
    /// @param R     Right boundary primitive state {rho, u, p}.
    one_step_LaxFriedrich_Solver(double (*pt2A)(double), double (*pt2dA)(double),
                                 int N, double x_l, double x_r, double dt,
                                 double (&L)[3], double (&R)[3]);
    ~one_step_LaxFriedrich_Solver();

    one_step_LaxFriedrich_Solver(const one_step_LaxFriedrich_Solver &) = delete;
    one_step_LaxFriedrich_Solver &operator=(const one_step_LaxFriedrich_Solver &) = delete;

    /// @brief Re-initializes and marches to steady state for new boundary conditions (L, R).
    void Resolve(double (&L)[3], double (&R)[3]);

    /// @brief Returns |rho(x_mid) - dens_ref| at the nozzle throat (index N/2).
    double Get_Error();

    /// @brief Streams tab-separated columns (x, rho, u, p, Mach) across all grid nodes.
    friend std::ostream &operator<<(std::ostream &out, const one_step_LaxFriedrich_Solver &S);
};

/// @brief Steady-state quasi-1D Euler solver using a 2-step staggered
///        Lax-Friedrichs predictor-corrector scheme.
class two_step_LaxFriedrich_Solver
{
    int N = 100;
    double x_l, dx, dt;
    double y = 1.4, tol = 1.e-4, max_iters = 1.e6, dens_ref = 0.66401684489142776;
    double *X = nullptr, **Q = nullptr, **P = nullptr, **F = nullptr, *S = nullptr;
    double **Q1 = nullptr, **P1 = nullptr, **F1 = nullptr, *S1 = nullptr;
    double *A = nullptr, *dA = nullptr, *A1 = nullptr, *dA1 = nullptr;

    double (*pt2A)(double) = nullptr;
    double (*pt2dA)(double) = nullptr;

    /// @brief Allocates nodal and half-cell buffers and initializes flow variables.
    void Memory_Init(double (&L)[3], double (&R)[3]);

    /// @brief Half-step predictor updating staggered states Q1 at cell midpoints.
    void Solver_1();

    /// @brief Full-step corrector updating interior nodal states Q from staggered fluxes F1.
    void Solver_2();

    /// @brief Converts primitive state P to conservative state Q at grid nodes.
    void P2Q();

    /// @brief Recovers primitive state P from conservative state Q at grid nodes.
    void Q2P();

    /// @brief Evaluates nodal fluxes F and source term S.
    void QP2FS();

    /// @brief Evaluates staggered midpoint fluxes F1 and source term S1.
    void Q1P12F1S1();

    /// @brief Recovers staggered primitive state P1 from staggered conservative state Q1.
    void Q12P1();

    /// @brief Releases all heap-allocated arrays.
    void DELETER();

public:
    /// @brief Constructs the solver and marches to steady state.
    two_step_LaxFriedrich_Solver(double (*pt2A)(double), double (*pt2dA)(double),
                                 int N, double x_l, double x_r, double dt,
                                 double (&L)[3], double (&R)[3]);
    ~two_step_LaxFriedrich_Solver();

    two_step_LaxFriedrich_Solver(const two_step_LaxFriedrich_Solver &) = delete;
    two_step_LaxFriedrich_Solver &operator=(const two_step_LaxFriedrich_Solver &) = delete;

    /// @brief Re-initializes and marches to steady state for new boundary conditions (L, R).
    void Resolve(double (&L)[3], double (&R)[3]);

    /// @brief Returns |rho(x_mid) - dens_ref| at the nozzle throat (index N/2).
    double Get_Error();

    /// @brief Streams tab-separated columns (x, rho, u, p, Mach) across all grid nodes.
    friend std::ostream &operator<<(std::ostream &out, const two_step_LaxFriedrich_Solver &S);
};

/// @brief Steady-state quasi-1D Euler solver using the second-order
///        MacCormack predictor-corrector scheme.
class MacCormack_Solver
{
    int N = 100;
    double x_l, dx, dt;
    double y = 1.4, tol = 1.e-6, max_iters = 1.e8, dens_ref = 0.66401684489142776;
    double *X = nullptr, **Q = nullptr, **P = nullptr, **F = nullptr, *S = nullptr;
    double **Q1 = nullptr, **P1 = nullptr, **F1 = nullptr, *S1 = nullptr;
    double *A = nullptr, *dA = nullptr;

    double (*pt2A)(double) = nullptr;
    double (*pt2dA)(double) = nullptr;

    /// @brief Allocates solver arrays and linearly initializes primitive variables.
    void Memory_Init(double (&L)[3], double (&R)[3]);

    /// @brief Forward-difference predictor step computing provisional state Q1.
    void Solver_1();

    /// @brief Backward-difference corrector step averaging Q and Q1.
    void Solver_2();

    /// @brief Converts primitive state P to conservative state Q.
    void P2Q();

    /// @brief Recovers primitive state P from conservative state Q.
    void Q2P();

    /// @brief Evaluates fluxes F and source term S from (Q, P).
    void QP2FS();

    /// @brief Evaluates predicted fluxes F1 and source term S1 from (Q1, P1).
    void Q1P12F1S1();

    /// @brief Recovers predicted primitive state P1 from Q1.
    void Q12P1();

    /// @brief Releases all heap-allocated arrays.
    void DELETER();

public:
    /// @brief Constructs the solver and marches to steady state.
    MacCormack_Solver(double (*pt2A)(double), double (*pt2dA)(double),
                      int N, double x_l, double x_r, double dt,
                      double (&L)[3], double (&R)[3]);
    ~MacCormack_Solver();

    MacCormack_Solver(const MacCormack_Solver &) = delete;
    MacCormack_Solver &operator=(const MacCormack_Solver &) = delete;

    /// @brief Re-initializes and marches to steady state for new boundary conditions (L, R).
    void Resolve(double (&L)[3], double (&R)[3]);

    /// @brief Returns |rho(x_mid) - dens_ref| at the nozzle throat (index N/2).
    double Get_Error();

    /// @brief Streams tab-separated columns (x, rho, u, p, Mach) across all grid nodes.
    friend std::ostream &operator<<(std::ostream &out, const MacCormack_Solver &S);
};

/// @brief Steady-state quasi-1D Euler solver using the MacCormack scheme with
///        Lapidus (1967) artificial viscosity to damp post-shock oscillations.
///
/// Reference: A. Lapidus, "A Detached Shock Calculation by Second-Order Finite
///            Differences", J. Comput. Phys. 2(2), 154-177 (1967).
class Smoothed_MacCormack_Solver
{
    int N = 100;
    double x_l, dx, dt;
    double y = 1.4, tol = 1.e-6, max_iters = 1.e8, dens_ref = 0.66401684489142776, chi = 0.25;
    double *X = nullptr, **Q = nullptr, **P = nullptr, **F = nullptr, *S = nullptr;
    double **Q1 = nullptr, **P1 = nullptr, **F1 = nullptr, *S1 = nullptr;
    double *A = nullptr, *dA = nullptr, **dQ = nullptr;

    double (*pt2A)(double) = nullptr;
    double (*pt2dA)(double) = nullptr;

    /// @brief Allocates solver and smoothing arrays and initializes primitive variables.
    void Memory_Init(double (&L)[3], double (&R)[3]);

    /// @brief Forward-difference predictor step computing provisional state Q1.
    void Solver_1();

    /// @brief Backward-difference corrector step averaging Q and Q1.
    void Solver_2();

    /// @brief Applies velocity-gradient Lapidus artificial viscosity filter to Q.
    void Smoother();

    /// @brief Converts primitive state P to conservative state Q.
    void P2Q();

    /// @brief Recovers primitive state P from conservative state Q.
    void Q2P();

    /// @brief Evaluates fluxes F and source term S from (Q, P).
    void QP2FS();

    /// @brief Evaluates predicted fluxes F1 and source term S1 from (Q1, P1).
    void Q1P12F1S1();

    /// @brief Recovers predicted primitive state P1 from Q1.
    void Q12P1();

    /// @brief Releases all heap-allocated arrays.
    void DELETER();

public:
    /// @brief Constructs the solver and marches to steady state.
    Smoothed_MacCormack_Solver(double (*pt2A)(double), double (*pt2dA)(double),
                               int N, double x_l, double x_r, double dt,
                               double (&L)[3], double (&R)[3]);
    ~Smoothed_MacCormack_Solver();

    Smoothed_MacCormack_Solver(const Smoothed_MacCormack_Solver &) = delete;
    Smoothed_MacCormack_Solver &operator=(const Smoothed_MacCormack_Solver &) = delete;

    /// @brief Re-initializes and marches to steady state for new boundary conditions (L, R).
    void Resolve(double (&L)[3], double (&R)[3]);

    /// @brief Returns |rho(x_mid) - dens_ref| at the nozzle throat (index N/2).
    double Get_Error();

    /// @brief Streams tab-separated columns (x, rho, u, p, Mach) across all grid nodes.
    friend std::ostream &operator<<(std::ostream &out, const Smoothed_MacCormack_Solver &S);
};
