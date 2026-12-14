/// @file advection_solver.hpp
/// @brief Explicit and implicit upwind finite-difference solvers for the 1D
///        linear advection (transport) equation.
///
/// Mathematical problem:
///   du/dt + a * du/dx = 0  on  x in [0, 1], t in [0, 0.25], with a = -2.
///   Initial condition:      u(x, 0) = 1 - x.
///   Inflow boundary (x=1):  u(1, t) = 2  (characteristics travel left since a < 0).
///
/// Numerical methods:
///   - Explicit upwind scheme (conditionally stable for CFL: |a| * dt / dx <= 1).
///   - Implicit upwind scheme (unconditionally stable backward-in-time sweep from x = 1 to x = 0).

#pragma once

#include <fstream>
#include <iostream>

/// @brief Solves the 1D linear advection equation using explicit and implicit
///        first-order upwind schemes and computes errors against the exact solution.
class Solver
{
    int N = 10, M = 20;
    const double x0 = 0., x1 = 1., t_fin = 0.25, a = -2.;
    double dx = 0., dt = 0.;
    double t1 = 0., t2 = 0.;
    double *X = nullptr, *U1 = nullptr, *U2 = nullptr, *Solution = nullptr;
    double Error1 = -1., Error2 = -1.;
    double Max_Error1 = 0., Max_Error2 = 0., Mean_Error1 = 0., Mean_Error2 = 0.;

    /// @brief Initial condition u(x, 0) = 1 - x.
    double U0(double x);

    /// @brief Inflow Dirichlet boundary condition u(1, t) = 2 at x = 1.
    double G2(double t);

    /// @brief Exact analytical solution u(x, t) via the method of characteristics.
    double Solution_Func(double x, double t);

    /// @brief Allocates spatial grid and initializes initial/exact arrays.
    void CREATE_VAR();

    /// @brief Runs the explicit upwind scheme (requires dx / dt >= -a for stability).
    void E_SOLVER();

    /// @brief Runs the unconditionally stable implicit upwind scheme.
    void I_SOLVER();

    /// @brief Releases heap-allocated grid and solution arrays.
    void DELETER();

public:
    /// @brief Constructs and solves on the default grid (N = 10, M = 20).
    Solver();

    /// @brief Constructs and solves on a grid with N spatial intervals and M time steps.
    /// @param N Number of uniform spatial intervals on [0, 1].
    /// @param M Number of uniform time steps on [0, 0.25].
    Solver(int N, int M);

    /// @brief Releases allocated arrays.
    ~Solver();

    Solver(const Solver &) = delete;
    Solver &operator=(const Solver &) = delete;

    /// @brief Re-allocates the grid and re-solves for a new resolution (n, m).
    /// @param n Number of uniform spatial intervals.
    /// @param m Number of uniform time steps.
    void Solve(int n, int m);

    /// @brief Returns a newly heap-allocated copy of the grid coordinates X[0..N].
    ///        Caller is responsible for calling delete[].
    double *Get_X();

    /// @brief Returns a newly heap-allocated copy of the explicit solution U1[0..N].
    ///        Caller is responsible for calling delete[].
    double *Get_U1();

    /// @brief Returns a newly heap-allocated copy of the implicit solution U2[0..N].
    ///        Caller is responsible for calling delete[].
    double *Get_U2();

    /// @brief Returns a newly heap-allocated copy of the exact solution[0..N].
    ///        Caller is responsible for calling delete[].
    double *Get_Solution();

    /// @brief Pointwise absolute error of the explicit scheme at x = 0.1 (-1 if x = 0.1 is not a grid node).
    double Get_Error1();

    /// @brief Pointwise absolute error of the implicit scheme at x = 0.1 (-1 if x = 0.1 is not a grid node).
    double Get_Error2();

    /// @brief Mean absolute error across all nodes for the explicit scheme.
    double Get_Mean_Error1();

    /// @brief Mean absolute error across all nodes for the implicit scheme.
    double Get_Mean_Error2();

    /// @brief Maximum (L-infinity) absolute error for the explicit scheme.
    double Get_Max_Error1();

    /// @brief Maximum (L-infinity) absolute error for the implicit scheme.
    double Get_Max_Error2();

    /// @brief Writes tab-separated columns (x, exact, explicit, implicit) at t = t_fin to "Solution.txt".
    void Save_Solution();

    /// @brief Streams tab-separated columns (x, exact, explicit, implicit) for all grid nodes.
    friend std::ostream &operator<<(std::ostream &out, const Solver &S)
    {
        for (int i = 0; i <= S.N; i++)
        {
            out << *(S.X + i) << "\t" << *(S.Solution + i) << "\t" << *(S.U1 + i) << "\t" << *(S.U2 + i) << std::endl;
        }
        return out;
    }
};
