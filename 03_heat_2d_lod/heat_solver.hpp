/// @file heat_solver.hpp
/// @brief Locally One-Dimensional (LOD) fractional-step implicit solver for
///        the 2D transient heat (diffusion) equation using the Thomas algorithm.
///
/// Mathematical problem:
///   du/dt = k * (d^2u/dx^2 + d^2u/dy^2)  on  (x, y) in [0, 1]^2, t in [0, 1],
///   subject to initial state u(x, y, 0) = InitialState(x, y) and time-independent
///   Dirichlet boundary conditions on all four edges:
///
///                    4 (y = 1)
///      |---------------------------|
///      |                           |
///   1  |         [0, 1]^2          |  2 (x = 1)
/// (x=0)|                           |
///      |---------------------------|
///                    3 (y = 0)
///
/// Numerical method:
///   Unconditionally stable LOD (fractional-step) implicit operator splitting:
///   1. Implicit 1D sweep along x (grid2[p-1] -> intermediate layer grid1[p-1]).
///   2. Implicit 1D sweep along y (grid1[p-1] -> full time step grid2[p]).
///   Each 1D tridiagonal system is solved in O(N) / O(M) via the Thomas algorithm
///   with precomputed forward-elimination factors (Gx, Bx) and (Gy, By).

#pragma once

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "calc_grid.hpp"

/// @brief Solves the 2D transient heat equation via LOD implicit splitting
///        and the tridiagonal Thomas algorithm.
class Solution
{
    CalcGrid2D grid1, grid2;
    double (&Border1)(double);
    double (&Border2)(double);
    double (&Border3)(double);
    double (&Border4)(double);
    double (&InitialState)(double, double);
    const double k = 1. / 4.;
    double *Gx = nullptr, *Bx = nullptr, *Dx = nullptr;
    double *Gy = nullptr, *By = nullptr, *Dy = nullptr;
    double ax = -k * GetDt() / GetDx() / GetDx();
    double bx = (1. + 2. * k * GetDt() / GetDx() / GetDx());
    double cx = -k * GetDt() / GetDx() / GetDx();
    double ay = -k * GetDt() / GetDy() / GetDy();
    double by = (1. + 2. * k * GetDt() / GetDy() / GetDy());
    double cy = -k * GetDt() / GetDy() / GetDy();

    /// @brief Allocates Thomas-algorithm buffers, precomputes elimination pivots,
    ///        and initializes time layer p = 0 from InitialState(x, y).
    void Memory();

    /// @brief Advances the solution across all time steps p = 1..P using x- and y-sweeps.
    void TriDiag();

    /// @brief Computes the forward-eliminated RHS vector Dx for x-sweep on slice (p, m).
    void DX(int p, int m);

    /// @brief Computes the forward-eliminated RHS vector Dy for y-sweep on slice (p, n).
    void DY(int p, int n);

    double GetValue1(int p, int n, int m) const;
    void SetValue1(int p, int n, int m, double value);

    double GetValue2(int p, int n, int m) const;
    void SetValue2(int p, int n, int m, double value);

public:
    /// @brief Constructs the grid and computes the complete space-time solution.
    /// @param P            Number of uniform time steps on [0, 1].
    /// @param N            Number of uniform spatial intervals along x on [0, 1].
    /// @param M            Number of uniform spatial intervals along y on [0, 1].
    /// @param k            Thermal diffusivity coefficient (> 0).
    /// @param InitialState Initial condition u(x, y, 0).
    /// @param Border1      Dirichlet condition on x = 0 as a function of y.
    /// @param Border2      Dirichlet condition on x = 1 as a function of y.
    /// @param Border3      Dirichlet condition on y = 0 as a function of x.
    /// @param Border4      Dirichlet condition on y = 1 as a function of x.
    Solution(int P, int N, int M, double k,
             double (&InitialState)(double, double),
             double (&Border1)(double),
             double (&Border2)(double),
             double (&Border3)(double),
             double (&Border4)(double));
    ~Solution();

    Solution(const Solution &) = delete;
    Solution &operator=(const Solution &) = delete;

    double GetT(int p) const;
    double GetX(int n) const;
    double GetY(int m) const;

    int GetP() const;
    int GetN() const;
    int GetM() const;

    double GetDx() const;
    double GetDy() const;
    double GetDt() const;

    double GetValue(int p, int n, int m) const;
    void SetValue(int p, int n, int m, double value);

    /// @brief Streams grid coordinates (x, y) and solution values u(t_p, x, y) for all p = 0..P.
    friend std::ostream &operator<<(std::ostream &out, const Solution &S);

    /// @brief Saves the full space-time solution to "Solution_<P>_<N>_<M>.txt".
    void Save() const;

    /// @brief Saves the full space-time solution to the specified file path.
    void Save(std::string path) const;

    /// @brief Saves pointwise absolute errors |u_num - u_exact| across all (x, y, t)
    ///        to "AllErrors_<P>_<N>_<M>.txt".
    void SaveAllErrors(double (&ExactSolution)(double, double, double));
};
