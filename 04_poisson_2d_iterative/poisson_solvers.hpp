/// @file poisson_solvers.hpp
/// @brief Iterative finite-difference solvers for the 2D elliptic Poisson equation
///        with Dirichlet boundary conditions on a rectangular domain.
///
/// Mathematical problem:
///   d^2u/dx^2 + d^2u/dy^2 = f(x, y)  on  [x0, xN] x [y0, yM],
///   subject to Dirichlet boundary conditions on all four edges:
///
///                     yM
///      |---------------------------|
///      |                           |
///   x0 |     [x0, xN] x [y0, yM]   | xN
///      |                           |
///      |---------------------------|
///                     y0
///
/// Assumptions:
///   Uniform square-cell discretization (dx = dy = h). Convergence is declared
///   when max |u^(k+1) - u^(k)| <= e (minimum 5 iterations, cap 100,000).
///
/// Implemented iterative methods:
///   1. Jacobi_Method               — 5-point stencil Jacobi relaxation, O(h^2).
///   2. Gauss_Seidel_Method         — 5-point stencil in-place Gauss-Seidel, O(h^2).
///   3. SOR_Method                  — Successive Over-Relaxation with parameter w in (1, 2).
///   4. Gauss_Seidel_9Points_Method — Compact 9-point Mehrstellenverfahren stencil, O(h^4).

#pragma once

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "calc_grid.hpp"

/// @brief Abstract base class for 2D Dirichlet Poisson equation iterative solvers.
class Method : public Grid2D
{
    Matrix2D MatrixCopy;
    Matrix2D F;
    double (&Border_x0)(double);
    double (&Border_xN)(double);
    double (&Border_y0)(double);
    double (&Border_yM)(double);
    double (&f)(double, double);

protected:
    /// @brief Zero-initializes all grid nodes before applying boundary conditions.
    void InitialState();

    /// @brief Populates Dirichlet boundary values along x0, xN, y0, yM.
    void SetBorders();

    /// @brief Evaluates and caches the RHS source term f(x_n, y_m) on the grid.
    void CalcF();

    /// @brief Returns cached source term value f(x_n, y_m).
    double GetF(int n, int m);

    /// @brief Copies the current grid values into MatrixCopy for Jacobi/SOR updates.
    void GetMatrixCopy();

public:
    /// @brief Initializes domain bounds, boundary callbacks, and RHS function f(x, y).
    Method(double x0, double xN,
           double y0, double yM,
           double (&Border_x0)(double),
           double (&Border_xN)(double),
           double (&Border_y0)(double),
           double (&Border_yM)(double),
           double (&f)(double, double));
    ~Method() override;

    /// @brief Returns entry (n, m) from the cached previous-iteration copy.
    double GetMatrixCopyValue(int n, int m);

    /// @brief Solves on an N x M grid to L-infinity step tolerance e.
    /// @return Number of iterations performed.
    virtual int Solve(int N, int M, double e) = 0;

    /// @brief Solves on an N x M grid with relaxation factor w to tolerance e.
    /// @return Number of iterations performed.
    virtual int Solve(int N, int M, double w, double e) = 0;

    /// @brief Writes tab-separated grid data (x, y, u(x, y)) to path.
    void SaveSolution(std::string path);
};

/// @brief 5-point stencil Jacobi iterative solver for the 2D Poisson equation.
class Jacobi_Method : public Method
{
    int iter_num = 0;

public:
    Jacobi_Method(double x0, double xN,
                  double y0, double yM,
                  double (&Border_x0)(double),
                  double (&Border_xN)(double),
                  double (&Border_y0)(double),
                  double (&Border_yM)(double),
                  double (&f)(double, double));
    ~Jacobi_Method() override;

    int Solve(int N, int M, double e) override;
    int Solve(int, int, double, double) override { return 0; }
};

/// @brief 5-point stencil in-place Gauss-Seidel iterative solver (O(h^2)).
class Gauss_Seidel_Method : public Method
{
    int iter_num = 0;

public:
    Gauss_Seidel_Method(double x0, double xN,
                        double y0, double yM,
                        double (&Border_x0)(double),
                        double (&Border_xN)(double),
                        double (&Border_y0)(double),
                        double (&Border_yM)(double),
                        double (&f)(double, double));
    ~Gauss_Seidel_Method() override;

    int Solve(int N, int M, double e) override;
    int Solve(int, int, double, double) override { return 0; }
};

/// @brief Successive Over-Relaxation (SOR) iterative solver with parameter w in (1, 2).
class SOR_Method : public Method
{
    int iter_num = 0;

public:
    SOR_Method(double x0, double xN,
               double y0, double yM,
               double (&Border_x0)(double),
               double (&Border_xN)(double),
               double (&Border_y0)(double),
               double (&Border_yM)(double),
               double (&f)(double, double));
    ~SOR_Method() override;

    int Solve(int N, int M, double w, double e) override;
    int Solve(int, int, double) override { return 0; }
};

/// @brief High-order compact 9-point Gauss-Seidel solver (Mehrstellenverfahren, O(h^4)).
class Gauss_Seidel_9Points_Method : public Method
{
    int iter_num = 0;

public:
    Gauss_Seidel_9Points_Method(double x0, double xN,
                                double y0, double yM,
                                double (&Border_x0)(double),
                                double (&Border_xN)(double),
                                double (&Border_y0)(double),
                                double (&Border_yM)(double),
                                double (&f)(double, double));
    ~Gauss_Seidel_9Points_Method() override;

    int Solve(int N, int M, double e) override;
    int Solve(int, int, double, double) override { return 0; }
};
