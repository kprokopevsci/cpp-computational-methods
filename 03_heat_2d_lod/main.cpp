/// @file main.cpp
/// @brief CLI driver for the 2D transient heat equation LOD solver on [0, 1]^2 x [0, 1].
///
/// Benchmark test problem (k = 1 / (2*pi)):
///   Initial condition: u(x, y, 0) = sin(pi*x) * sin(pi*y)
///   Boundary conditions: u = 0 on all four edges of [0, 1]^2
///   Exact solution:    u(t, x, y) = exp(-pi*t) * sin(pi*x) * sin(pi*y)
///
/// Usage:
///   ./heat_2d_lod <mode> [P N M]
///   Modes:
///     0 - Save full solution and L-infinity error vs. time
///     1 - Save full solution only
///     2 - Save L-infinity error vs. time only
///     3 - Save 1D cross-section along x at t = 0.5, y = 0.5
///     4 - Save relative error at the maximum-error node vs. time
///     5 - Save full space-time pointwise error table

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>

#include "calc_grid.hpp"
#include "heat_solver.hpp"

const double pi = std::acos(-1.);

/// @brief Initial condition u(x, y, 0) = sin(pi * x) * sin(pi * y).
double InitialState(double x, double y)
{
    return std::sin(pi * x) * std::sin(pi * y);
}

/// @brief Homogeneous Dirichlet boundary condition on x = 0.
double Border1(double /*y*/)
{
    return 0.;
}

/// @brief Homogeneous Dirichlet boundary condition on x = 1.
double Border2(double /*y*/)
{
    return 0.;
}

/// @brief Homogeneous Dirichlet boundary condition on y = 0.
double Border3(double /*x*/)
{
    return 0.;
}

/// @brief Homogeneous Dirichlet boundary condition on y = 1.
double Border4(double /*x*/)
{
    return 0.;
}

/// @brief Exact analytical solution u(t, x, y) = exp(-pi * t) * sin(pi * x) * sin(pi * y).
double ExactSolution(double t, double x, double y)
{
    return std::exp(-pi * t) * std::sin(pi * x) * std::sin(pi * y);
}

/// @brief Computes the L-infinity absolute error on time slice p.
double Error(Solution &S, int p)
{
    double err = 0., MaxError = 0.;
    for (int n = 0; n < S.GetN(); ++n)
    {
        for (int m = 0; m < S.GetM(); ++m)
        {
            err = std::fabs(ExactSolution(S.GetT(p), S.GetX(n), S.GetY(m)) - S.GetValue(p, n, m));
            if (err > MaxError)
            {
                MaxError = err;
            }
        }
    }
    return MaxError;
}

/// @brief Computes the relative error at the interior maximum-error node on time slice p.
double RelError(Solution &S, int p)
{
    double err = 0., MaxError = 0., rel_err = 0.;
    for (int n = 1; n < S.GetN(); ++n)
    {
        for (int m = 1; m < S.GetM(); ++m)
        {
            err = std::fabs(ExactSolution(S.GetT(p), S.GetX(n), S.GetY(m)) - S.GetValue(p, n, m));
            if (err > MaxError)
            {
                MaxError = err;
                rel_err = MaxError / ExactSolution(S.GetT(p), S.GetX(n), S.GetY(m));
            }
        }
    }
    return rel_err;
}

int P = 10, N = 5, M = 5;
const double k = 1. / 2. / pi;

int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: " << argv[0] << " <mode 0..5> [P N M]" << std::endl;
        return 1;
    }

    int mode = std::atoi(argv[1]);
    int stride = 0;
    std::ofstream File;
    std::stringstream path;

    if (argc == 5)
    {
        P = std::atoi(argv[2]);
        N = std::atoi(argv[3]);
        M = std::atoi(argv[4]);
    }

    if (mode == 0)
    {
        Solution S1(P, N, M, k, InitialState, Border1, Border2, Border3, Border4);
        S1.Save();

        path << "Error_" << P << "_" << N << "_" << M << ".txt";
        File.open(path.str(), std::ios::out);
        if (!File.is_open())
        {
            std::cerr << "Error: could not open " << path.str() << " for writing." << std::endl;
        }
        else
        {
            stride = P / 10;
            for (int i = 1; i <= 10; ++i)
            {
                File << S1.GetT(i * stride) << "\t" << Error(S1, i * stride) << std::endl;
            }
            File.close();
        }
    }

    if (mode == 1)
    {
        Solution S1(P, N, M, k, InitialState, Border1, Border2, Border3, Border4);
        S1.Save();
    }

    if (mode == 2)
    {
        Solution S1(P, N, M, k, InitialState, Border1, Border2, Border3, Border4);
        path << "Error_" << P << "_" << N << "_" << M << ".txt";
        File.open(path.str(), std::ios::out);
        if (!File.is_open())
        {
            std::cerr << "Error: could not open " << path.str() << " for writing." << std::endl;
        }
        else
        {
            stride = P / 10;
            for (int i = 1; i <= 10; ++i)
            {
                File << S1.GetT(i * stride) << "\t" << Error(S1, i * stride) << std::endl;
            }
            File.close();
        }
    }

    if (mode == 3)
    {
        Solution S1(P, N, M, k, InitialState, Border1, Border2, Border3, Border4);
        path << "Layer_" << P << "_" << N << "_" << M << ".txt";
        File.open(path.str(), std::ios::out);
        if (!File.is_open())
        {
            std::cerr << "Error: could not open " << path.str() << " for writing." << std::endl;
        }
        else
        {
            for (int n = 0; n <= S1.GetN(); ++n)
            {
                File << S1.GetX(n) << "\t"
                     << S1.GetValue(S1.GetP() / 2, n, S1.GetM() / 2) << "\t"
                     << ExactSolution(S1.GetT(S1.GetP() / 2), S1.GetX(n), S1.GetY(S1.GetM() / 2))
                     << std::endl;
            }
            File.close();
        }
    }

    if (mode == 4)
    {
        Solution S1(P, N, M, k, InitialState, Border1, Border2, Border3, Border4);
        path << "RelError_" << P << "_" << N << "_" << M << ".txt";
        File.open(path.str(), std::ios::out);
        if (!File.is_open())
        {
            std::cerr << "Error: could not open " << path.str() << " for writing." << std::endl;
        }
        else
        {
            stride = P / 10;
            for (int i = 1; i <= 10; ++i)
            {
                File << S1.GetT(i * stride) << "\t" << RelError(S1, i * stride) << std::endl;
            }
            File.close();
        }
    }

    if (mode == 5)
    {
        Solution S1(P, N, M, k, InitialState, Border1, Border2, Border3, Border4);
        S1.SaveAllErrors(ExactSolution);
    }

    return 0;
}
