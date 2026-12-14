/// @file main.cpp
/// @brief CLI driver benchmarking iterative solvers for the 2D Dirichlet
///        Poisson equation on [0, pi]^2.
///
/// Benchmark test problem (homogeneous Dirichlet BCs on [0, pi]^2):
///   Exact solution: u(x, y) = (x - pi) * ln(x + 1) * sin(2*y)
///   Source term:    f(x, y) = (2/(x+1) - (x-pi)/(x+1)^2) * sin(2*y)
///                             - 4 * (x-pi) * ln(x+1) * sin(2*y)
///
/// Usage:
///   ./poisson_2d_iterative              - Quick comparison of all 4 solvers (N = M = 32)
///   ./poisson_2d_iterative 0            - Save exact solution on 128 x 128 grid
///   ./poisson_2d_iterative 1 [N]        - Save Jacobi, Gauss-Seidel, and SOR fields (default N = 32)
///   ./poisson_2d_iterative 2            - Sweep SOR relaxation factor w in (1, 2)
///   ./poisson_2d_iterative 3            - Grid-convergence study (N = 8..128) for 5-pt vs 9-pt Gauss-Seidel

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <typeinfo>

#include "calc_grid.hpp"
#include "poisson_solvers.hpp"

const double pi = std::acos(-1.);

double X0 = 0., XN = pi, Y0 = 0., YM = pi;
int N = 32, M = 32;
double e = 1.e-6, w = 1.69;

/// @brief Homogeneous Dirichlet boundary condition on x = 0.
double Border_x0(double /*y*/)
{
    return 0.;
}

/// @brief Homogeneous Dirichlet boundary condition on x = pi.
double Border_xN(double /*y*/)
{
    return 0.;
}

/// @brief Homogeneous Dirichlet boundary condition on y = 0.
double Border_y0(double /*x*/)
{
    return 0.;
}

/// @brief Homogeneous Dirichlet boundary condition on y = pi.
double Border_yM(double /*x*/)
{
    return 0.;
}

/// @brief Analytical right-hand side f(x, y) = Laplacian(u_exact).
double f(double x, double y)
{
    return (2. / (x + 1.) - (x - pi) / std::pow(x + 1., 2)) * std::sin(2. * y) - 4. * (x - pi) * std::log(x + 1.) * std::sin(2. * y);
}

/// @brief Exact analytical solution u(x, y) = (x - pi) * ln(x + 1) * sin(2*y).
double ExactSolution(double x, double y)
{
    return (x - pi) * std::log(x + 1.) * std::sin(2. * y);
}

/// @brief Writes the analytical solution on a 128 x 128 grid to "Exact_Solution_128.txt".
void SaveExactSolution()
{
    std::ofstream File;
    N = 128;
    M = 128;
    double dx = (XN - X0) / N, dy = (YM - Y0) / M;

    File.open("Exact_Solution_128.txt", std::ofstream::out);
    if (!File.is_open())
    {
        std::cerr << "Error: could not open Exact_Solution_128.txt for writing." << std::endl;
    }
    else
    {
        for (int n = 0; n <= N; ++n)
        {
            for (int m = 0; m <= M; ++m)
            {
                File << X0 + n * dx << "\t" << Y0 + m * dy << "\t"
                     << ExactSolution(X0 + n * dx, Y0 + m * dy) << std::endl;
            }
            File << std::endl;
        }
        File.close();
    }
}

/// @brief Computes the L-infinity absolute error over all grid nodes.
double GetMaxError(Method &Meth)
{
    double error = 0, max_error = 0;
    for (int n = 0; n <= Meth.GetN(); ++n)
    {
        for (int m = 0; m <= Meth.GetM(); ++m)
        {
            error = std::fabs(ExactSolution(Meth.GetX(n), Meth.GetY(m)) - Meth.GetValue(n, m));
            if (error > max_error)
            {
                max_error = error;
            }
        }
    }
    return max_error;
}

/// @brief Runs a grid-refinement study over k doublings starting from N0 x N0
///        and writes (N, L-infinity error) pairs to path.
void SaveAllErrors(int N0, int k, Method &Meth, std::string path)
{
    std::ofstream File;

    File.open(path, std::ofstream::out);
    if (!File.is_open())
    {
        std::cerr << "Error: could not open " << path << " for writing." << std::endl;
    }
    else
    {
        std::cout << typeid(Meth).name() << std::endl;
        for (int i = 0; i < k; ++i)
        {
            std::cout << "N = " << N0 << "; number of iterations = " << Meth.Solve(N0, N0, 1.e-9) << std::endl;

            File << N0 << "\t" << GetMaxError(Meth) << std::endl;
            N0 = N0 * 2;
        }
        File.close();
    }
}

int main(int argc, char *argv[])
{
    int iter_num1 = 0;
    int iter_num2 = 0;
    int iter_num3 = 0;
    int iter_num4 = 0;

    std::ofstream File;
    std::stringstream path;

    Jacobi_Method JM(X0, XN, Y0, YM, Border_x0, Border_xN, Border_y0, Border_yM, f);
    Gauss_Seidel_Method GSM(X0, XN, Y0, YM, Border_x0, Border_xN, Border_y0, Border_yM, f);
    SOR_Method SORM(X0, XN, Y0, YM, Border_x0, Border_xN, Border_y0, Border_yM, f);
    Gauss_Seidel_9Points_Method GS9PM(X0, XN, Y0, YM, Border_x0, Border_xN, Border_y0, Border_yM, f);

    if (argc == 1)
    {
        iter_num1 = JM.Solve(N, M, e);
        iter_num2 = GSM.Solve(N, M, e);
        iter_num3 = SORM.Solve(N, M, w, e);
        iter_num4 = GS9PM.Solve(N, M, e);

        std::cout << std::endl
                  << "Test mode: N = " << N << ", M = " << M << "; e = " << e << "; w = " << w << std::endl
                  << "Exact value at (pi/4, pi/4) = " << ExactSolution(GSM.GetX(N / 4), GSM.GetY(N / 4)) << std::endl
                  << "Jacobi method: iterations = " << iter_num1 << "; value = " << JM.GetValue(N / 4, N / 4) << std::endl
                  << "Gauss-Seidel method: iterations = " << iter_num2 << "; value = " << GSM.GetValue(N / 4, N / 4) << std::endl
                  << "SOR method: iterations = " << iter_num3 << "; value = " << SORM.GetValue(N / 4, N / 4) << std::endl
                  << "Gauss-Seidel 9-point method: iterations = " << iter_num4 << "; value = " << GS9PM.GetValue(N / 4, N / 4) << std::endl
                  << std::endl;
    }
    else
    {
        int mode = std::atoi(argv[1]);

        // Mode 0: Save exact solution on 128 x 128 grid
        if (mode == 0)
        {
            N = 128;
            M = 128;
            std::cout << "Save exact solution mode: N = M = 128" << std::endl;
            SaveExactSolution();
        }
        // Mode 1: Save Jacobi, Gauss-Seidel, and SOR fields
        if (mode == 1)
        {
            if (argc > 2)
            {
                N = std::atoi(argv[2]);
                M = N;
            }

            iter_num1 = JM.Solve(N, M, e);
            iter_num2 = GSM.Solve(N, M, e);
            iter_num3 = SORM.Solve(N, M, w, e);

            path << "JM_" << N << ".txt";
            JM.SaveSolution(path.str());
            path.str("");

            path << "GSM_" << N << ".txt";
            GSM.SaveSolution(path.str());
            path.str("");

            path << "SORM_" << N << "_" << w << ".txt";
            SORM.SaveSolution(path.str());
            path.str("");

            std::cout << std::endl
                      << "Save solution mode: N = " << N << ", M = " << M << "; e = " << e << "; w = " << w << std::endl
                      << "Exact value at (pi/4, pi/4) = " << ExactSolution(GSM.GetX(N / 4), GSM.GetY(N / 4)) << std::endl
                      << "Jacobi method: iterations = " << iter_num1 << "; value = " << JM.GetValue(N / 4, N / 4) << std::endl
                      << "Gauss-Seidel method: iterations = " << iter_num2 << "; value = " << GSM.GetValue(N / 4, N / 4) << std::endl
                      << "SOR method: iterations = " << iter_num3 << "; value = " << SORM.GetValue(N / 4, N / 4) << std::endl
                      << std::endl;
        }
        // Mode 2: Sweep SOR relaxation parameter w in (1, 2)
        if (mode == 2)
        {
            double w_opt = 0;
            double iter_num_min = 10000;
            path << "SORM_W_" << N << ".txt";
            File.open(path.str(), std::ofstream::out);
            if (!File.is_open())
            {
                std::cerr << "Error: could not open " << path.str() << " for writing." << std::endl;
            }
            else
            {
                w = 1.;
                while ((w < 2 && iter_num3 < 10000) || iter_num_min >= 10000)
                {
                    iter_num3 = SORM.Solve(N, M, w, e);
                    File << w << "\t" << iter_num3 << std::endl;
                    if (iter_num3 < iter_num_min)
                    {
                        iter_num_min = iter_num3;
                        w_opt = w;
                    }
                    w = w + 0.01;
                }
                std::cout << std::endl
                          << "W optimization mode: N = " << N << ", M = " << M << "; e = " << e << "; w in (1, 2)" << std::endl
                          << "Optimal w = " << w_opt << " +/- 0.01" << std::endl
                          << std::endl;
                File.close();
            }
        }

        // Mode 3: Grid-convergence comparison for 5-point vs. 9-point Gauss-Seidel
        if (mode == 3)
        {
            e = 1.e-12;

            std::cout << std::endl
                      << "Max error mode: N = M = (8..128); e = " << e << std::endl
                      << std::endl;

            SaveAllErrors(8, 5, GSM, "Errors_GSM.txt");
            SaveAllErrors(8, 5, GS9PM, "Errors_GS9PM.txt");
        }
    }
    return 0;
}
