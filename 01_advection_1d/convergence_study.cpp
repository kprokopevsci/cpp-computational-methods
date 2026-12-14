/// @file convergence_study.cpp
/// @brief Grid-refinement error study for the 1D linear advection equation.
///
/// Refines (N, M) by factors of 2 at fixed ratio M/N = 100 (starting from
/// N = 10, M = 1000 over 11 levels) and writes the pointwise absolute errors
/// at x = 0.1 for explicit and implicit upwind schemes to "Errors.txt".

#include <fstream>
#include <iostream>

#include "advection_solver.hpp"

int main()
{
    int refinement_levels = 10;
    int N = 10;
    int M = 1000;
    Solver S;
    std::ofstream File;

    File.open("Errors.txt", std::ios::out);
    if (!File.is_open())
    {
        std::cerr << "Error: could not open Errors.txt for writing." << std::endl;
        return 1;
    }

    for (int i = 0; i <= refinement_levels; i++)
    {
        S.Solve(N, M);
        File << N << "\t" << S.Get_Error1() << "\t" << S.Get_Error2() << std::endl;
        N = N * 2;
        M = M * 2;
    }
    File.close();
    return 0;
}
