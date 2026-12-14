/// @file solve_profile.cpp
/// @brief CLI driver that solves the 1D linear advection equation on a
///        user-specified (N, M) grid and writes "Solution.txt".
///
/// Usage:
///   ./advection_profile <N> <M>
///   where N is the number of spatial intervals on [0, 1] and M is the number
///   of time steps on [0, 0.25].

#include <cstdlib>
#include <iostream>

#include "advection_solver.hpp"

int main(int argc, const char *argv[])
{
    if (argc < 3)
    {
        std::cerr << "Usage: " << argv[0] << " <N> <M>" << std::endl;
        return 1;
    }

    int N = std::atoi(argv[1]);
    int M = std::atoi(argv[2]);
    if (N <= 0 || M <= 0)
    {
        std::cerr << "Error: N and M must be positive integers." << std::endl;
        return 1;
    }

    Solver S(N, M);
    S.Save_Solution();
    return 0;
}
