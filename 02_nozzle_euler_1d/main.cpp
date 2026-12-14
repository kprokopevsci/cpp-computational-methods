/// @file main.cpp
/// @brief Grid-refinement benchmark driver comparing four finite-difference
///        schemes on smooth supersonic and normal-shock de Laval nozzle flows.
///
/// Nozzle geometry (dimensionless, x in [0, 1]):
///   A(x) = A_star + (1 - A_star) * (1 - x / x_star)^2,  x_star = 0.5, A_star = 0.5.
///
/// Usage:
///   ./nozzle_euler_1d [levels]
///   levels : Optional number of grid refinement levels (default: 5, giving
///            N = 16, 64, 256, 1024, 4096).
///
/// Outputs (automatically created under ./output/):
///   - output/Error.txt                : Throat density error vs. N for all 4 schemes and both regimes.
///   - output/smooth/<scheme>_<N>.txt  : Steady-state profiles (x, rho, u, p, Mach) for supersonic expansion.
///   - output/shock/<scheme>_<N>.txt   : Steady-state profiles for transonic normal-shock flow.

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "nozzle_solvers.hpp"

const double x_l = 0., x_r = 1.;
const double x_star = 0.5, A_star = 0.5;

// Dimensionless primitive boundary states {rho, u, p} for ideal gas (gamma = 1.4):
//   L  : Subsonic inlet at x = 0.
//   R1 : Supersonic outlet at x = 1 (shock-free expansion).
//   R2 : Subsonic outlet at x = 1 (standing normal shock in diverging section).
const double ro_l = 1., u_l = 1.0237498, p_l = 8.;
const double ro_r1 = 0.1933880, u_r1 = 5.2937598, p_r1 = 0.8018469;
const double ro_r2 = 0.8835893, u_r2 = 1.1586268, p_r2 = 7.0315558;

double L[3] = {ro_l, u_l, p_l};
double R1[3] = {ro_r1, u_r1, p_r1};
double R2[3] = {ro_r2, u_r2, p_r2};

/// @brief Parabolic converging-diverging nozzle cross-sectional area A(x).
double A(double x)
{
    return A_star + (1. - A_star) * (1. - x / x_star) * (1. - x / x_star);
}

/// @brief Derivative dA/dx of the parabolic nozzle cross-sectional area.
double dA(double x)
{
    return -2. * (1. - A_star) * (1. - x / x_star) / x_star;
}

int main(int argc, const char *argv[])
{
    int max_levels = 5;
    if (argc > 1)
    {
        max_levels = std::atoi(argv[1]);
        if (max_levels <= 0)
        {
            std::cerr << "Error: refinement levels must be a positive integer." << std::endl;
            return 1;
        }
    }

    std::filesystem::create_directories("output/smooth");
    std::filesystem::create_directories("output/shock");

    std::ofstream File, ErrorFile;
    std::stringstream path;
    int N = 1 << 4;
    double dt = 0.1 / N;
    double error[8];

    ErrorFile.open("output/Error.txt", std::ios::out);
    if (!ErrorFile.is_open())
    {
        std::cerr << "Error: could not open output/Error.txt for writing." << std::endl;
        return 1;
    }

    for (int i = 0; i < max_levels; i++)
    {
        std::cout << "Refinement level " << i << " (N = " << N << ")" << std::endl;
        one_step_LaxFriedrich_Solver oLFS(*A, *dA, N, x_l, x_r, dt, L, R1);
        error[0] = oLFS.Get_Error();

        path << "output/smooth/1-step_LF_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open 1-step LF smooth output file." << std::endl;
            return 1;
        }
        File << oLFS;
        File.close();

        oLFS.Resolve(L, R2);
        error[1] = oLFS.Get_Error();

        path << "output/shock/1-step_LF_Shock_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open 1-step LF shock output file." << std::endl;
            return 1;
        }
        File << oLFS;
        File.close();

        two_step_LaxFriedrich_Solver tLFS(*A, *dA, N, x_l, x_r, dt, L, R1);
        error[2] = tLFS.Get_Error();

        path << "output/smooth/2-step_LF_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open 2-step LF smooth output file." << std::endl;
            return 1;
        }
        File << tLFS;
        File.close();

        tLFS.Resolve(L, R2);
        error[3] = tLFS.Get_Error();

        path << "output/shock/2-step_LF_Shock_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open 2-step LF shock output file." << std::endl;
            return 1;
        }
        File << tLFS;
        File.close();

        MacCormack_Solver MCS(*A, *dA, N, x_l, x_r, dt, L, R1);
        error[4] = MCS.Get_Error();

        path << "output/smooth/MC_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open MacCormack smooth output file." << std::endl;
            return 1;
        }
        File << MCS;
        File.close();

        MCS.Resolve(L, R2);
        error[5] = MCS.Get_Error();

        path << "output/shock/MC_Shock_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open MacCormack shock output file." << std::endl;
            return 1;
        }
        File << MCS;
        File.close();

        Smoothed_MacCormack_Solver SMCS(*A, *dA, N, x_l, x_r, dt, L, R1);
        error[6] = SMCS.Get_Error();

        path << "output/smooth/SMC_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open smoothed MacCormack smooth output file." << std::endl;
            return 1;
        }
        File << SMCS;
        File.close();

        SMCS.Resolve(L, R2);
        error[7] = SMCS.Get_Error();

        path << "output/shock/SMC_Shock_Solution_" << N << ".txt";
        File.open(path.str(), std::ios::out);
        path.str(std::string());
        if (!File.is_open())
        {
            std::cerr << "Error: failed to open smoothed MacCormack shock output file." << std::endl;
            return 1;
        }
        File << SMCS;
        File.close();

        ErrorFile << N << "\t" << error[0] << "\t" << error[1] << "\t" << error[2] << "\t" << error[3] << "\t"
                  << error[4] << "\t" << error[5] << "\t" << error[6] << "\t" << error[7] << std::endl;
        N = N * 4;
        dt = dt / 4;
    }

    ErrorFile.close();

    return 0;
}
