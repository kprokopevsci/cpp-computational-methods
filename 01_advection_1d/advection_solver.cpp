/// @file advection_solver.cpp
/// @brief Implementation of explicit and implicit upwind finite-difference
///        solvers for the 1D linear advection equation.

#include "advection_solver.hpp"

#include <cmath>
#include <vector>

Solver::Solver()
{
    CREATE_VAR();
    E_SOLVER();
    I_SOLVER();
}

Solver::Solver(int N, int M) : N(N), M(M)
{
    CREATE_VAR();
    E_SOLVER();
    I_SOLVER();
}

Solver::~Solver()
{
    DELETER();
}

double Solver::U0(double x)
{
    return 1. - x;
}

double Solver::G2(double /*t*/) // Right boundary condition at x = 1
{
    return 2.;
}

double Solver::Solution_Func(double x, double t)
{
    if (x <= 1 + a * t)
        return U0(x - a * t);
    else
        return G2(x / a - t);
}

void Solver::CREATE_VAR()
{
    dx = (x1 - x0) / N;
    dt = t_fin / M;
    X = new double[N + 1];
    U1 = new double[N + 1];
    U2 = new double[N + 1];
    Solution = new double[N + 1];
    for (int i = 0; i <= N; i++)
    {
        X[i] = x0 + i * dx;
        U1[i] = U0(X[i]);
        U2[i] = U1[i];
        Solution[i] = Solution_Func(X[i], t_fin);
    }
}

void Solver::E_SOLVER()
{
    std::vector<double> u_next(N + 1);
    double error = 0.;
    if (dx / dt >= -a)
    {
        for (int m = 0; m < M; m++)
        {
            t1 = t1 + dt;
            for (int i = 0; i < N; i++)
            {
                u_next[i] = U1[i] - a * dt / dx * (U1[i + 1] - U1[i]);
            }
            u_next[N] = G2(t1);
            for (int i = 0; i <= N; i++)
            {
                U1[i] = u_next[i];
            }
        }
    }
    else
    {
        for (int i = 0; i <= N; i++)
        {
            U1[i] = 0;
        }
    }

    Max_Error1 = 0;
    Mean_Error1 = 0;
    for (int i = 0; i <= N; i++)
    {
        error = std::fabs(Solution[i] - U1[i]);
        if (X[i] == 0.1)
            Error1 = error;
        if (error > Max_Error1)
            Max_Error1 = error;
        Mean_Error1 += error;
    }
    Mean_Error1 = Mean_Error1 / (N + 1);
}

void Solver::I_SOLVER()
{
    std::vector<double> u_next(N + 1);
    double error = 0.;
    for (int m = 0; m < M; m++)
    {
        t2 = t2 + dt;
        u_next[N] = G2(t2);
        for (int i = N - 1; i >= 0; i--)
        {
            u_next[i] = (U2[i] * dx - a * dt * (u_next[i + 1])) / (dx - a * dt);
        }
        for (int i = 0; i <= N; i++)
        {
            U2[i] = u_next[i];
        }
    }

    Max_Error2 = 0;
    Mean_Error2 = 0;
    for (int i = 0; i <= N; i++)
    {
        error = std::fabs(Solution[i] - U2[i]);
        if (X[i] == 0.1)
            Error2 = error;
        if (error > Max_Error2)
            Max_Error2 = error;
        Mean_Error2 += error;
    }
    Mean_Error2 = Mean_Error2 / (N + 1);
}

void Solver::Solve(int n, int m)
{
    N = n;
    M = m;
    t1 = 0.;
    t2 = 0.;
    Error1 = -1.;
    Error2 = -1.;
    DELETER();
    CREATE_VAR();
    E_SOLVER();
    I_SOLVER();
}

void Solver::DELETER()
{
    delete[] X;
    delete[] U1;
    delete[] U2;
    delete[] Solution;
}

double *Solver::Get_X()
{
    double *X_Copy = new double[N + 1];
    for (int i = 0; i <= N; i++)
    {
        X_Copy[i] = X[i];
    }

    return X_Copy;
}

double *Solver::Get_U1()
{
    double *U1_Copy = new double[N + 1];
    for (int i = 0; i <= N; i++)
    {
        U1_Copy[i] = U1[i];
    }
    return U1_Copy;
}

double *Solver::Get_U2()
{
    double *U2_Copy = new double[N + 1];
    for (int i = 0; i <= N; i++)
    {
        U2_Copy[i] = U2[i];
    }
    return U2_Copy;
}

double *Solver::Get_Solution()
{
    double *Solution_Copy = new double[N + 1];
    for (int i = 0; i <= N; i++)
    {
        Solution_Copy[i] = Solution[i];
    }
    return Solution_Copy;
}

double Solver::Get_Error1()
{
    return Error1;
}

double Solver::Get_Error2()
{
    return Error2;
}

double Solver::Get_Mean_Error1()
{
    return Mean_Error1;
}

double Solver::Get_Mean_Error2()
{
    return Mean_Error2;
}

double Solver::Get_Max_Error1()
{
    return Max_Error1;
}

double Solver::Get_Max_Error2()
{
    return Max_Error2;
}

void Solver::Save_Solution()
{
    std::ofstream File;
    File.open("Solution.txt", std::ios::out);
    if (!File.is_open())
    {
        std::cerr << "Error: could not open Solution.txt for writing." << std::endl;
    }
    else
    {
        for (int i = 0; i <= N; i++)
        {
            File << *(X + i) << "\t" << *(Solution + i) << "\t" << *(U1 + i) << "\t" << *(U2 + i) << std::endl;
        }
        File.close();
    }
}
