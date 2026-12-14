/// @file nozzle_solvers.cpp
/// @brief Implementation of 1-step Lax-Friedrichs, 2-step Lax-Friedrichs,
///        MacCormack, and Lapidus-smoothed MacCormack solvers for quasi-1D
///        compressible nozzle flow.

#include "nozzle_solvers.hpp"

// 1-step Lax-Friedrichs scheme

one_step_LaxFriedrich_Solver::one_step_LaxFriedrich_Solver(double (*pt2A)(double), double (*pt2dA)(double), int N, double x_l, double x_r, double dt, double (&L)[3], double (&R)[3])
    : N(N), x_l(x_l), dx((x_r - x_l) / N), dt(dt), pt2A(pt2A), pt2dA(pt2dA)
{
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = Q[0][N / 2];

        QP2FS();
        Solver();
        Q2P();

        ro1 = Q[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

void one_step_LaxFriedrich_Solver::Memory_Init(double (&L)[3], double (&R)[3])
{
    double dro = (R[0] - L[0]) / N, du = (R[1] - L[1]) / N, dp = (R[2] - L[2]) / N;

    X = new double[N + 1];

    A = new double[N + 1];
    dA = new double[N + 1];
    A1 = new double[N];
    dA1 = new double[N];

    Q = new double *[3];
    Q[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        Q[i] = Q[i - 1] + N + 1;
    }

    F = new double *[3];
    F[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        F[i] = F[i - 1] + N + 1;
    }

    P = new double *[3];
    P[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        P[i] = P[i - 1] + N + 1;
    }

    S = new double[N + 1];

    Q1 = new double *[3];
    Q1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        Q1[i] = Q1[i - 1] + N;
    }

    F1 = new double *[3];
    F1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        F1[i] = F1[i - 1] + N;
    }

    P1 = new double *[3];
    P1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        P1[i] = P1[i - 1] + N;
    }

    S1 = new double[N];

    for (int i = 0; i <= N; i++)
    {
        X[i] = x_l + dx * i;
        A[i] = (*pt2A)(X[i]);
        dA[i] = (*pt2dA)(X[i]);

        P[0][i] = L[0] + dro * i;
        P[1][i] = L[1] + du * i;
        P[2][i] = L[2] + dp * i;
    }

    P2Q();

    for (int i = 0; i < N; i++)
    {
        A1[i] = (*pt2A)(X[i] + dx / 2.);
        dA1[i] = (*pt2dA)(X[i] + dx / 2.);
    }
}

void one_step_LaxFriedrich_Solver::Solver()
{
    for (int i = 1; i < N; i++)
    {
        Q[0][i] = 1 / 2. * (Q[0][i - 1] + Q[0][i + 1]) - dt / dx / 2. * (F[0][i + 1] - F[0][i - 1]);
        Q[1][i] = 1 / 2. * (Q[1][i - 1] + Q[1][i + 1]) - dt / dx / 2. * (F[1][i + 1] - F[1][i - 1]) + dt * S[i];
        Q[2][i] = 1 / 2. * (Q[2][i - 1] + Q[2][i + 1]) - dt / dx / 2. * (F[2][i + 1] - F[2][i - 1]);
    }
}

void one_step_LaxFriedrich_Solver::Q2P()
{
    for (int i = 0; i <= N; i++)
    {
        P[0][i] = Q[0][i] / A[i];
        P[1][i] = Q[1][i] / Q[0][i];
        P[2][i] = (Q[2][i] - Q[1][i] * Q[1][i] / Q[0][i] / 2.) * (y - 1.) / A[i];
    }
}

void one_step_LaxFriedrich_Solver::QP2FS()
{
    for (int i = 0; i <= N; i++)
    {
        F[0][i] = Q[1][i];
        F[1][i] = Q[1][i] * P[1][i] + P[2][i] * A[i];
        F[2][i] = (Q[2][i] + P[2][i] * A[i]) * P[1][i];

        S[i] = P[2][i] * dA[i];
    }
}

void one_step_LaxFriedrich_Solver::P2Q()
{
    for (int i = 0; i <= N; i++)
    {
        Q[0][i] = A[i] * P[0][i];
        Q[1][i] = A[i] * P[0][i] * P[1][i];
        Q[2][i] = A[i] * (P[2][i] / (y - 1.) + P[0][i] * P[1][i] * P[1][i] / 2.);
    }
}

void one_step_LaxFriedrich_Solver::DELETER()
{
    delete[] X;
    delete[] A;
    delete[] dA;
    delete[] A1;
    delete[] dA1;
    delete[] S;
    delete[] S1;
    delete[] Q[0];
    delete[] Q;
    delete[] F[0];
    delete[] F;
    delete[] P[0];
    delete[] P;
    delete[] Q1[0];
    delete[] Q1;
    delete[] F1[0];
    delete[] F1;
    delete[] P1[0];
    delete[] P1;
}

one_step_LaxFriedrich_Solver::~one_step_LaxFriedrich_Solver()
{
    DELETER();
}

std::ostream &operator<<(std::ostream &out, const one_step_LaxFriedrich_Solver &S)
{
    for (int i = 0; i <= S.N; i++)
    {
        out << S.X[i] << "\t" << S.P[0][i] << "\t" << S.P[1][i] << "\t" << S.P[2][i] << "\t"
            << S.P[1][i] / std::sqrt(S.y * S.P[2][i] / S.P[0][i]) << std::endl;
    }
    return out;
}

void one_step_LaxFriedrich_Solver::Resolve(double (&L)[3], double (&R)[3])
{
    DELETER();
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = Q[0][N / 2];

        QP2FS();
        Solver();
        Q2P();

        ro1 = Q[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

double one_step_LaxFriedrich_Solver::Get_Error()
{
    return std::fabs(P[0][N / 2] - dens_ref);
}

// 2-step Lax-Friedrichs scheme

two_step_LaxFriedrich_Solver::two_step_LaxFriedrich_Solver(double (*pt2A)(double), double (*pt2dA)(double), int N, double x_l, double x_r, double dt, double (&L)[3], double (&R)[3])
    : N(N), x_l(x_l), dx((x_r - x_l) / N), dt(dt), pt2A(pt2A), pt2dA(pt2dA)
{
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = P[0][N / 2];

        QP2FS();
        Solver_1();
        Q12P1();
        Q1P12F1S1();
        Solver_2();
        Q2P();

        ro1 = P[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

void two_step_LaxFriedrich_Solver::Memory_Init(double (&L)[3], double (&R)[3])
{
    double dro = (R[0] - L[0]) / N, du = (R[1] - L[1]) / N, dp = (R[2] - L[2]) / N;

    X = new double[N + 1];

    A = new double[N + 1];
    dA = new double[N + 1];
    A1 = new double[N];
    dA1 = new double[N];

    Q = new double *[3];
    Q[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        Q[i] = Q[i - 1] + N + 1;
    }

    F = new double *[3];
    F[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        F[i] = F[i - 1] + N + 1;
    }

    P = new double *[3];
    P[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        P[i] = P[i - 1] + N + 1;
    }

    S = new double[N + 1];

    Q1 = new double *[3];
    Q1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        Q1[i] = Q1[i - 1] + N;
    }

    F1 = new double *[3];
    F1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        F1[i] = F1[i - 1] + N;
    }

    P1 = new double *[3];
    P1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        P1[i] = P1[i - 1] + N;
    }

    S1 = new double[N];

    for (int i = 0; i <= N; i++)
    {
        X[i] = x_l + dx * i;
        A[i] = (*pt2A)(X[i]);
        dA[i] = (*pt2dA)(X[i]);

        P[0][i] = L[0] + dro * i;
        P[1][i] = L[1] + du * i;
        P[2][i] = L[2] + dp * i;
    }

    P2Q();

    for (int i = 0; i < N; i++)
    {
        A1[i] = (*pt2A)(X[i] + dx / 2.);
        dA1[i] = (*pt2dA)(X[i] + dx / 2.);
    }
}

void two_step_LaxFriedrich_Solver::Solver_1()
{
    for (int i = 0; i < N; i++)
    {
        Q1[0][i] = 1 / 2. * (Q[0][i] + Q[0][i + 1]) - dt / dx / 2. * (F[0][i + 1] - F[0][i]);
        Q1[1][i] = 1 / 2. * (Q[1][i] + Q[1][i + 1]) - dt / dx / 2. * (F[1][i + 1] - F[1][i]) + dt / 2. * S[i];
        Q1[2][i] = 1 / 2. * (Q[2][i] + Q[2][i + 1]) - dt / dx / 2. * (F[2][i + 1] - F[2][i]);
    }
}

void two_step_LaxFriedrich_Solver::Solver_2()
{
    for (int i = 1; i < N; i++)
    {
        Q[0][i] = 1 / 2. * (Q1[0][i - 1] + Q1[0][i]) - dt / dx / 2. * (F1[0][i] - F1[0][i - 1]);
        Q[1][i] = 1 / 2. * (Q1[1][i - 1] + Q1[1][i]) - dt / dx / 2. * (F1[1][i] - F1[1][i - 1]) + dt / 2. * S1[i];
        Q[2][i] = 1 / 2. * (Q1[2][i - 1] + Q1[2][i]) - dt / dx / 2. * (F1[2][i] - F1[2][i - 1]);
    }
}

void two_step_LaxFriedrich_Solver::Q2P()
{
    for (int i = 0; i <= N; i++)
    {
        P[0][i] = Q[0][i] / A[i];
        P[1][i] = Q[1][i] / Q[0][i];
        P[2][i] = (Q[2][i] - Q[1][i] * Q[1][i] / Q[0][i] / 2.) * (y - 1.) / A[i];
    }
}

void two_step_LaxFriedrich_Solver::QP2FS()
{
    for (int i = 0; i <= N; i++)
    {
        F[0][i] = Q[1][i];
        F[1][i] = Q[1][i] * P[1][i] + P[2][i] * A[i];
        F[2][i] = (Q[2][i] + P[2][i] * A[i]) * P[1][i];

        S[i] = P[2][i] * dA[i];
    }
}

void two_step_LaxFriedrich_Solver::Q12P1()
{
    for (int i = 0; i < N; i++)
    {
        P1[0][i] = Q1[0][i] / A1[i];
        P1[1][i] = Q1[1][i] / Q1[0][i];
        P1[2][i] = (Q1[2][i] - Q1[1][i] * Q1[1][i] / Q1[0][i] / 2.) * (y - 1.) / A1[i];
    }
}

void two_step_LaxFriedrich_Solver::Q1P12F1S1()
{
    for (int i = 0; i < N; i++)
    {
        F1[0][i] = Q1[1][i];
        F1[1][i] = Q1[1][i] * P1[1][i] + P1[2][i] * A1[i];
        F1[2][i] = (Q1[2][i] + P1[2][i] * A1[i]) * P1[1][i];

        S1[i] = P1[2][i] * dA1[i];
    }
}

void two_step_LaxFriedrich_Solver::P2Q()
{
    for (int i = 0; i <= N; i++)
    {
        Q[0][i] = A[i] * P[0][i];
        Q[1][i] = A[i] * P[0][i] * P[1][i];
        Q[2][i] = A[i] * (P[2][i] / (y - 1.) + P[0][i] * P[1][i] * P[1][i] / 2.);
    }
}

void two_step_LaxFriedrich_Solver::DELETER()
{
    delete[] X;
    delete[] A;
    delete[] dA;
    delete[] A1;
    delete[] dA1;
    delete[] S;
    delete[] S1;
    delete[] Q[0];
    delete[] Q;
    delete[] F[0];
    delete[] F;
    delete[] P[0];
    delete[] P;
    delete[] Q1[0];
    delete[] Q1;
    delete[] F1[0];
    delete[] F1;
    delete[] P1[0];
    delete[] P1;
}

two_step_LaxFriedrich_Solver::~two_step_LaxFriedrich_Solver()
{
    DELETER();
}

std::ostream &operator<<(std::ostream &out, const two_step_LaxFriedrich_Solver &S)
{
    for (int i = 0; i <= S.N; i++)
    {
        out << S.X[i] << "\t" << S.P[0][i] << "\t" << S.P[1][i] << "\t" << S.P[2][i] << "\t"
            << S.P[1][i] / std::sqrt(S.y * S.P[2][i] / S.P[0][i]) << std::endl;
    }
    return out;
}

void two_step_LaxFriedrich_Solver::Resolve(double (&L)[3], double (&R)[3])
{
    DELETER();
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = P[0][N / 2];

        QP2FS();
        Solver_1();
        Q12P1();
        Q1P12F1S1();
        Solver_2();
        Q2P();

        ro1 = P[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

double two_step_LaxFriedrich_Solver::Get_Error()
{
    return std::fabs(P[0][N / 2] - dens_ref);
}

// MacCormack's scheme

MacCormack_Solver::MacCormack_Solver(double (*pt2A)(double), double (*pt2dA)(double), int N, double x_l, double x_r, double dt, double (&L)[3], double (&R)[3])
    : N(N), x_l(x_l), dx((x_r - x_l) / N), dt(dt), pt2A(pt2A), pt2dA(pt2dA)
{
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = P[0][N / 2];

        QP2FS();
        Solver_1();
        Q12P1();
        Q1P12F1S1();
        Solver_2();
        Q2P();

        ro1 = P[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

void MacCormack_Solver::Memory_Init(double (&L)[3], double (&R)[3])
{
    double dro = (R[0] - L[0]) / N, du = (R[1] - L[1]) / N, dp = (R[2] - L[2]) / N;

    X = new double[N + 1];

    A = new double[N + 1];
    dA = new double[N + 1];

    Q = new double *[3];
    Q[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        Q[i] = Q[i - 1] + N + 1;
    }

    F = new double *[3];
    F[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        F[i] = F[i - 1] + N + 1;
    }

    P = new double *[3];
    P[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        P[i] = P[i - 1] + N + 1;
    }

    S = new double[N + 1];

    Q1 = new double *[3];
    Q1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        Q1[i] = Q1[i - 1] + N;
    }

    F1 = new double *[3];
    F1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        F1[i] = F1[i - 1] + N;
    }

    P1 = new double *[3];
    P1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        P1[i] = P1[i - 1] + N;
    }

    S1 = new double[N];

    for (int i = 0; i <= N; i++)
    {
        X[i] = x_l + dx * i;
        A[i] = (*pt2A)(X[i]);
        dA[i] = (*pt2dA)(X[i]);

        P[0][i] = L[0] + dro * i;
        P[1][i] = L[1] + du * i;
        P[2][i] = L[2] + dp * i;
    }

    P2Q();
}

void MacCormack_Solver::Solver_1()
{
    for (int i = 0; i < N; i++)
    {
        Q1[0][i] = Q[0][i] - dt / dx * (F[0][i + 1] - F[0][i]);
        Q1[1][i] = Q[1][i] - dt / dx * (F[1][i + 1] - F[1][i]) + dt * S[i];
        Q1[2][i] = Q[2][i] - dt / dx * (F[2][i + 1] - F[2][i]);
    }
}

void MacCormack_Solver::Solver_2()
{
    for (int i = 1; i < N; i++)
    {
        Q[0][i] = 1. / 2. * (Q[0][i] + Q1[0][i] - dt / dx * (F1[0][i] - F1[0][i - 1]));
        Q[1][i] = 1. / 2. * (Q[1][i] + Q1[1][i] - dt / dx * (F1[1][i] - F1[1][i - 1]) + dt * S1[i]);
        Q[2][i] = 1. / 2. * (Q[2][i] + Q1[2][i] - dt / dx * (F1[2][i] - F1[2][i - 1]));
    }
}

void MacCormack_Solver::Q2P()
{
    for (int i = 0; i <= N; i++)
    {
        P[0][i] = Q[0][i] / A[i];
        P[1][i] = Q[1][i] / Q[0][i];
        P[2][i] = (Q[2][i] - Q[1][i] * Q[1][i] / Q[0][i] / 2.) * (y - 1.) / A[i];
    }
}

void MacCormack_Solver::QP2FS()
{
    for (int i = 0; i <= N; i++)
    {
        F[0][i] = Q[1][i];
        F[1][i] = Q[1][i] * P[1][i] + P[2][i] * A[i];
        F[2][i] = (Q[2][i] + P[2][i] * A[i]) * P[1][i];

        S[i] = P[2][i] * dA[i];
    }
}

void MacCormack_Solver::Q12P1()
{
    for (int i = 0; i < N; i++)
    {
        P1[0][i] = Q1[0][i] / A[i];
        P1[1][i] = Q1[1][i] / Q1[0][i];
        P1[2][i] = (Q1[2][i] - Q1[1][i] * Q1[1][i] / Q1[0][i] / 2.) * (y - 1.) / A[i];
    }
}

void MacCormack_Solver::Q1P12F1S1()
{
    for (int i = 0; i < N; i++)
    {
        F1[0][i] = Q1[1][i];
        F1[1][i] = Q1[1][i] * P1[1][i] + P1[2][i] * A[i];
        F1[2][i] = (Q1[2][i] + P1[2][i] * A[i]) * P1[1][i];

        S1[i] = P1[2][i] * dA[i];
    }
}

void MacCormack_Solver::P2Q()
{
    for (int i = 0; i <= N; i++)
    {
        Q[0][i] = A[i] * P[0][i];
        Q[1][i] = A[i] * P[0][i] * P[1][i];
        Q[2][i] = A[i] * (P[2][i] / (y - 1.) + P[0][i] * P[1][i] * P[1][i] / 2.);
    }
}

void MacCormack_Solver::DELETER()
{
    delete[] X;
    delete[] A;
    delete[] dA;
    delete[] S;
    delete[] S1;
    delete[] Q[0];
    delete[] Q;
    delete[] F[0];
    delete[] F;
    delete[] P[0];
    delete[] P;
    delete[] Q1[0];
    delete[] Q1;
    delete[] F1[0];
    delete[] F1;
    delete[] P1[0];
    delete[] P1;
}

MacCormack_Solver::~MacCormack_Solver()
{
    DELETER();
}

std::ostream &operator<<(std::ostream &out, const MacCormack_Solver &S)
{
    for (int i = 0; i <= S.N; i++)
    {
        out << S.X[i] << "\t" << S.P[0][i] << "\t" << S.P[1][i] << "\t" << S.P[2][i] << "\t"
            << S.P[1][i] / std::sqrt(S.y * S.P[2][i] / S.P[0][i]) << std::endl;
    }
    return out;
}

void MacCormack_Solver::Resolve(double (&L)[3], double (&R)[3])
{
    DELETER();
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = P[0][N / 2];

        QP2FS();
        Solver_1();
        Q12P1();
        Q1P12F1S1();
        Solver_2();
        Q2P();

        ro1 = P[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

double MacCormack_Solver::Get_Error()
{
    return std::fabs(P[0][N / 2] - dens_ref);
}

// Smoothed MacCormack's scheme (Lapidus artificial viscosity)

Smoothed_MacCormack_Solver::Smoothed_MacCormack_Solver(double (*pt2A)(double), double (*pt2dA)(double), int N, double x_l, double x_r, double dt, double (&L)[3], double (&R)[3])
    : N(N), x_l(x_l), dx((x_r - x_l) / N), dt(dt), pt2A(pt2A), pt2dA(pt2dA)
{
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = P[0][N / 2];

        QP2FS();
        Solver_1();
        Q12P1();
        Q1P12F1S1();
        Solver_2();
        Q2P();
        Smoother();
        Q2P();

        ro1 = P[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

void Smoothed_MacCormack_Solver::Memory_Init(double (&L)[3], double (&R)[3])
{
    double dro = (R[0] - L[0]) / N, du = (R[1] - L[1]) / N, dp = (R[2] - L[2]) / N;

    X = new double[N + 1];

    A = new double[N + 1];
    dA = new double[N + 1];

    Q = new double *[3];
    Q[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        Q[i] = Q[i - 1] + N + 1;
    }

    dQ = new double *[3];
    dQ[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        dQ[i] = dQ[i - 1] + N + 1;
    }

    F = new double *[3];
    F[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        F[i] = F[i - 1] + N + 1;
    }

    P = new double *[3];
    P[0] = new double[3 * (N + 1)];
    for (int i = 1; i < 3; i++)
    {
        P[i] = P[i - 1] + N + 1;
    }

    S = new double[N + 1];

    Q1 = new double *[3];
    Q1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        Q1[i] = Q1[i - 1] + N;
    }

    F1 = new double *[3];
    F1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        F1[i] = F1[i - 1] + N;
    }

    P1 = new double *[3];
    P1[0] = new double[3 * N];
    for (int i = 1; i < 3; i++)
    {
        P1[i] = P1[i - 1] + N;
    }

    S1 = new double[N];

    for (int i = 0; i <= N; i++)
    {
        X[i] = x_l + dx * i;
        A[i] = (*pt2A)(X[i]);
        dA[i] = (*pt2dA)(X[i]);

        P[0][i] = L[0] + dro * i;
        P[1][i] = L[1] + du * i;
        P[2][i] = L[2] + dp * i;
    }

    P2Q();
}

void Smoothed_MacCormack_Solver::Solver_1()
{
    for (int i = 0; i < N; i++)
    {
        Q1[0][i] = Q[0][i] - dt / dx * (F[0][i + 1] - F[0][i]);
        Q1[1][i] = Q[1][i] - dt / dx * (F[1][i + 1] - F[1][i]) + dt * S[i];
        Q1[2][i] = Q[2][i] - dt / dx * (F[2][i + 1] - F[2][i]);
    }
}

void Smoothed_MacCormack_Solver::Solver_2()
{
    for (int i = 1; i < N; i++)
    {
        Q[0][i] = 1. / 2. * (Q[0][i] + Q1[0][i] - dt / dx * (F1[0][i] - F1[0][i - 1]));
        Q[1][i] = 1. / 2. * (Q[1][i] + Q1[1][i] - dt / dx * (F1[1][i] - F1[1][i - 1]) + dt * S1[i]);
        Q[2][i] = 1. / 2. * (Q[2][i] + Q1[2][i] - dt / dx * (F1[2][i] - F1[2][i - 1]));
    }
}

void Smoothed_MacCormack_Solver::Smoother()
{
    for (int i = 0; i < N; i++)
    {
        dQ[0][i] = std::fabs(P[1][i + 1] - P[1][i]) * (Q[0][i + 1] - Q[0][i]);
        dQ[1][i] = std::fabs(P[1][i + 1] - P[1][i]) * (Q[1][i + 1] - Q[1][i]);
        dQ[2][i] = std::fabs(P[1][i + 1] - P[1][i]) * (Q[2][i + 1] - Q[2][i]);
    }
    for (int i = 1; i < N; i++)
    {
        Q[0][i] = Q[0][i] + chi * dt / dx * (dQ[0][i] - dQ[0][i - 1]);
        Q[1][i] = Q[1][i] + chi * dt / dx * (dQ[1][i] - dQ[1][i - 1]);
        Q[2][i] = Q[2][i] + chi * dt / dx * (dQ[2][i] - dQ[2][i - 1]);
    }
}

void Smoothed_MacCormack_Solver::Q2P()
{
    for (int i = 0; i <= N; i++)
    {
        P[0][i] = Q[0][i] / A[i];
        P[1][i] = Q[1][i] / Q[0][i];
        P[2][i] = (Q[2][i] - Q[1][i] * Q[1][i] / Q[0][i] / 2.) * (y - 1.) / A[i];
    }
}

void Smoothed_MacCormack_Solver::QP2FS()
{
    for (int i = 0; i <= N; i++)
    {
        F[0][i] = Q[1][i];
        F[1][i] = Q[1][i] * P[1][i] + P[2][i] * A[i];
        F[2][i] = (Q[2][i] + P[2][i] * A[i]) * P[1][i];

        S[i] = P[2][i] * dA[i];
    }
}

void Smoothed_MacCormack_Solver::Q12P1()
{
    for (int i = 0; i < N; i++)
    {
        P1[0][i] = Q1[0][i] / A[i];
        P1[1][i] = Q1[1][i] / Q1[0][i];
        P1[2][i] = (Q1[2][i] - Q1[1][i] * Q1[1][i] / Q1[0][i] / 2.) * (y - 1.) / A[i];
    }
}

void Smoothed_MacCormack_Solver::Q1P12F1S1()
{
    for (int i = 0; i < N; i++)
    {
        F1[0][i] = Q1[1][i];
        F1[1][i] = Q1[1][i] * P1[1][i] + P1[2][i] * A[i];
        F1[2][i] = (Q1[2][i] + P1[2][i] * A[i]) * P1[1][i];

        S1[i] = P1[2][i] * dA[i];
    }
}

void Smoothed_MacCormack_Solver::P2Q()
{
    for (int i = 0; i <= N; i++)
    {
        Q[0][i] = A[i] * P[0][i];
        Q[1][i] = A[i] * P[0][i] * P[1][i];
        Q[2][i] = A[i] * (P[2][i] / (y - 1.) + P[0][i] * P[1][i] * P[1][i] / 2.);
    }
}

void Smoothed_MacCormack_Solver::DELETER()
{
    delete[] X;
    delete[] A;
    delete[] dA;
    delete[] S;
    delete[] S1;
    delete[] Q[0];
    delete[] Q;
    delete[] dQ[0];
    delete[] dQ;
    delete[] F[0];
    delete[] F;
    delete[] P[0];
    delete[] P;
    delete[] Q1[0];
    delete[] Q1;
    delete[] F1[0];
    delete[] F1;
    delete[] P1[0];
    delete[] P1;
}

Smoothed_MacCormack_Solver::~Smoothed_MacCormack_Solver()
{
    DELETER();
}

std::ostream &operator<<(std::ostream &out, const Smoothed_MacCormack_Solver &S)
{
    for (int i = 0; i <= S.N; i++)
    {
        out << S.X[i] << "\t" << S.P[0][i] << "\t" << S.P[1][i] << "\t" << S.P[2][i] << "\t"
            << S.P[1][i] / std::sqrt(S.y * S.P[2][i] / S.P[0][i]) << std::endl;
    }
    return out;
}

void Smoothed_MacCormack_Solver::Resolve(double (&L)[3], double (&R)[3])
{
    DELETER();
    double ro0 = 0., ro1 = 0.;
    int i = 0;
    Memory_Init(L, R);
    do
    {
        i++;
        ro0 = P[0][N / 2];

        QP2FS();
        Solver_1();
        Q12P1();
        Q1P12F1S1();
        Solver_2();
        Q2P();
        Smoother();
        Q2P();

        ro1 = P[0][N / 2];
    } while ((std::fabs(ro1 - ro0) / dt / ro1 > tol) && (i < max_iters));

    if (i == max_iters)
    {
        std::cout << "The maximum number of iterations(" << max_iters << ") has been reached" << std::endl;
    }
}

double Smoothed_MacCormack_Solver::Get_Error()
{
    return std::fabs(P[0][N / 2] - dens_ref);
}
