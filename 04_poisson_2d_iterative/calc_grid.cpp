/// @file calc_grid.cpp
/// @brief Implementation of Matrix2D and Grid2D containers for the 2D Poisson
///        equation iterative solvers.

#include "calc_grid.hpp"

// 2D Matrix implementation

Matrix2D::Matrix2D(Matrix2D const &A) : Matrix(new double *[A.N + 1]), N(A.N), M(A.M)
{
    Matrix[0] = new double[(N + 1) * (M + 1)];
    for (int j = 0; j <= M; ++j)
    {
        Matrix[0][j] = A.Matrix[0][j];
    }
    for (int i = 1; i <= N; ++i)
    {
        Matrix[i] = Matrix[i - 1] + M + 1;
        for (int j = 0; j <= M; ++j)
        {
            Matrix[i][j] = A.Matrix[i][j];
        }
    }
}

Matrix2D::Matrix2D(int N, int M) : N(N), M(M)
{
    Matrix = new double *[N + 1];
    Matrix[0] = new double[(N + 1) * (M + 1)];
    for (int j = 0; j <= M; ++j)
    {
        Matrix[0][j] = 0;
    }
    for (int i = 1; i <= N; ++i)
    {
        Matrix[i] = Matrix[i - 1] + M + 1;
        for (int j = 0; j <= M; ++j)
        {
            Matrix[i][j] = 0;
        }
    }
}

Matrix2D::~Matrix2D()
{
    delete[] Matrix[0];
    delete[] Matrix;
}

void Matrix2D::Resize(int N, int M)
{
    this->N = N;
    this->M = M;

    delete[] Matrix[0];
    delete[] Matrix;

    Matrix = new double *[N + 1];
    Matrix[0] = new double[(N + 1) * (M + 1)];
    for (int j = 0; j <= M; ++j)
    {
        Matrix[0][j] = 0;
    }
    for (int i = 1; i <= N; ++i)
    {
        Matrix[i] = Matrix[i - 1] + M + 1;
        for (int j = 0; j <= M; ++j)
        {
            Matrix[i][j] = 0;
        }
    }
}

int Matrix2D::GetN() const
{
    return N;
}

int Matrix2D::GetM() const
{
    return M;
}

double Matrix2D::GetValue(int n, int m) const
{
    return Matrix[n][m];
}

void Matrix2D::SetValue(int n, int m, double const value)
{
    Matrix[n][m] = value;
}

Matrix2D &Matrix2D::operator=(Matrix2D const &B)
{
    if (this != &B)
    {
        Resize(B.GetN(), B.GetM());
        for (int i = 0; i <= N; ++i)
        {
            for (int j = 0; j <= M; ++j)
            {
                Matrix[i][j] = B.Matrix[i][j];
            }
        }
    }
    return *this;
}

// 2D Grid implementation

Grid2D::Grid2D(int N, double x0, double xN, int M, double y0, double yM)
    : Matrix2D(N, M),
      x0(x0),
      xN(xN),
      y0(y0),
      yM(yM),
      dx((xN - x0) / N),
      dy((yM - y0) / M)
{
}

Grid2D::~Grid2D() {}

double Grid2D::Getdx() const
{
    return dx;
}

double Grid2D::Getdy() const
{
    return dy;
}

double Grid2D::GetX(int n) const
{
    if ((n <= GetN()) && (n >= 0))
        return x0 + n * dx;
    else
        return -1;
}

double Grid2D::GetY(int m) const
{
    if ((m <= GetM()) && (m >= 0))
        return y0 + m * dy;
    else
        return -1;
}

void Grid2D::Reshape(int N, int M)
{
    Resize(N, M);
    dx = (xN - x0) / N;
    dy = (yM - y0) / M;
}
