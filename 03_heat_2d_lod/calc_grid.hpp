/// @file calc_grid.hpp
/// @brief Contiguous 2D/3D array containers and uniform space-time grid
///        abstraction on [0, 1]^2 x [0, 1] for the 2D heat equation solver.

#pragma once

/// @brief Contiguous row-major 2D matrix of size N x M (indices [0..N-1] x [0..M-1]).
class Matrix2D
{
    double **Matrix = nullptr;
    const int N, M;

public:
    /// @brief Deep-copy constructor.
    Matrix2D(Matrix2D const &A);

    /// @brief Allocates a zero-initialized N x M matrix.
    Matrix2D(int N, int M);

    /// @brief Releases contiguous matrix storage.
    ~Matrix2D();

    Matrix2D &operator=(const Matrix2D &) = delete;

    int GetN() const;
    int GetM() const;
    double GetValue(int n, int m) const;
    void SetValue(int n, int m, double const value);
};

/// @brief Contiguous 3D array of size (P+1) x (N+1) x (M+1) storing time slices
///        p in [0..P] over spatial grid nodes (n, m) in [0..N] x [0..M].
class Matrix3D
{
    double ***Matrix = nullptr;
    const int P, N, M;

public:
    /// @brief Deep-copy constructor.
    Matrix3D(Matrix3D const &A);

    /// @brief Allocates a zero-initialized (P+1) x (N+1) x (M+1) 3D array.
    Matrix3D(int P, int N, int M);

    /// @brief Releases contiguous 3D storage.
    ~Matrix3D();

    Matrix3D &operator=(const Matrix3D &) = delete;

    int GetP() const;
    int GetN() const;
    int GetM() const;

    double GetValue(int p, int n, int m) const;
    void SetValue(int p, int n, int m, double const value);

    /// @brief Copies a 2D slice A[0..N-1][0..M-1] into time layer p.
    void SetLayer(int p, Matrix2D const &A);

    /// @brief Extracts time layer p[0..N-1][0..M-1] by value as a Matrix2D.
    Matrix2D GetLayer(int p) const;
};

/// @brief Uniform space-time grid on (t, x, y) in [0, 1] x [0, 1] x [0, 1]
///        with step sizes dt = 1/P, dx = 1/N, dy = 1/M.
class CalcGrid2D
{
    Matrix3D Matrix;
    const double dx, dy, dt;

public:
    /// @brief Constructs a zero-initialized space-time grid with P time steps
    ///        and N x M spatial cells.
    CalcGrid2D(int P, int N, int M);
    ~CalcGrid2D();

    int GetP() const;
    int GetN() const;
    int GetM() const;

    double Getdx() const;
    double Getdy() const;
    double Getdt() const;

    /// @brief Returns x_n = n * dx for n in [0..N], or -1 if out of range.
    double GetX(int n) const;

    /// @brief Returns y_m = m * dy for m in [0..M], or -1 if out of range.
    double GetY(int m) const;

    /// @brief Returns t_p = p * dt for p in [0..P], or -1 if out of range.
    double GetT(int p) const;

    void SetValue(int p, int n, int m, double value);
    double GetValue(int p, int n, int m) const;

    /// @brief Extracts time layer p as a Matrix2D copy.
    Matrix2D GetLayer(int p) const;

    /// @brief Copies a 2D matrix into time layer p.
    void SetLayer(int p, Matrix2D &A);
};
