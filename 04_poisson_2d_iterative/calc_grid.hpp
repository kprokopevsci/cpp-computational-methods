/// @file calc_grid.hpp
/// @brief Contiguous 2D matrix container and rectangular 2D spatial grid
///        abstraction on [x0, xN] x [y0, yM] for elliptic PDE solvers.

#pragma once

/// @brief Contiguous row-major 2D matrix storing (N+1) x (M+1) grid nodes
///        indexed inclusively over [0..N] x [0..M].
class Matrix2D
{
    double **Matrix = nullptr;
    int N, M;

public:
    /// @brief Deep-copy constructor.
    Matrix2D(Matrix2D const &A);

    /// @brief Allocates a zero-initialized (N+1) x (M+1) matrix.
    Matrix2D(int N, int M);

    /// @brief Releases contiguous matrix storage.
    virtual ~Matrix2D();

    /// @brief Re-allocates storage to (N+1) x (M+1) zeros (discards prior data).
    void Resize(int N, int M);

    int GetN() const;
    int GetM() const;
    double GetValue(int n, int m) const;
    void SetValue(int n, int m, double const value);

    /// @brief Deep-copy assignment operator.
    Matrix2D &operator=(Matrix2D const &B);
};

/// @brief Uniform 2D Cartesian grid on [x0, xN] x [y0, yM] with N x M cells
///        and spacings dx = (xN - x0)/N, dy = (yM - y0)/M.
class Grid2D : public Matrix2D
{
    const double x0, xN, y0, yM;
    double dx, dy;

public:
    /// @brief Constructs a zero-initialized grid on [x0, xN] x [y0, yM] with N x M cells.
    Grid2D(int N, double x0, double xN, int M, double y0, double yM);
    ~Grid2D() override;

    double Getdx() const;
    double Getdy() const;

    /// @brief Returns x_n = x0 + n * dx for n in [0..N], or -1 if out of range.
    double GetX(int n) const;

    /// @brief Returns y_m = y0 + m * dy for m in [0..M], or -1 if out of range.
    double GetY(int m) const;

    /// @brief Resizes the grid to N x M cells and updates dx and dy (discards prior data).
    void Reshape(int N, int M);
};
