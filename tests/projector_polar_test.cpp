#include "../src/solver/math_zone.h"

#include <Eigen/Dense>

#include <cmath>
#include <complex>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

using DFT_plus_DMFT::Matrix;
using Complex = std::complex<double>;

namespace
{
    void check(const bool condition, const std::string& message)
    {
        if(!condition)
            throw std::runtime_error(message);
    }

    template <typename Function>
    void expect_throw(Function function, const std::string& message)
    {
        try
        {
            function();
        }
        catch(const std::exception&)
        {
            return;
        }
        throw std::runtime_error(message);
    }

    Matrix random_matrix(const int rows, const int cols, std::mt19937& gen)
    {
        std::normal_distribution<double> normal(0.0, 1.0);
        Matrix A(rows, cols);
        for(int i=0; i<rows; i++)
            for(int j=0; j<cols; j++)
                A(i,j) = Complex(normal(gen), normal(gen));
        return A;
    }
}

int main()
{
    std::mt19937 gen(12345);
    const Matrix A = random_matrix(8, 3, gen);
    const Matrix P = DFT_plus_DMFT::polar_orthogonalize(A);
    const Matrix residual = P.adjoint()*P - Matrix::Identity(3,3);
    check(residual.cwiseAbs().maxCoeff() < 1.0e-12,
          "polar orthogonalization produces orthonormal columns");

    const Matrix L = DFT_plus_DMFT::lowdin_orthogonalize(A);
    check((P - L).cwiseAbs().maxCoeff() < 1.0e-12,
          "polar and Lowdin orthogonalization agree for well-conditioned input");

    Matrix rank_deficient(8, 3);
    rank_deficient.col(0) = A.col(0);
    rank_deficient.col(1) = A.col(1);
    rank_deficient.col(2) = A.col(0) + A.col(1);
    expect_throw(
        [&] { DFT_plus_DMFT::polar_orthogonalize(rank_deficient); },
        "rank-deficient input must fail");

    Matrix ill_conditioned = A;
    ill_conditioned.col(2) = A.col(0) + 1.0e-13*A.col(1);
    expect_throw(
        [&] { DFT_plus_DMFT::polar_orthogonalize(ill_conditioned); },
        "ill-conditioned input must fail");

    expect_throw(
        [&] { DFT_plus_DMFT::polar_orthogonalize(Matrix(2,3)); },
        "wide input must fail");
    expect_throw(
        [&] { DFT_plus_DMFT::polar_orthogonalize(Matrix()); },
        "empty input must fail");

    std::cout << "projector polar tests passed\n";
    return 0;
}