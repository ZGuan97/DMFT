#include "../src/solver/math_zone.h"

#include <Eigen/Dense>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>

using DFT_plus_DMFT::Matrix;
using DFT_plus_DMFT::hermitian_inverse_sqrt;
using DFT_plus_DMFT::lowdin_orthogonalize;
using Complex = std::complex<double>;

namespace
{
    void check(const bool condition, const std::string& message)
    {
        if(!condition)
            throw std::runtime_error(message);
    }

    template <typename Exception, typename Function>
    void expect_throw(Function function, const std::string& message)
    {
        try
        {
            function();
        }
        catch(const Exception&)
        {
            return;
        }
        throw std::runtime_error(message);
    }
}

int main()
{
    Matrix S(2, 2);
    S << Complex(2.0, 0.0), Complex(0.3, -0.2),
         Complex(0.3, 0.2), Complex(1.5, 0.0);
    const Matrix L = hermitian_inverse_sqrt(S);
    check((L*S*L - Matrix::Identity(2, 2)).norm() < 1.0e-12,
          "complex Hermitian inverse square root");

    Eigen::SelfAdjointEigenSolver<Matrix> solver(S);
    const Matrix expected = solver.eigenvectors()
        * solver.eigenvalues().array().sqrt().inverse().matrix().asDiagonal()
        * solver.eigenvectors().adjoint();
    check((L - expected).norm() < 1.0e-12,
          "inverse square root matches the previous expression");

    Matrix not_positive(2, 2);
    not_positive << 1.0, 2.0, 2.0, 1.0;
    expect_throw<std::domain_error>(
        [&] { hermitian_inverse_sqrt(not_positive); },
        "non-positive overlap must fail");
    expect_throw<std::invalid_argument>(
        [&] { hermitian_inverse_sqrt(Matrix::Ones(2, 3)); },
        "non-square overlap must fail");

    Matrix A(4, 2);
    A << Complex(1.0, 0.0), Complex(0.2, 0.1),
         Complex(0.0, 1.0), Complex(-0.3, 0.2),
         Complex(0.5, -0.2), Complex(1.0, 0.0),
         Complex(-0.1, 0.4), Complex(0.7, -0.1);
    const Matrix P = lowdin_orthogonalize(A);
    check(P.rows() == 4 && P.cols() == 2, "rectangular Lowdin shape");
    check((P.adjoint()*P - Matrix::Identity(2, 2)).norm() < 1.0e-12,
          "rectangular Lowdin orthogonality");

    Matrix rank_deficient = A;
    rank_deficient.col(1) = rank_deficient.col(0);
    expect_throw<std::domain_error>(
        [&] { lowdin_orthogonalize(rank_deficient); },
        "rank-deficient Lowdin input must fail");

    const Eigen::Vector4d energies(-1.0, 0.2, 0.5, 2.0);
    const Matrix H_loc = P.adjoint() * (energies.asDiagonal() * P);
    check((H_loc - H_loc.adjoint()).cwiseAbs().maxCoeff() < 1.0e-12,
          "local Hamiltonian from orthonormal projector is Hermitian");
    check(H_loc.diagonal().imag().cwiseAbs().maxCoeff() < 1.0e-12,
          "local energies are real");

    std::cout << "projector math tests passed\n";
    return 0;
}
