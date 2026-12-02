#pragma once

#include "../matrix_types.h"

#include <Eigen/Dense>
#include <complex>
#include <vector>

namespace DFT_plus_DMFT
{
    Matrix hermitian_inverse_sqrt(const Matrix& S);
    Matrix lowdin_orthogonalize(const Matrix& A);
    Matrix polar_orthogonalize(const Matrix& A);
    Eigen::VectorXd compute_cwf_weights(
            const std::vector<double>& energies,
            const double Efermi,
            const double ep0,
            const double ep1,
            const double temperature);
}

void polynomial_regression(
            std::complex<double>* fw,
            double* freq,
            const int nomega,
            double& C1,
            double& C2,
            double& C3 );


//=================================
// Simpson integral got from ABACUS
// ================================
void Simpson_Integral(
            const int mesh,
            const double * const func,
            const double * const rab,
            double &asum );

void Simpson_Integral(
            const int mesh,
            const double * const func,
            const double dr,
            double &asum );

void Simpson_Integral_0toall(
            const int mesh,
            const double * const func,
            const double * const rab,
            double * const asum );

void Simpson_Integral_alltoinf(
            const int mesh,
            const double * const func,
            const double * const rab,
            double * const asum );
