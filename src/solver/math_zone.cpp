#include "math_zone.h"
#include "../constants.h"
#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/SVD>

#include <cmath>
#include <iostream>
#include <cstdlib>   //Use exit function
#include <stdexcept>
#include <sstream>
#include <iomanip>
#include <limits>
#include <algorithm>

namespace DFT_plus_DMFT
{
    Matrix hermitian_inverse_sqrt(const Matrix& S)
    {
        if(S.rows() == 0 || S.rows() != S.cols())
            throw std::invalid_argument("Hermitian inverse square root requires a nonempty square matrix");

        Eigen::SelfAdjointEigenSolver<Matrix> solver;
        solver.compute(S.selfadjointView<Eigen::Upper>());
        if(solver.info() != Eigen::Success)
            throw std::runtime_error("Hermitian eigensolver failed");

        const auto& eigenvalues = solver.eigenvalues();
        for(int i=0; i<eigenvalues.size(); i++)
            if(!std::isfinite(eigenvalues[i]) || !(eigenvalues[i] > 0.0) ||
                  std::fabs(eigenvalues[i]) < 1.0e-12)
                throw std::domain_error("matrix is not positive definite");

        return solver.operatorInverseSqrt();
    }

    Matrix lowdin_orthogonalize(const Matrix& A)
    {
        if(A.rows() == 0 || A.cols() == 0)
            throw std::invalid_argument("Lowdin orthogonalization requires a nonempty matrix");

        const Matrix P = A * hermitian_inverse_sqrt(A.adjoint()*A);
        const Matrix residual = P.adjoint()*P - Matrix::Identity(P.cols(), P.cols());
        if(!residual.allFinite() || residual.cwiseAbs().maxCoeff() > 1.0e-10)
            throw std::runtime_error("Lowdin orthogonalization produced a non-orthonormal projector");
        return P;
    }

    Matrix polar_orthogonalize(const Matrix& A)
    {
        if(A.rows() == 0 || A.cols() == 0)
            throw std::invalid_argument("polar orthogonalization requires a nonempty matrix");
        if(A.rows() < A.cols())
            throw std::invalid_argument("polar orthogonalization requires at least as many rows as columns");

        Eigen::JacobiSVD<Matrix> svd(A, Eigen::ComputeThinU | Eigen::ComputeThinV);
        if(svd.info() != Eigen::Success)
            throw std::runtime_error("SVD did not converge");
        const auto& singular_values = svd.singularValues();
        for(int i=0; i<A.cols(); i++)
            if(!std::isfinite(singular_values[i]))
                throw std::runtime_error("non-finite singular value");

        const double s_max = singular_values[0];
        const double s_min = singular_values[static_cast<std::size_t>(A.cols() - 1)];
        const double rank_tolerance =
                std::numeric_limits<double>::epsilon()*
                static_cast<double>(std::max(A.rows(), A.cols()))*s_max;

        if(!(s_max > 0.0) || s_min <= rank_tolerance)
        {
            std::ostringstream message;
            message << "rank-deficient matrix"
                            << std::setprecision(17)
                            << " s_max=" << s_max
                            << " s_min=" << s_min
                            << " rank_tolerance=" << rank_tolerance;
            throw std::runtime_error(message.str());
        }

        const double rcond = s_min/s_max;
        if(!std::isfinite(rcond) || rcond < 1.0e-10)
        {
            std::ostringstream message;
            message << "ill-conditioned matrix"
                            << std::setprecision(17)
                            << " s_max=" << s_max
                            << " s_min=" << s_min
                            << " rcond=" << rcond;
            throw std::runtime_error(message.str());
        }

        const Matrix P = svd.matrixU() * svd.matrixV().adjoint();
        const Matrix residual = P.adjoint()*P - Matrix::Identity(P.cols(), P.cols());
        if(!residual.allFinite() || residual.cwiseAbs().maxCoeff() > 1.0e-10)
            throw std::runtime_error("polar orthogonalization produced a non-orthonormal projector");
        return P;
    }

    Eigen::VectorXd compute_cwf_weights(
            const std::vector<double>& energies,
            const double Efermi,
            const double ep0,
            const double ep1,
            const double temperature)
    {
        if(energies.empty() || !std::isfinite(Efermi) ||
              !std::isfinite(ep0) || !std::isfinite(ep1) ||
              !std::isfinite(temperature) || !(ep0 < ep1) ||
              !(temperature > 0.0))
            throw std::runtime_error("invalid CWF weight parameters");

        const double epsi0 = Efermi + ep0/GLC::Hartree_to_eV;
        const double epsi1 = Efermi + ep1/GLC::Hartree_to_eV;
        const double beta = GLC::Hartree_to_eV/temperature;
        if(!std::isfinite(epsi0) || !std::isfinite(epsi1) ||
              !std::isfinite(beta) || !(epsi0 < epsi1))
            throw std::runtime_error("non-finite CWF energy conversion");

        Eigen::VectorXd weights(energies.size());
        const double weight_tolerance =
                64.0*std::numeric_limits<double>::epsilon();
        for(int iband=0; iband<static_cast<int>(energies.size()); iband++)
        {
            const double energy = energies[iband];
            if(!std::isfinite(energy))
                throw std::runtime_error("non-finite KS energy");

            const double lower_exponent = beta*(epsi0 - energy);
            const double upper_exponent = beta*(energy - epsi1);
            double weight = 0.0;
            if(lower_exponent < 25.0 && upper_exponent < 25.0)
                weight = 1.0/(1.0 + std::exp(lower_exponent))
                              + 1.0/(1.0 + std::exp(upper_exponent)) - 1.0;

            if(!std::isfinite(weight) || weight < -weight_tolerance ||
                  weight > 1.0 + weight_tolerance)
                throw std::runtime_error("invalid CWF window weight");

            weights[iband] = std::max(0.0, std::min(1.0, weight));
        }
        return weights;
    }
}

void polynomial_regression(std::complex<double>* fw, double* freq,
                                        const int nomega, double& C1, double& C2, double& C3)
{
    //=========================polynomial regression========================
    //         Adapted from the CT-HYB solver of G.L.
    //  Calculate the coefficients of high-frequency tail of
    //  imaginary-frequency hybridization function and Green's function etc.
    //  f(iw_n) = C1/iw_n + C2/(iw_n)^2 + c3/(iw_n)^3
    //  f(tau) = -C1/2 + C2/4*(-beta + 2tau) + C3/4(beta tau - tau^2)
    //  The caller selects the high-frequency points used in the fit.

    const std::complex<double> im(0.0,1.0);

    Eigen::Matrix3cd C = Eigen::Matrix3cd::Zero();

    std::complex<double> D1(0.0,0.0), D2(0.0,0.0), D3(0.0,0.0);

    for(int iomega=0; iomega<nomega; iomega++)
    {
        C(0,0) += -1.0/std::pow(freq[iomega],2);
        C(0,1) += im/std::pow(freq[iomega],3);
        C(0,2) += 1.0/std::pow(freq[iomega],4);
        C(1,2) += -im/std::pow(freq[iomega],5);
        C(2,2) += -1.0/std::pow(freq[iomega],6);

        D1 += fw[iomega]/(im*freq[iomega]);
        D2 += -fw[iomega]/std::pow(freq[iomega],2);
        D3 += im*fw[iomega]/std::pow(freq[iomega],3);
    }

    C(1,0) = C(0,1);
    C(1,1) = C(0,2);
    C(2,0) = C(0,2);
    C(2,1) = C(1,2);

    const Eigen::Vector3cd coefficients = C.partialPivLu().solve(Eigen::Vector3cd(D1, D2, D3));
    C1 = coefficients[0].real();
    C2 = coefficients[1].real();
    C3 = coefficients[2].real();

    return;
}

void Simpson_Integral(
            const int mesh,
            const double* const func,
            const double* const rab,
            double &asum )
{
    /*     simpson's rule integration. On input:
    !      mesh = mhe number of grid points (should be odd)
    !      func(i)= function to be integrated
    !      rab(i) = r(i) * dr(i)/di * di
    !      For the logarithmic grid not including r=0 :
    !      r(i) = r_0*exp((i-1)*dx) ==> rab(i)=r(i)*dx
    !      For the logarithmic grid including r=0 :
    !      r(i) = a(exp((i-1)*dx)-1) ==> rab(i)=(r(i)+a)*dx
    !      Output in asum = \sum_i c_i f(i)*rab(i) = \int_0^\infty f(r) dr
    !      where c_i are alternativaly 2/3, 4/3 except c_1 = c_mesh = 1/3
    */
    //  simpson's rule integrator for function stored on the
    //  radial logarithmic mesh
    //  routine assumes that mesh is an odd number so run check

    if(mesh%2!=1){
        std::cerr << "The number of mesh must be odd in Simpson integral" << std::endl;
        std::exit(EXIT_FAILURE);
    }

    asum = 0.00;
    const size_t end = mesh-2;
    for( size_t i=1; i!=end; i+=2 )
    {
        const double f1 = func[i]*rab[i];
        asum += f1 + f1 + func[i+1]*rab[i+1];
    }
    const double f1 = func[mesh-2]*rab[mesh-2];
    asum += f1+f1;
    asum += asum;
    asum += func[0]*rab[0] + func[mesh-1]*rab[mesh-1];
    asum /= 3.0;
    return;
}// end subroutine simpson

void Simpson_Integral(
        const int mesh,
        const double* const func,
        const double dr,
        double &asum )
{
    /*     simpson's rule integration. On input:
    !      mesh = mhe number of grid points (should be odd)
    !      func(i)= function to be integrated
    !      rab(i) = r(i) * dr(i)/di * di
    !      For the logarithmic grid not including r=0 :
    !      r(i) = r_0*exp((i-1)*dx) ==> rab(i)=r(i)*dx
    !      For the logarithmic grid including r=0 :
    !      r(i) = a(exp((i-1)*dx)-1) ==> rab(i)=(r(i)+a)*dx
    !      Output in asum = \sum_i c_i f(i)*rab(i) = \int_0^\infty f(r) dr
    !      where c_i are alternativaly 2/3, 4/3 except c_1 = c_mesh = 1/3
    */
    //  simpson's rule integrator for function stored on the
    //  radial logarithmic mesh
    //  routine assumes that mesh is an odd number so run check

    if(mesh%2!=1){
        std::cerr << "The number of mesh must be odd in Simpson integral" << std::endl;
        std::exit(EXIT_FAILURE);
    }

    asum = 0.00;
    const size_t end = mesh-2;
    for(size_t i=1; i!=end; i+=2 )
    {
        const double f1 = func[i];
        asum += f1 + f1 + func[i+1];
    }
    const double f1 = func[mesh-2];
    asum += f1+f1;
    asum += asum;
    asum += func[0] + func[mesh-1];
    asum *= dr/3.0;
    return;
}// end subroutine simpson


void Simpson_Integral_0toall(
        const int mesh,
        const double * const func,
        const double * const rab,
        double * const asum )
{
    const double r2=1.00/2.00, r3=1.00/3.00;
    asum[0] = 0.00;
    double f3 = func [0] * rab [0];
    for( int i=1; i<mesh; i+=2)
    {
        const double f1 = f3;
        const double f2 = func[i] * rab[i] ;
        f3 = func[i+1] * rab[i+1] ;
        asum[i] = asum[i-1] + r2*( f1 + f2);
        if(i+1<mesh)
        {
                asum[i+1] = asum[i-1] + r3*( f1 + 4.00*f2 + f3 );
        }
    }
    return;
}

void Simpson_Integral_alltoinf(
        const int mesh,
        const double* const func,
        const double* const rab,
        double* const asum )
{
    Simpson_Integral_0toall( mesh, func, rab, asum );

    const double asum_all = asum[mesh-1];
    for (int i = 0;i < mesh; ++i)
    {
        asum[i] = asum_all - asum[i];
    }
    return;
}
