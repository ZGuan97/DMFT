#include "projector.h"
#include "math_zone.h"
#include "../mpi_environment.h"
#include "../para/overlap_matrix.h"
#include "../para/KS_eigenvectors.h"
#include "../matrix_types.h"
#include <Eigen/Dense>
#include "../constants.h"
#include "../global_variables.h"
#include "../timer.h"
#include "../debug.h"

#include <mpi.h>

#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace DFT_plus_DMFT
{
  namespace
  {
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

    void validate_projection_space(
        const ProjectionSpace& projection_space,
        const int n_corr,
        const int n_basis,
        const DFT_output::atoms_info& atom)
    {
      if(n_corr <= 0 || n_basis <= 0 || projection_space.basis_indices.empty())
        throw std::invalid_argument("invalid projection-space dimensions");
      if(projection_space.correlated_columns.size() !=
         static_cast<std::size_t>(n_corr))
        throw std::invalid_argument("projection-space correlated-column count is inconsistent");

      const int n_proj = static_cast<int>(projection_space.basis_indices.size());
      std::vector<bool> seen_basis(n_basis, false);
      std::vector<bool> seen_correlated(n_proj, false);
      for(const int ibasis : projection_space.basis_indices)
      {
        if(ibasis < 0 || ibasis >= n_basis)
          throw std::invalid_argument("projection-space basis index is out of range");
        if(seen_basis[ibasis])
          throw std::invalid_argument("projection-space basis indices contain duplicates");
        seen_basis[ibasis] = true;
      }
      for(const int column : projection_space.correlated_columns)
      {
        if(column < 0 || column >= n_proj)
          throw std::invalid_argument("projection-space correlated column is out of range");
        if(seen_correlated[column])
          throw std::invalid_argument("projection-space correlated columns contain duplicates");
        seen_correlated[column] = true;
      }
      for(int iorb=0; iorb<n_corr; iorb++)
        if(projection_space.basis_indices[projection_space.correlated_columns[iorb]] !=
           atom.iorb2ibasis(iorb))
          throw std::invalid_argument("correlated column does not match atoms_info");
    }
  }

  void projector::evaluate_projector(
        const bool use_energy_weight,
        const int DFT_solver,
        DFT_output::KS_bands& band,
        DFT_plus_DMFT::Hilbert_space& space,
        DFT_output::atoms_info& atom,
        const double CWF_ep0,
        const double CWF_ep1,
        const double CWF_T,
        const double projection_min_weight )
  {
    ProjectionSpace projection_space;
    const int n_corr = atom.norb();
    if(n_corr > 0)
    {
      projection_space.basis_indices.reserve(n_corr);
      projection_space.correlated_columns.reserve(n_corr);
      for(int iorb=0; iorb<n_corr; iorb++)
      {
        projection_space.basis_indices.push_back(atom.iorb2ibasis(iorb));
        projection_space.correlated_columns.push_back(iorb);
      }
    }
    evaluate_projector(
        use_energy_weight, DFT_solver, band, space, atom,
        CWF_ep0, CWF_ep1, CWF_T, projection_min_weight, projection_space);
  }

  void projector::evaluate_projector(
        const bool use_energy_weight,
        const int DFT_solver,
        DFT_output::KS_bands& band,
        DFT_plus_DMFT::Hilbert_space& space,
        DFT_output::atoms_info& atom,
        const double CWF_ep0,
        const double CWF_ep1,
        const double CWF_T,
        const double projection_min_weight,
        const ProjectionSpace& projection_space )
  {
    debug::codestamp("projector::evaluate_projector");

    double time;
    double seconds;
    timer::timestamp(time);

    const std::vector<int>& wbands = space.Wbands();
    const std::vector<int>& norb_sub = atom.iatom_norb();
    const std::vector<std::vector<int>>& orb_index = atom.Im2iorb();
    const int natom = atom.total_atoms();
    const int nkpoints = band.nk();
    const int nspin = band.nspins();
    const int nbands = band.nband();
    const double Efermi = band.Fermi_level();
    const auto& epsilon = space.eigen_val();
    const int n_corr = atom.norb();
    const int n_proj = static_cast<int>(projection_space.basis_indices.size());
    const std::complex<double> zero(0.0,0.0), one(1.0,0.0);
    const int myid = mpi_rank();
    const int ntasks = mpi_ntasks();

    const auto projector_abort =
        [myid](const std::string& message,
               const int global_k,
               const int ispin,
               const int info)
    {
      std::cerr << "[projector fatal]"
                << " rank=" << myid
                << " global_k=" << global_k
                << " spin=" << ispin
                << " solver_info=" << info
                << " : " << message << std::endl;
      MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
      std::abort();
    };

    if(ntasks <= 0 || nspin <= 0 || n_corr <= 0 || n_proj <= 0 || natom <= 0 ||
       nkpoints <= 0 || nbands <= 0 ||
       wbands.size() != static_cast<std::size_t>(nspin))
      projector_abort("invalid global projector dimensions", -1, -1, 0);

    if(norb_sub.size() != static_cast<std::size_t>(natom) ||
       orb_index.size() != static_cast<std::size_t>(natom) ||
       epsilon.size() != static_cast<std::size_t>(nspin))
      projector_abort("invalid projector container dimensions", -1, -1, 0);

    int n_corr_count = 0;
    for(int iatom=0; iatom<natom; iatom++)
    {
      const int m_tot = norb_sub[iatom];
      if(m_tot <= 0 ||
         orb_index[iatom].size() != static_cast<std::size_t>(m_tot))
        projector_abort("invalid correlated-atom dimensions", -1, -1, 0);

      n_corr_count += m_tot;
      for(int m=0; m<m_tot; m++)
        if(orb_index[iatom][m] < 0 || orb_index[iatom][m] >= n_corr)
          projector_abort("correlated-orbital index is out of range", -1, -1, 0);
    }

    if(n_corr_count != n_corr)
      projector_abort("inconsistent correlated-orbital count", -1, -1, 0);

    for(int is=0; is<nspin; is++)
    {
      if(wbands[is] <= 0 || wbands[is] > nbands)
        projector_abort("invalid correlated KS-band count", -1, is, 0);
      if(wbands[is] < n_proj)
        projector_abort("KS window must contain at least n_proj states", -1, is, 0);
      if(epsilon[is].size() != static_cast<std::size_t>(nkpoints))
        projector_abort("invalid KS-energy k-point dimension", -1, is, 0);
      for(int ik=0; ik<nkpoints; ik++)
        if(epsilon[is][ik].size() != static_cast<std::size_t>(wbands[is]))
          projector_abort("invalid KS-energy band dimension", ik, is, 0);
    }

    if(use_energy_weight &&
       (!std::isfinite(CWF_ep0) || !std::isfinite(CWF_ep1) ||
        !std::isfinite(CWF_T) || !(CWF_ep0 < CWF_ep1) || !(CWF_T > 0.0)))
      projector_abort("invalid CWF parameters", -1, -1, 0);

    if(!std::isfinite(projection_min_weight) ||
       !(projection_min_weight > 0.0 && projection_min_weight <= 1.0))
      projector_abort("invalid projection_min_weight", -1, -1, 0);

    std::vector<int> k_map;
    for(int ik=0; ik<nkpoints; ik++)
      if(ik%ntasks == myid) k_map.push_back(ik);

    this->projector_mat.resize(k_map.size());
    this->TB_Hk.resize(k_map.size());
    for(std::size_t ik=0; ik<k_map.size(); ik++)
    {
      this->projector_mat[ik].resize(natom);
      this->TB_Hk[ik].resize(natom);
      for(int iatom=0; iatom<natom; iatom++)
      {
        const int m_tot = norb_sub[iatom];
        this->projector_mat[ik][iatom].resize(nspin);
        this->TB_Hk[ik][iatom].resize(nspin);
        for(int is=0; is<nspin; is++)
        {
          this->projector_mat[ik][iatom][is] = Matrix::Zero(wbands[is], m_tot);
          this->TB_Hk[ik][iatom][is].assign(m_tot, zero);
        }
      }
    }

    DFT_output::overlap_matrix ovlp(DFT_solver, "dft/outputs_to_DMFT/overlap_matrix");
    try
    {
      validate_projection_space(projection_space, n_corr, ovlp.basis_n(), atom);
    }
    catch(const std::exception& error)
    {
      projector_abort(error.what(), -1, -1, 0);
    }
    wave_function wfc;
    std::vector<Matrix> eigenvec;

    std::ofstream window_report("window_overlap_rank" + std::to_string(myid) + ".dat");
    if(!window_report)
      projector_abort("cannot open window overlap diagnostics", -1, -1, 0);
    window_report << "# k spin threshold eigenvalues(A^dagger A), ascending; before normalization and CWF weights\n"
                  << std::setprecision(17);
    struct { double weight; int point; } local_min = {std::numeric_limits<double>::infinity(), -1}, global_min;
    int rejected_local = 0;

    const auto evaluate_projector_k =
        [&](const int ik,
            const int i_k_point,
            const Matrix& overlap_columns,
            const Matrix& local_overlap,
            const std::vector<Matrix>& k_eigenvec)
    {
      const auto fail =
          [](const int ispin, const std::string& message)
          {
            throw std::runtime_error("spin=" + std::to_string(ispin) +
                                     ": " + message);
          };

      const auto check_window_overlap = [&](const Matrix& A, const int is)
      {
        const Matrix gram = A.adjoint() * A;
        Eigen::SelfAdjointEigenSolver<Matrix> solver;
        solver.compute(gram.selfadjointView<Eigen::Upper>(), Eigen::EigenvaluesOnly);
        if(solver.info() != Eigen::Success)
          fail(is, "window overlap eigensolver failed");
        const auto& eigen_val = solver.eigenvalues();
        window_report << i_k_point << " " << is << " " << projection_min_weight;
        for(double value : eigen_val)
        {
          if(!std::isfinite(value))
            fail(is, "non-finite window overlap eigenvalue");
          window_report << " " << value;
        }
        window_report << "\n";
        if(eigen_val[0] < local_min.weight)
        {
          local_min.weight = eigen_val[0];
          local_min.point = i_k_point*nspin + is;
        }
        if(eigen_val[0] < projection_min_weight)
        {
          rejected_local++;
          return false;
        }
        return true;
      };

      Matrix Lowdin;
      try
      {
        Lowdin = hermitian_inverse_sqrt(local_overlap);
      }
      catch(const std::exception& error)
      {
        fail(-1, error.what());
      }

      for(int is=0; is<nspin; is++)
      {
        if(k_eigenvec[is].rows() != this->n_basis ||
           k_eigenvec[is].cols() != wbands[is])
          fail(is, "invalid KS-eigenvector dimensions");

        const Matrix& C = k_eigenvec[is];
        const Matrix B = C.adjoint() * overlap_columns;
        Matrix A = B * Lowdin;

        if(!check_window_overlap(A, is)) continue;

        Matrix P_full;
        if(!use_energy_weight)
        {
          try
          {
            P_full = lowdin_orthogonalize(A);
          }
          catch(const std::exception& error)
          {
            fail(is, error.what());
          }
        }
        else
        {
          Eigen::VectorXd weights;
          try
          {
            weights = compute_cwf_weights(
                epsilon[is][i_k_point], Efermi, CWF_ep0, CWF_ep1, CWF_T);
          }
          catch(const std::exception& error)
          {
            fail(is, error.what());
          }

          if(!(weights.maxCoeff() > 0.0))
            fail(is, "CWF window contains no usable KS states");

          A = weights.asDiagonal() * A;
          Eigen::JacobiSVD<Matrix> svd(A, Eigen::ComputeThinU | Eigen::ComputeThinV);
          if(svd.info() != Eigen::Success)
            fail(is, "CWF SVD did not converge");
          const auto& singular_values = svd.singularValues();

          for(int i=0; i<A.cols(); i++)
            if(!std::isfinite(singular_values[i]))
              fail(is, "non-finite CWF singular value");

          const double s_max = singular_values[0];
          const double s_min = singular_values[static_cast<std::size_t>(A.cols() - 1)];
          const double rank_tolerance =
              std::numeric_limits<double>::epsilon()*
              static_cast<double>(std::max(A.rows(), A.cols()))*s_max;

          if(!(s_max > 0.0) || s_min <= rank_tolerance)
          {
            std::cerr << "[CWF singular spectrum]"
                      << " global_k=" << i_k_point
                      << " spin=" << is
                      << std::setprecision(17)
                      << " s_max=" << s_max
                      << " s_min=" << s_min
                      << " rank_tolerance=" << rank_tolerance << std::endl;
            fail(is, "rank-deficient weighted projector");
          }

          const double rcond = s_min/s_max;
          if(!std::isfinite(rcond) || rcond < 1.0e-10)
          {
            std::cerr << "[CWF ill-conditioned spectrum]"
                      << " global_k=" << i_k_point
                      << " spin=" << is
                      << std::setprecision(17)
                      << " s_max=" << s_max
                      << " s_min=" << s_min
                      << " rcond=" << rcond << std::endl;
            fail(is, "ill-conditioned weighted projector");
          }

          P_full = svd.matrixU() * svd.matrixV().adjoint();
        }

        const Matrix projector_gram = P_full.adjoint() * P_full;
        double orthogonality_error = 0.0;
        for(int iorb1=0; iorb1<P_full.cols(); iorb1++)
          for(int iorb2=0; iorb2<P_full.cols(); iorb2++)
          {
            const std::complex<double> target =
                iorb1 == iorb2 ? one : zero;
            const double residual =
                std::abs(projector_gram(iorb1,iorb2) - target);
            if(!std::isfinite(residual))
              fail(is, "non-finite projector orthogonality residual");
            orthogonality_error = std::max(orthogonality_error, residual);
          }

        if(orthogonality_error > 1.0e-10)
          fail(is, "projector is not column-orthonormal");

        for(int iatom=0; iatom<natom; iatom++)
        {
          const int m_tot = norb_sub[iatom];
          Matrix& P = this->projector_mat[ik][iatom][is];
          for(int m=0; m<m_tot; m++)
          {
            const int corr_index = orb_index[iatom][m];
            const int proj_index = projection_space.correlated_columns[corr_index];
            P.col(m) = P_full.col(proj_index);
          }

          const Eigen::Map<const Eigen::VectorXd> energies(
              epsilon[is][i_k_point].data(), wbands[is]);
          const Matrix weighted_P = energies.asDiagonal() * P;
          const Matrix H_loc = P.adjoint() * weighted_P;
          for(int m=0; m<m_tot; m++)
            this->TB_Hk[ik][iatom][is][m] = H_loc(m,m);

          double hermiticity_error = 0.0;
          for(int m1=0; m1<m_tot; m1++)
            for(int m2=0; m2<m_tot; m2++)
            {
              const double residual = std::abs(
                  H_loc(m1,m2) - std::conj(H_loc(m2,m1)));
              if(!std::isfinite(residual))
                fail(is, "non-finite local-Hamiltonian residual");
              hermiticity_error = std::max(hermiticity_error, residual);
            }

          if(hermiticity_error > 1.0e-10)
            fail(is, "local Hamiltonian is not Hermitian");
        }
      }
    };

    const auto finish_window_overlap = [&]()
    {
      window_report.close();
      int rejected = 0;
      MPI_Allreduce(&local_min, &global_min, 1, MPI_DOUBLE_INT, MPI_MINLOC, MPI_COMM_WORLD);
      MPI_Allreduce(&rejected_local, &rejected, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      if(myid == 0)
      {
        GLV::ofs_running << "Window overlap: minimum weight = " << std::setprecision(12)
                         << global_min.weight << ", k = " << global_min.point/nspin
                         << ", spin = " << global_min.point%nspin
                         << ", threshold = " << projection_min_weight
                         << ", rejected k/spin points = " << rejected << std::endl;
      }
      if(rejected)
      {
        std::ostringstream message;
        message << "KS window does not cover the correlated subspace: minimum weight "
                << global_min.weight << " < " << projection_min_weight
                << "; enlarge projection_window";
        projector_abort(message.str(), global_min.point/nspin, global_min.point%nspin, 0);
      }
    };

    if(myid == 0)
      GLV::ofs_running << (use_energy_weight
          ? "\n=============Projector(CWF)============"
          : "\n=============Projector(default)============") << std::endl;

    for(int ik=0; ik<k_map.size(); ik++)
    {
      const int i_k_point = k_map[ik];

      try
      {
        ovlp.evaluate_ovlp_k(i_k_point, projection_space.basis_indices);
      }
      catch(const std::exception& error)
      {
        projector_abort(error.what(), i_k_point, -1, 0);
      }
      wfc.read_corr_subset("dft/outputs_to_DMFT/KS_eigenvector/", i_k_point, space, eigenvec);

      this->n_basis = wfc.basis_n();

      const Matrix& overlap_columns = ovlp.overlap();
      const Matrix& local_overlap = ovlp.overlap_localorb();

      if(this->n_basis <= 0 ||
         eigenvec.size() != static_cast<std::size_t>(nspin) ||
         overlap_columns.rows() != this->n_basis || overlap_columns.cols() != n_proj ||
         local_overlap.rows() != n_proj || local_overlap.cols() != n_proj)
        projector_abort("invalid projector matrix dimensions", i_k_point, -1, 0);

      try
      {
        evaluate_projector_k(
            ik, i_k_point, overlap_columns, local_overlap, eigenvec);
      }
      catch(const std::exception& error)
      {
        projector_abort(error.what(), i_k_point, -1, 0);
      }
    }

    finish_window_overlap();

    MPI_Bcast(&this->n_basis, 1, MPI_INT, 0, MPI_COMM_WORLD);

    timer::get_time(time, seconds);
    GLV::ofs_running << "Time consuming for contruction of the projector: "
                << (int)seconds << "s" << std::endl;

    return;
  }

}
