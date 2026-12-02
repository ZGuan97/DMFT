#include "projector.h"
#include "math_zone.h"
#include "../mpi_environment.h"
#include "../para/overlap_matrix.h"
#include "../para/basis_index_validation.h"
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
        Eigen::VectorXd window_overlap_eigenvalues(const Matrix& A)
        {
            const Matrix gram = A.adjoint() * A;
            Eigen::SelfAdjointEigenSolver<Matrix> solver;
            solver.compute(gram.selfadjointView<Eigen::Upper>(), Eigen::EigenvaluesOnly);
            if(solver.info() != Eigen::Success)
                throw std::runtime_error("window overlap eigensolver failed");

            const Eigen::VectorXd values = solver.eigenvalues();
            for(int i=0; i<values.size(); i++)
                if(!std::isfinite(values[i]))
                    throw std::runtime_error("non-finite window overlap eigenvalue");
            return values;
        }
    }

    void validate_projection_space(
        const ProjectionSpace& projection_space,
        const int n_corr,
        const int n_basis,
        const DFT_output::atoms_info& atom)
    {
        if(n_corr <= 0 ||
           projection_space.correlated_columns.size() != static_cast<std::size_t>(n_corr))
            throw std::invalid_argument("projection-space correlated-column count is inconsistent");

        DFT_output::validate_basis_indices(
            projection_space.basis_indices, n_basis, "projection-space");

        const int n_proj = static_cast<int>(projection_space.basis_indices.size());
        std::vector<bool> seen_correlated(n_proj, false);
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

    ProjectionSpace default_projection_space(const DFT_output::atoms_info& atom)
    {
        ProjectionSpace projection_space;
        const int n_corr = atom.norb();
        projection_space.basis_indices.resize(n_corr);
        projection_space.correlated_columns.resize(n_corr);
        for(int iorb=0; iorb<n_corr; iorb++)
        {
            projection_space.basis_indices[iorb] = atom.iorb2ibasis(iorb);
            projection_space.correlated_columns[iorb] = iorb;
        }
        return projection_space;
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
        const ProjectionSpace& projection_space)
    {
        debug::codestamp("projector::evaluate_projector");

        double time;
        double seconds;
        timer::timestamp(time);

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

        int active_k = -1;
        int active_spin = -1;
        try
        {
            // Prepare projection space.
            const std::vector<int>& wbands = space.Wbands();
            const std::vector<int>& norb_sub = atom.iatom_norb();
            const std::vector<std::vector<int>>& orb_index = atom.Im2iorb();
            const int natom = atom.total_atoms();
            const int nkpoints = band.nk();
            const int nspin = band.nspins();
            const double Efermi = band.Fermi_level();
            const auto& epsilon = space.eigen_val();
            const int n_corr = atom.norb();
            const int n_proj = static_cast<int>(projection_space.basis_indices.size());

            for(int is=0; is<nspin; is++)
                if(wbands[is] < n_proj)
                    throw std::runtime_error("KS window must contain at least n_proj states");

            DFT_output::overlap_matrix ovlp(DFT_solver, "dft/outputs_to_DMFT/overlap_matrix");
            this->n_basis = ovlp.basis_n();
            if(this->n_basis <= 0)
                throw std::runtime_error("invalid overlap basis dimension");
            validate_projection_space(projection_space, n_corr, this->n_basis, atom);

            std::vector<std::vector<int>> extract_columns(natom);
            for(int iatom=0; iatom<natom; iatom++)
            {
                const int m_tot = norb_sub[iatom];
                extract_columns[iatom].resize(m_tot);
                for(int m=0; m<m_tot; m++)
                    extract_columns[iatom][m] =
                        projection_space.correlated_columns[orb_index[iatom][m]];
            }

            // Distribute k points.
            std::vector<int> k_map;
            for(int ik=0; ik<nkpoints; ik++)
                if(ik%ntasks == myid) k_map.push_back(ik);

            const std::complex<double> zero(0.0,0.0);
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

            wave_function wfc;
            std::vector<Matrix> eigenvec;
            std::ofstream window_report("window_overlap_rank" + std::to_string(myid) + ".dat");
            if(!window_report)
                throw std::runtime_error("cannot open window overlap diagnostics");
            window_report << "# k spin threshold eigenvalues(A^dagger A), ascending; before normalization and CWF weights\n"
                          << std::setprecision(17);
            struct { double weight; int point; } local_min = {std::numeric_limits<double>::infinity(), -1}, global_min;
            int rejected_local = 0;

            if(myid == 0)
                GLV::ofs_running << (use_energy_weight
                    ? "\n=============Projector(CWF)============"
                    : "\n=============Projector(default)============") << std::endl;

            for(std::size_t ik=0; ik<k_map.size(); ik++)
            {
                active_k = k_map[ik];
                active_spin = -1;

                // Read overlap and KS eigenvectors.
                ovlp.evaluate_ovlp_k(active_k, projection_space.basis_indices);
                wfc.read_corr_subset("dft/outputs_to_DMFT/KS_eigenvector/", active_k, space, eigenvec);
                if(wfc.basis_n() != this->n_basis)
                    throw std::runtime_error("KS-eigenvector basis dimension differs from overlap matrix");

                const Matrix& S_columns = ovlp.overlap();
                const Matrix& S_loc = ovlp.overlap_localorb();
                const Matrix L = hermitian_inverse_sqrt(S_loc);

                for(int is=0; is<nspin; is++)
                {
                    active_spin = is;
                    const Matrix& C = eigenvec[is];
                    const Eigen::Map<const Eigen::VectorXd> energies(
                        epsilon[is][active_k].data(), wbands[is]);
                    if(!energies.allFinite())
                        throw std::runtime_error("non-finite KS energy");

                    // Construct projector.
                    Matrix A = C.adjoint() * S_columns * L;
                    const Eigen::VectorXd spectrum = window_overlap_eigenvalues(A);
                    window_report << active_k << " " << is << " " << projection_min_weight;
                    for(double value : spectrum)
                        window_report << " " << value;
                    window_report << "\n";
                    if(spectrum[0] < local_min.weight)
                    {
                        local_min.weight = spectrum[0];
                        local_min.point = active_k*nspin + is;
                    }
                    if(spectrum[0] < projection_min_weight)
                    {
                        rejected_local++;
                        continue;
                    }

                    if(use_energy_weight)
                    {
                        const Eigen::VectorXd weights = compute_cwf_weights(
                            epsilon[is][active_k], Efermi, CWF_ep0, CWF_ep1, CWF_T);
                        if(!(weights.maxCoeff() > 0.0))
                            throw std::runtime_error("CWF window contains no usable KS states");
                        A = weights.asDiagonal() * A;
                    }

                    const Matrix P_full = use_energy_weight
                        ? polar_orthogonalize(A)
                        : lowdin_orthogonalize(A);

                    for(int iatom=0; iatom<natom; iatom++)
                    {
                        // Extract correlated orbitals.
                        Matrix& P = this->projector_mat[ik][iatom][is];
                        const int m_tot = norb_sub[iatom];
                        for(int m=0; m<m_tot; m++)
                            P.col(m) = P_full.col(extract_columns[iatom][m]);

                        // Calculate local energies.
                        const Matrix H_loc = P.adjoint() * (energies.asDiagonal() * P);
                        for(int m=0; m<m_tot; m++)
                        {
                            if(!std::isfinite(H_loc(m,m).real()) || !std::isfinite(H_loc(m,m).imag()))
                                throw std::runtime_error("non-finite local energy");
                            this->TB_Hk[ik][iatom][is][m] = H_loc(m,m);
                        }
                    }
                }
            }

            // MPI reduction.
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

            timer::get_time(time, seconds);
            GLV::ofs_running << "Time consuming for contruction of the projector: "
                             << (int)seconds << "s" << std::endl;
        }
        catch(const std::exception& error)
        {
            projector_abort(error.what(), active_k, active_spin, 0);
        }

        return;
    }

}