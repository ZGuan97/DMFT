#include "overlap_matrix.h"
#include "../debug.h"
#include "../global_variables.h"

#include <iostream>
#include <cstdlib>
#include <stdexcept>

namespace DFT_output
{
    overlap_matrix::overlap_matrix(const int DFT_solver, const std::string dir)
    : flag_DFT_solver(DFT_solver)
    {
        switch(DFT_solver)
        {
            case 1: //aims
                this->ovlp_aims.read(dir);
                break;
            case 2: //ABACUS
                this->ovlp_abacus.read(dir);
                break;
            default:
                throw std::invalid_argument("unsupported DFT solver");
        }
    }


    void overlap_matrix::evaluate_ovlp_k(
            const int ik,
            const std::vector<int>& basis_indices)
    {
        switch(this->flag_DFT_solver)
        {
            case 1: //aims
                this->ovlp_aims.evaluate_ovlp_k(ik, basis_indices);
                break;
            case 2: //ABACUS
                this->ovlp_abacus.evaluate_ovlp_k(ik, basis_indices);
                break;
            default:
                throw std::invalid_argument("unsupported DFT solver");
        }

    }

    int overlap_matrix::basis_n() const
    {
        switch(this->flag_DFT_solver)
        {
            case 1:
                return this->ovlp_aims.nbasis();
            case 2:
                return this->ovlp_abacus.basis_n();
            default:
                throw std::invalid_argument("unsupported DFT solver");
        }
    }

    DFT_plus_DMFT::Matrix& overlap_matrix::overlap()
    {
        switch(this->flag_DFT_solver)
        {
            case 1: //aims
                return this->ovlp_aims.ovlp_mat();
                break;
            case 2: //ABACUS
                return this->ovlp_abacus.ovlp_mat();
                break;
            default:
                throw std::invalid_argument("unsupported DFT solver");
        }
    }

    DFT_plus_DMFT::Matrix& overlap_matrix::overlap_localorb()
    {
        switch(this->flag_DFT_solver)
        {
            case 1: //aims
                return this->ovlp_aims.local_ovlp();
                break;
            case 2: //ABACUS
                return this->ovlp_abacus.local_ovlp();
                break;
            default:
                throw std::invalid_argument("unsupported DFT solver");
        }
    }

    void overlap_matrix::out()
    {
        switch(this->flag_DFT_solver)
        {
            case 1: //aims
                this->ovlp_aims.out();
                break;
            case 2: //ABACUS

                break;
            default:
                throw std::invalid_argument("unsupported DFT solver");
        }
    }


}
