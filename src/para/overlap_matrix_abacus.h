#pragma once

#include "../matrix_types.h"

#include <vector>
#include <string>
#include <complex>

namespace DFT_output
{
    namespace abacus
    {
        class overlap_matrix
        {
            public:
            overlap_matrix(){;}
            overlap_matrix(const std::string dir);
            ~overlap_matrix(){;}

            public:
            void read(const std::string dir);
            void evaluate_ovlp_k(const int ik, const std::vector<int>& basis_indices);

            //Interface
            int basis_n() const {return this->nbasis;}
            DFT_plus_DMFT::Matrix& ovlp_mat(){return this->ovlp_matrix_k;}
            DFT_plus_DMFT::Matrix& local_ovlp(){return this->ovlp_localorb_k;}


            private:
            void get_last_number_in_line(std::string& line, int& val);

            private:
            std::vector<std::vector<double>> kvector;   //kvector[nkpoints][3]

            std::vector<std::vector<double>> R_vector;  //R_vector[ncells][3]
            int ncells;
            int nbasis;

            std::vector<std::vector<double>> ovlp_csr;   //ovlp_csr[ncells][N]
            std::vector<std::vector<int>> col_indices;   //col_indices[ncells][N]
            std::vector<std::vector<int>> row_indptr;    //row_indptr[ncells][nbasis+1]

            // nbasis x n_proj
            DFT_plus_DMFT::Matrix ovlp_matrix_k;

            // n_proj x n_proj
            DFT_plus_DMFT::Matrix ovlp_localorb_k;

            // nbasis x nbasis
            // DFT_plus_DMFT::Matrix ovlp_matrix_work;
        };
    }
}