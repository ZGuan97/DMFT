#pragma once

#include "../para/correlated_atoms.h"
#include "Hilbert_space.h"
#include "../matrix_types.h"

#include <complex>
#include <vector>


//TEST
#include "../para/KS_bands.h"
namespace DFT_plus_DMFT
{
  struct ProjectionSpace
  {
    std::vector<int> basis_indices;
    std::vector<int> correlated_columns;
  };

  void validate_projection_space(
      const ProjectionSpace& projection_space,
      const int n_corr,
      const int n_basis,
      const DFT_output::atoms_info& atom);

  class projector
  {
    public:
    projector(): n_basis(0) {};
    ~projector(){};

    void evaluate_projector(
        const bool use_energy_weight,
        const int DFT_solver,
        DFT_output::KS_bands& band,
        DFT_plus_DMFT::Hilbert_space& space,
        DFT_output::atoms_info& atom,
        const double CWF_ep0,
        const double CWF_ep1,
        const double CWF_T,
        const double projection_min_weight = 0.9);

    void evaluate_projector(
        const bool use_energy_weight,
        const int DFT_solver,
        DFT_output::KS_bands& band,
        DFT_plus_DMFT::Hilbert_space& space,
        DFT_output::atoms_info& atom,
        const double CWF_ep0,
        const double CWF_ep1,
        const double CWF_T,
        const double projection_min_weight,
        const ProjectionSpace& projection_space);


    //===========================
    //   interface
    //===========================
    const std::vector<std::vector<Matrix>>&
          proj_access(const int ik) const {return projector_mat[ik];}
    
    std::vector<std::vector<std::vector<std::vector<std::complex<double>>>>>&
          Hloc(){return TB_Hk;}

    const int& nbasis(){return n_basis;} 
    
    private:
    int n_basis;

    // projector_mat[ik][iatom][is]: n_bands x n_corr_atom
    std::vector<std::vector<std::vector<Matrix>>> projector_mat;

    // TB_Hk[ik][iatom][is][m]: n_corr_atom local energies
    std::vector<std::vector<std::vector<std::vector<std::complex<double>>>>> TB_Hk;
    
  };
}
