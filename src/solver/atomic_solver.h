#pragma once

#include "coulomb_tensor.h"
#include "../matrix_types.h"

#include <vector>

namespace DMFT
{
  namespace atomic_solver
  {
    struct block
    {
      std::vector<int> states;
      Eigen::VectorXd energy;
      DFT_plus_DMFT::RealMatrix eigenvectors; // row-major: occupation state x eigenstate
      std::vector<int> target;          // creation operator targets, zero-based; -1 = absent
      std::vector<DFT_plus_DMFT::RealMatrix> creation; // source eigenstate x target eigenstate
      int N;
      double Sz;
    };

    std::vector<block> solve(const std::vector<double>& levels,
                             const interaction_tensor& U);
  }
}
