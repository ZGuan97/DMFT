#pragma once

#include "coulomb_tensor.h"

#include <complex>
#include <vector>

namespace DMFT
{
  namespace hubbard_i
  {
    struct result
    {
      std::vector<std::vector<std::complex<double>>> green;      // [spin orbital][Matsubara]
      std::vector<std::vector<std::complex<double>>> self_energy; // [spin orbital][Matsubara]
      std::vector<double> sector_weight;                         // [electron number]
      double occupation;
      double mu;                                                  // atomic chemical potential used
    };

    // target_occupation = 0 keeps mu; a positive value solves the atomic mu.
    result solve(const std::vector<double>& levels,
                 const interaction_tensor& U,
                 const double beta,
                 const double mu,
                 const std::vector<double>& omega,
                 const double target_occupation = 0.0);
  }
}
