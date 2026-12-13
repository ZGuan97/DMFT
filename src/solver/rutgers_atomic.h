#pragma once

#include "atomic_solver.h"

#include <iosfwd>

namespace DMFT
{
  namespace rutgers_atomic
  {
    void write_cix(std::ostream& output, const std::vector<double>& levels,
                   const interaction_tensor& U,
                   const std::vector<atomic_solver::block>& blocks,
                   double energy_unit);
  }
}
