#include "rutgers_atomic.h"

#include <algorithm>
#include <iomanip>
#include <ostream>
#include <stdexcept>

namespace DMFT
{
  namespace rutgers_atomic
  {
    void write_cix(std::ostream& out, const std::vector<double>& levels,
                   const interaction_tensor& U,
                   const std::vector<atomic_solver::block>& blocks,
                   double energy_unit)
    {
      const int L = levels.size(), M = L/2;
      int max_size = 1;
      for(const auto& b : blocks) max_size = std::max(max_size,int(b.states.size()));
      out << std::setprecision(15) << std::scientific;
      out << "# CIX file for ctqmc!\n# cluster_size, number of blocks, number of baths, maximum_matrix_size\n";
      out << "1 " << blocks.size() << ' ' << L << ' ' << max_size << '\n';
      out << "# baths, dimension, symmetry, global flip\n";
      for(int a=0; a<L; a++) out << a << " 1 " << a << ' ' << a%M << '\n';
      out << "# cluster energies for unique baths, eps[k]\n";
      for(double E : levels) out << E*energy_unit << ' ';
      out << "\n# block N K Sz size, creation targets, energies, auxiliary spin labels\n";
      for(int i=0; i<int(blocks.size()); i++)
      {
        const auto& b = blocks[i];
        out << i+1 << ' ' << b.N << " 0 " << b.Sz << ' ' << b.states.size();
        for(int target : b.target) out << ' ' << target+1;
        for(double E : b.energy) out << ' ' << E*energy_unit;
        for(int j=0; j<int(b.states.size()); j++) out << " 0";
        out << '\n';
      }
      out << "# Matrix elements: source, target, source size, target size; source-major order\n";
      for(int i=0; i<int(blocks.size()); i++)
        for(int a=0; a<L; a++)
        {
          const auto& b = blocks[i];
          if(b.target[a] < 0) out << i+1 << " 0 0 0\n";
          else
          {
            out << i+1 << ' ' << b.target[a]+1 << ' ' << b.states.size() << ' ' << blocks[b.target[a]].states.size();
            for(int row=0; row<b.creation[a].rows(); row++)
              for(int col=0; col<b.creation[a].cols(); col++)
                out << ' ' << b.creation[a](row,col);
            out << '\n';
          }
        }
      out << "HB2\n# UCoulomb: i j k l U_ijkl, H_int = 1/2 sum U_ijkl c_i^+ c_j^+ c_k c_l\n";
      for(int i=0; i<L; i++)
        for(int j=0; j<L; j++)
          for(int k=0; k<L; k++)
            for(int l=0; l<L; l++)
              if(U[i][j][k][l] != 0.0)
                out << i << ' ' << j << ' ' << k << ' ' << l << ' ' << U[i][j][k][l]*energy_unit << '\n';
      out << "# number of operators needed\n0\n";
      if(!out) throw std::runtime_error("Failed to write Rutgers CIX");
    }
  }
}
