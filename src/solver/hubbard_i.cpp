#include "hubbard_i.h"
#include "atomic_solver.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace DMFT
{
  namespace hubbard_i
  {
    result solve(const std::vector<double>& levels,
                 const interaction_tensor& U,
                 const double beta,
                 const double mu,
                 const std::vector<double>& omega)
    {
      const int L = levels.size();
      const int nomega = omega.size();
      result out;
      out.green.assign(L, std::vector<std::complex<double>>(nomega, 0.0));
      out.self_energy.assign(L, std::vector<std::complex<double>>(nomega, 0.0));
      out.sector_weight.assign(L+1, 0.0);
      out.occupation = 0.0;

      bool interacting = false;
      for(const auto& i : U)
        for(const auto& j : i)
          for(const auto& k : j)
            for(double value : k)
              if(value != 0.0) interacting = true;

      if(!interacting)
      {
        std::vector<double> fermi(L);
        for(int a=0; a<L; a++)
        {
          const double x = beta*(levels[a]-mu);
          const double e = std::exp(-std::abs(x));
          fermi[a] = x >= 0.0 ? e/(1.0+e) : 1.0/(1.0+e);
          out.occupation += fermi[a];
          for(int iw=0; iw<nomega; iw++)
          {
            const std::complex<double> z(0.0,omega[iw]);
            out.green[a][iw] = 1.0/(z+mu-levels[a]);
          }
        }
        out.sector_weight[0] = 1.0;
        for(int a=0; a<L; a++)
        {
          std::vector<double> next(L+1, 0.0);
          for(int N=0; N<=a; N++)
          {
            next[N] += out.sector_weight[N]*(1.0-fermi[a]);
            next[N+1] += out.sector_weight[N]*fermi[a];
          }
          out.sector_weight = next;
        }
        return out;
      }

      const auto blocks = atomic_solver::solve(levels,U);
      const int block_num = blocks.size();
      double Kmin = 0.0;
      bool first = true;
      for(const auto& b : blocks)
        for(int r=0; r<b.energy.size(); r++)
        {
          const double K = b.energy[r]-mu*b.N;
          if(first || K < Kmin)
          {
            Kmin = K;
            first = false;
          }
        }

      std::vector<std::vector<double>> probability(block_num);
      double Z = 0.0;
      for(int ib=0; ib<block_num; ib++)
      {
        const auto& b = blocks[ib];
        probability[ib].resize(b.energy.size());
        for(int r=0; r<b.energy.size(); r++)
        {
          const double K = b.energy[r]-mu*b.N;
          probability[ib][r] = std::exp(-beta*(K-Kmin));
          Z += probability[ib][r];
          out.sector_weight[b.N] += probability[ib][r];
        }
      }
      for(int ib=0; ib<block_num; ib++)
        for(double& value : probability[ib]) value /= Z;
      for(double& weight : out.sector_weight) weight /= Z;
      for(int N=0; N<=L; N++) out.occupation += N*out.sector_weight[N];

      for(int ib=0; ib<block_num; ib++)
      {
        const auto& source = blocks[ib];
        for(int a=0; a<L; a++)
        {
          const int target_index = source.target[a];
          if(target_index < 0) continue;
          const auto& target = blocks[target_index];
          for(int r=0; r<source.energy.size(); r++)
          {
            const double Kr = source.energy[r]-mu*source.N;
            for(int s=0; s<target.energy.size(); s++)
            {
              const double amplitude = source.creation[a](r,s);
              if(amplitude == 0.0) continue;
              const double Ks = target.energy[s]-mu*target.N;
              const double weight = (probability[ib][r]+probability[target_index][s])
                                    *amplitude*amplitude;
              for(int iw=0; iw<nomega; iw++)
              {
                const std::complex<double> z(0.0,omega[iw]);
                out.green[a][iw] += weight/(z+Kr-Ks);
              }
            }
          }
        }
      }

      for(int a=0; a<L; a++)
        for(int iw=0; iw<nomega; iw++)
        {
          const std::complex<double> z(0.0,omega[iw]);
          out.self_energy[a][iw] = z+mu-levels[a]-1.0/out.green[a][iw];
        }

      return out;
    }
  }
}
