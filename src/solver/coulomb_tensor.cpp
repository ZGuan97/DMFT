#include "coulomb_tensor.h"
#include "Kanamori_parameterization.h"

#include "../debug.h"
#include "../constants.h"
#include "../global_variables.h"
#include "Slater_Condon_parameterization.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <cstdlib>

namespace DMFT
{
  interaction_tensor read_tensor(std::istream& input, int M, double energy_unit)
  {
    const int L = 2*M;
    interaction_tensor U(L, std::vector<std::vector<std::vector<double>>>(L,
             std::vector<std::vector<double>>(L, std::vector<double>(L, 0.0))));
    std::set<std::vector<int>> entries;
    std::string line;
    while(std::getline(input, line))
    {
      const std::size_t comment = line.find('#');
      if(comment != std::string::npos) line.erase(comment);
      std::istringstream row(line);
      row >> std::ws;
      if(row.eof()) continue;
      int i, j, k, l;
      double value;
      if(!(row >> i >> j >> k >> l >> value))
        throw std::runtime_error("Uijkl: expected i j k l value on each data line");
      std::string extra;
      if(row >> extra) throw std::runtime_error("Uijkl: unexpected extra column");
      if(i<0 || i>=L || j<0 || j>=L || k<0 || k>=L || l<0 || l>=L || !std::isfinite(value))
        throw std::runtime_error("Uijkl: invalid index or nonfinite value");
      if(!entries.insert({i,j,k,l}).second)
        throw std::runtime_error("Uijkl: duplicate tensor entry");
      U[i][j][k][l] = value/energy_unit;
    }
    if(entries.empty()) throw std::runtime_error("Uijkl: no tensor entries found");
    return U;
  }

  void coulomb_tensor::update_coulomb_tensor(
    const int type, DFT_output::atoms_info& atom)
  {
    try
    {
      if(type==1 || type==2)
      {
        Kanamori_para().evaluate_coulomb_tensor(atom, this->U_matrix, type==2);
        return;
      }
      this->U_matrix.resize(atom.inequ_atoms());
      for(int ineq=0; ineq<atom.inequ_atoms(); ineq++)
      {
        const int iatom = atom.ineq_iatom(ineq);
        const int M = atom.iatom_norb()[iatom];
        if(type==4)
        {
          const std::string file = "Uijkl_impurity" + std::to_string(ineq) + ".dat";
          std::ifstream input(file.c_str());
          if(!input) throw std::runtime_error("Cannot open " + file);
          this->U_matrix[ineq] = read_tensor(input, M, GLC::Hartree_to_eV);
        }
        else if(type==3)
        {
          const std::string file = "Slater_integrals_impurity" + std::to_string(ineq) + ".dat";
          std::ifstream input(file.c_str());
          const int l = atom.L(iatom);
          const auto F = input
            ? slater_condon::read_integrals(input,l,GLC::Hartree_to_eV)
            : slater_condon::from_U_J(l,atom.Uval(iatom),atom.Jval(iatom));
          GLV::ofs_running << "Slater-Condon impurity " << ineq
            << (input.is_open() ? " (explicit integrals)" : " (U,J with TRIQS default ratios)") << '\n';
          for(int k=0;k<=l;k++)
            GLV::ofs_running << "F" << 2*k << " = " << F[k]*GLC::Hartree_to_eV << " eV\n";
          this->U_matrix[ineq] = slater_condon::evaluate(l,F,atom.magnetic_numbers()[iatom]);
        }
        else throw std::runtime_error("Unsupported interaction type");
      }
    }
    catch(const std::exception& error)
    {
      std::cerr << "Coulomb tensor: " << error.what() << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }

  void coulomb_tensor::out_coulomb_tensor(
            const int type,
            const int char_step,
            const int DMFT_step,
            const int impurity_solver, 
            DFT_output::atoms_info& atom,
            DFT_output::KS_bands& band)
  {
    switch(type)
    {
      case 1:
        if(impurity_solver==1)
          Kanamori_para().out_ALPS_CTHYB(char_step, DMFT_step, atom, band);
        else if(impurity_solver==2)
          Kanamori_para().out_ALPS_CTHYB_SEGMENT(char_step, DMFT_step, atom, band);
        break;
      default:
        break;
    }
  }
  
}
