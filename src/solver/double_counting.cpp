#include "double_counting.h"
#include "../mpi_environment.h"
#include "../debug.h"
#include "../constants.h"
#include "../global_variables.h"
#include "Slater_Condon_parameterization.h"

#include <algorithm>
#include <iomanip>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <utility>
#include <vector>

namespace
{
  // For Slater-Condon interactions, U denotes F0, so the legacy conversion
  // from Kanamori U to Uavg does not apply. Use F0 and the shell-averaged J
  // in the DC formula; when explicit Slater integrals are supplied, derive
  // both values from them to keep DC consistent with the impurity interaction.
  // The returned vector contains {U_dc, J_dc} in Hartree.
  std::vector<double> slater_dc_parameters(int ineq, DFT_output::atoms_info& atom)
  {
    const int iatom = atom.ineq_iatom(ineq);
    const double U = atom.Uval(iatom), J = atom.Jval(iatom);
    // Slater U is F0; explicit integrals also determine the shell-averaged J.
    std::ifstream input("Slater_integrals_impurity" + std::to_string(ineq) + ".dat");
    if(!input) return {U,J};
    const int l = atom.L(iatom);
    const auto F = DMFT::slater_condon::read_integrals(input,l,GLC::Hartree_to_eV);
    double average_J;
    if(l == 1) average_J = F[1]/5.0;
    else if(l == 2) average_J = (F[1]+F[2])/14.0;
    else average_J = (286.0*F[1]+195.0*F[2]+250.0*F[3])/6435.0;
    return {F[0],average_J};
  }
}

namespace DMFT
{
  void double_counting::cal_double_counting(
      const int type, const bool SOC, const int nspin, 
      DFT_output::atoms_info& atom,
      DMFT::input_info& in,
      const bool hybrid_func,
      const double hyb_xc_coeff,
      const int hyf_dc_mode,
      const std::vector<std::vector<double>>& fll_occupations)
  {
    debug::codestamp("double_counting::cal_double_counting");

    const std::vector<int>& norb_sub = atom.iatom_norb();
    const std::complex<double> zero(0.0,0.0);

    std::vector<std::vector<std::vector<double>>> local_occ = atom.occ_num_m();

    if(type==1)
    {
      GLV::ofs_running << "\n=============Double counting(FLL)============" << std::endl;

      if(this->V_dc.empty()) this->V_dc.resize(atom.inequ_atoms());

      const auto occupation = [&](const int ineq, const int is) {
        return fll_occupations.empty()
            ? atom.occ_num(atom.ineq_iatom(ineq),is)
            : fll_occupations[ineq][is];
      };

      for(int ineq=0; ineq<atom.inequ_atoms(); ineq++)
      {
        const int iatom=atom.ineq_iatom(ineq);
        const int m_tot=norb_sub[iatom];

        int nspin_tmp=nspin;
        if(SOC) nspin_tmp=4;

        double Uavg, Javg;
        if(in.get().flag_interaction_type == 1 ||
           in.get().flag_interaction_type == 2 ||
           in.get().flag_interaction_type == 4)
        {
          // K. Held. Adv. Phys., 56(2007):829--926
          Uavg = atom.Uval(iatom) - 5.0*(m_tot-1.0)*atom.Jval(iatom)/(2.0*m_tot-1.0);
          Javg = 0.0;
        }
        else if(in.get().flag_interaction_type == 3)
        {
          const auto parameters = slater_dc_parameters(ineq,atom);
          Uavg = parameters[0];
          Javg = parameters[1];
        }
        else
        {
          std::cerr << "Unsupported interaction type for FLL double counting" << std::endl;
          std::exit(EXIT_FAILURE);
        }

        if(this->V_dc[ineq].empty()) this->V_dc[ineq].resize(nspin_tmp);

        const double N = occupation(ineq,0) + occupation(ineq,1);
        for(int is=0; is<nspin_tmp; is++)
        {
          if(this->V_dc[ineq][is].empty())
            this->V_dc[ineq][is].resize(m_tot*m_tot, zero);
          std::fill(this->V_dc[ineq][is].begin(), this->V_dc[ineq][is].end(), zero);

          const double Vdc_FLL = Uavg * (N - 0.5)
              - Javg * (occupation(ineq,is) - 0.5);

          if(hybrid_func){
            if(hyf_dc_mode==1){
              // Vdc_FLL + alpha * (U-J) * (0.5 - n_m_sigma).
              // When alpha=1, this becomes:
              //   U*(Nf-0.5) - J*(Nf_sigma-0.5) + (U-J)*(0.5-n_m_sigma)
              // = U*(Nf-n_m_sigma) - J*(Nf_sigma-n_m_sigma),
              // which is exactly the original Jacob 2008 form.
              for(int m=0; m<m_tot; m++){
                const double DC_HF = (Uavg-Javg) * (0.5 - local_occ[iatom][is][m]);

                this->V_dc.at(ineq).at(is).at(m*m_tot+m) =
                  std::complex<double>(Vdc_FLL + hyb_xc_coeff*DC_HF, 0.0);
              }
            }
            else if(hyf_dc_mode==2){
              // Keep the Jacob-like alpha-scaled local term as the base part,
              // then add shell-resolved diagonal offsets for d and p shells to tune p-d alignment.
              const int angular_L = atom.L(iatom);
              const double shift_d_ev = in.get().hyf_dc_shift_d;
              const double shift_p_ev = in.get().hyf_dc_shift_p;
              double shell_shift_ev = 0.0;

              if(angular_L==2) shell_shift_ev = shift_d_ev;
              else if(angular_L==1) shell_shift_ev = shift_p_ev;

              const double shell_shift = shell_shift_ev / GLC::Hartree_to_eV;

              GLV::ofs_running << "  jacob_dp shell shift (impurity " << ineq
                               << ", spin " << is << ", l=" << angular_L << ") = "
                               << std::fixed << std::setprecision(6)
                               << shell_shift_ev << " eV" << std::endl;

              for(int m=0; m<m_tot; m++){
                const double DC_HF = (Uavg-Javg) * (0.5 - local_occ[iatom][is][m]);

                this->V_dc.at(ineq).at(is).at(m*m_tot+m) =
                  std::complex<double>(Vdc_FLL + hyb_xc_coeff*DC_HF + shell_shift, 0.0);
              }
            }
            else{
              std::cerr << "Unsupported hyf_dc_mode" << std::endl;
              std::exit(EXIT_FAILURE);
            }
          }
          else{
            for(int m=0; m<m_tot; m++)
              this->V_dc[ineq][is][m*m_tot+m] = std::complex<double>(Vdc_FLL, 0.0);
          }

          GLV::ofs_running << "===========impurity:" << ineq << " spin:" << is << "========\n";

          for(int m=0; m<m_tot; m++)
            GLV::ofs_running << std::setw(12) << std::fixed << std::setprecision(6) <<
              GLC::Hartree_to_eV*this->V_dc[ineq][is][m*m_tot+m].real();

          GLV::ofs_running << std::endl;
          if(in.get().flag_interaction_type == 3)
            GLV::ofs_running << "DC parameters: U_DC=" << Uavg*GLC::Hartree_to_eV
              << " eV J_DC=" << Javg*GLC::Hartree_to_eV << " eV N_DC="
              << N << " N_DC_spin=" << occupation(ineq,is) << '\n';
        }
      }
    }
    else if(type==2)
    {
      GLV::ofs_running << "\n=============Double counting(nominal)============" << std::endl;

      if(this->V_dc.empty()) this->V_dc.resize(atom.inequ_atoms());

      const double nominal_nf = in.get().nf;

      for(int ineq=0; ineq<atom.inequ_atoms(); ineq++)
      {
        const int iatom=atom.ineq_iatom(ineq);
        const int m_tot=norb_sub[iatom];

        int nspin_tmp=nspin;
        if(SOC) nspin_tmp=4;

        const double Norb = 2*m_tot;
        double Uavg = ( atom.Uval(iatom) + (atom.Uval(iatom)-2.0*atom.Jval(iatom))
                              *(Norb-2) )/(Norb-1.0);
        double Javg = atom.Jval(iatom);
        if(in.get().flag_interaction_type == 3)
        {
          const auto parameters = slater_dc_parameters(ineq,atom);
          Uavg = parameters[0];
          Javg = parameters[1];
        }

        if(this->V_dc[ineq].empty()) this->V_dc[ineq].resize(nspin_tmp);

        // Nominal DC: use the input nominal occupation nf instead of the self-consistent one.
        // For hybrid_func && hyf_dc_mode==1, add the same Jacob-style orbital-dependent
        // HYF correction used in the FLL branch on top of the nominal average term.
        const double nominal_nf_sigma = nominal_nf / 2.0;
        const double Vdc_nominal =
          Uavg*(nominal_nf - 0.5) - Javg*(nominal_nf_sigma - 0.5);

        for(int is=0; is<nspin_tmp; is++)
        {
          if(this->V_dc[ineq][is].empty())
            this->V_dc[ineq][is].resize(m_tot*m_tot, zero);

          for(int m_index=0; m_index<m_tot*m_tot; m_index++)
            this->V_dc[ineq][is][m_index] = zero;

          if(hybrid_func && hyf_dc_mode==1){
            // Nominal + Jacob-style HYF correction:
            // keep the nominal average term from nf, then add the same
            // orbital-dependent Jacob contribution used in the HYF/FLL branch.
            // When hyf_xc_alpha = 1, this reduces to
            // U * (nf - n_m,sigma) - J * (nf_sigma - n_m,sigma).
            for(int m=0; m<m_tot; m++){
              const double DC_HF = (Uavg-Javg) * (0.5 - local_occ[iatom][is][m]);
              this->V_dc[ineq][is][m*m_tot+m] =
                std::complex<double>(Vdc_nominal + hyb_xc_coeff*DC_HF, 0.0);
            }
          }
          else{
            for(int m=0; m<m_tot; m++)
              this->V_dc[ineq][is][m*m_tot+m] = std::complex<double>(Vdc_nominal, 0.0);
          }

          GLV::ofs_running << "===========impurity:" << ineq << " spin:" << is << "========\n";
          for(int m=0; m<m_tot; m++)
            GLV::ofs_running << std::setw(12) << std::fixed << std::setprecision(6)
                             << GLC::Hartree_to_eV*this->V_dc[ineq][is][m*m_tot+m].real();
          GLV::ofs_running << std::endl;
          if(in.get().flag_interaction_type == 3)
            GLV::ofs_running << "DC parameters: U_DC=" << Uavg*GLC::Hartree_to_eV
              << " eV J_DC=" << Javg*GLC::Hartree_to_eV << " eV N_DC="
              << nominal_nf << " N_DC_spin=" << nominal_nf_sigma << '\n';
        }
      }
    }
    else if(type==3)
    {
      std::cerr << "Arbitrary double counting is not implemented yet" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    else
    {
      std::cerr << "Unsupported double-counting type" << std::endl;
      std::exit(EXIT_FAILURE);
    }

    return;
  }

  void double_counting::save_used_dc(
      const std::string& filename,
      const int charge_step, const int DMFT_step,
      const double mu) const
  {
    if(mpi_rank()!=0) return;

    std::ofstream output(filename);
    if(!output){
      std::cerr << "Fail to open " << filename << " for writing DC potential" << std::endl;
      std::exit(EXIT_FAILURE);
    }

    output << "# Self-consistent FLL DC\n";
    output << "# All energies are in eV\n";
    output << "# Header: charge_step DMFT_step chemical_potential\n";
    output << "# Matrix: ineq spin m_index real imag\n";
    output << std::setprecision(17) << charge_step << " " << DMFT_step << " "
           << mu*GLC::Hartree_to_eV << "\n";
    output << std::scientific;
    for(int ineq=0; ineq<this->V_dc.size(); ineq++)
      for(int is=0; is<this->V_dc[ineq].size(); is++)
        for(int m_index=0; m_index<this->V_dc[ineq][is].size(); m_index++)
          output << ineq << " " << is << " " << m_index << " "
                 << this->V_dc[ineq][is][m_index].real()*GLC::Hartree_to_eV << " "
                 << this->V_dc[ineq][is][m_index].imag()*GLC::Hartree_to_eV << "\n";

    output.close();
    if(!output){
      std::cerr << "Fail to write DC potential to " << filename << std::endl;
      std::exit(EXIT_FAILURE);
    }

    return;
  }

  void double_counting::load_used_dc(
      const std::string& filename,
      const bool SOC, const int nspin,
      DFT_output::atoms_info& atom,
      double& mu)
  {
    std::ifstream input(filename);
    if(!input){
      std::cerr << "dc_occupation dmft requires the saved DC potential file "
                << filename << "; no DFT DC fallback is available" << std::endl;
      std::exit(EXIT_FAILURE);
    }

    auto fail = [&](const std::string& message) {
      std::cerr << "Invalid DC potential file " << filename << ": " << message << std::endl;
      std::exit(EXIT_FAILURE);
    };

    std::string line;
    bool found_iteration = false;
    while(std::getline(input,line)){
      if(line.empty() || line[0]=='#') continue;
      int charge_step, DMFT_step;
      double mu_ev;
      std::istringstream header(line);
      if(header >> charge_step >> DMFT_step >> mu_ev){
        mu = mu_ev/GLC::Hartree_to_eV;
        found_iteration = true;
        break;
      }
      fail("missing charge step, DMFT step, or chemical potential header");
    }
    if(!found_iteration) fail("missing charge step, DMFT step, or chemical potential header");

    const int nspin_tmp = SOC ? 4 : nspin;
    std::vector<std::vector<std::vector<std::complex<double>>>> loaded(atom.inequ_atoms());
    for(int ineq=0; ineq<atom.inequ_atoms(); ineq++){
      const int m_tot = atom.iatom_norb()[atom.ineq_iatom(ineq)];
      loaded[ineq].assign(nspin_tmp,
          std::vector<std::complex<double>>(m_tot*m_tot, std::complex<double>(0.0,0.0)));
    }

    for(int ineq=0; ineq<atom.inequ_atoms(); ineq++)
      for(int is=0; is<nspin_tmp; is++)
        for(int m_index=0; m_index<loaded[ineq][is].size(); m_index++){
          int file_ineq, file_spin, file_m_index;
          double real_part, imag_part;
          if(!(input >> file_ineq >> file_spin >> file_m_index >> real_part >> imag_part))
            fail("truncated matrix data");
          if(file_ineq!=ineq || file_spin!=is || file_m_index!=m_index)
            fail("matrix dimensions or ordering do not match the current calculation");
          loaded[ineq][is][m_index] =
              std::complex<double>(real_part,imag_part)/GLC::Hartree_to_eV;
        }

    input.close();
    this->V_dc = std::move(loaded);
    return;
  }

}
