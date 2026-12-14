#include "solver.h"
#include "../mpi_environment.h"
#include "../debug.h"
#include "../timer.h"
#include "projector.h"
#include "hubbard_i.h"
#include "../constants.h"
#include "../global_variables.h"
#include "../utilities.h"

#include <mpi.h>
#include <algorithm>
#include <iostream>
#include <complex>
#include <vector>
#include <iomanip>
#include <unistd.h>
#include <stdio.h>

extern "C" void aims_(int* mpi_comm, int* unit, bool* mpi_switch);

namespace DFT_plus_DMFT
{
  void solver::solve()
  {
    debug::codestamp("solver::sovle");
    
    this->set_ios(GLV::ofs_running);

    GLV::ofs_running << "Welcome to DFT+DMFT calculation" << std::endl;
    GLV::ofs_running << "Number of processes of the job: " << mpi_ntasks() << "\n" << std::endl;

    this->pars.in.read();

    this->pars.atom.read(this->pars.in);

    this->working_init();

    switch(this->calculation_type)
    {
    case 0: //DFT+DMFT scf
      return this->DFT_DMFT_scf();
      break;
    case 1: //specctra
      return this->cal_spectrum_func();
      break;
    default:
      std::cerr << "Unknown calculation type" << std::endl;
      std::exit(EXIT_FAILURE);
    }

    this->unset_ios(GLV::ofs_running);

    return;
  }

  void solver::DFT_DMFT_scf()
  {
    debug::codestamp("solver::DFT_DMFT_scf");
    
    double time, seconds;
    int days, hours, minutes;
    std::string start_date, end_date;

    timer::timestamp(time);
    timer::get_date_time(start_date);

    int loop_count = 1, dmft_loop_count = 1, charge_loop_count = 1;
    int mix_step = 1;
    bool density_convergency = false;
    bool sigma_convergency = false;
    bool hubbard_i_initialized = false;
    const bool abacus_charge = pars.in.get().flag_DFT_solver==2 &&
                               pars.in.get().max_charge_step>1;
    Charge_SCF_abacus abacus_backend;
    if(abacus_charge){
      try{
        if(pars.in.get().start_charge_step!=1)
          throw std::runtime_error("ABACUS outer-loop restart is not yet supported");
        abacus_backend.init();
      }
      catch(const std::exception& error){
        std::cerr<<error.what()<<std::endl;
        MPI_Abort(MPI_COMM_WORLD,1);
      }
    }
    int last_char_step = this->pars.in.get().last_charge_step;
    int last_DMFT_step = this->pars.in.get().last_DMFT_step;

    GLV::ofs_running << "================ Begin DFT+DMFT scf loop ================" << std::endl;
    //===============================================
    //           Charge loop
    //===============================================
    for(int char_step = this->pars.in.get().start_charge_step;
        char_step <= this->pars.in.get().max_charge_step; char_step++)
    {
      GLV::ofs_running << "<><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>\n";
      GLV::ofs_running << "<><><><><><><><><> Charge step " << char_step << " <><><><><><><><><><><><><>\n"; 
      GLV::ofs_running << "<><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>" << std::endl;

      this->pars.bands.read();
      if(this->pars.in.get().dc_occupation==1 && this->pars.bands.soc()){
        std::cerr << "dc_occupation dmft does not support SOC" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if(this->pars.in.get().initial_guess==1 && this->pars.bands.soc()){
        std::cerr << "initial_guess hubbard_i does not support SOC" << std::endl;
        std::exit(EXIT_FAILURE);
      }

      if(abacus_charge && loop_count>1)
        this->space.KS_bands_window(2,pars.bands,pars.atom,pars.in);

      if(loop_count==1){
        if(char_step==1)
          this->space.KS_bands_window(
              0, this->pars.bands, 
              this->pars.atom,
              this->pars.in );
        else
          this->space.KS_bands_window(
              1, this->pars.bands, 
              this->pars.atom,
              this->pars.in );
      }

      // this->Mu.evaluate_mu_bisection_imag_DFT(
      //       this->pars.bands, this->pars.atom, 
      //       this->pars.in, this->space);

      this->proj.evaluate_projector(
            pars.in.get().flag_projector,
            pars.in.get().flag_DFT_solver,
            pars.bands, this->space, this->pars.atom,
            pars.in.get().cwf_ep0,
            pars.in.get().cwf_ep1,
            pars.in.get().cwf_t,
            pars.in.get().projection_min_weight );

      this->imp.evaluate_local_occupation( 
            this->pars.in, this->pars.bands, 
            this->proj, this->pars.atom, this->space,
            this->pars.in.get().n_omega,
            this->pars.in.get().flag_magnetism );

      this->imp.sigma.dc.cal_double_counting( 
            this->pars.in.get().flag_double_counting,
            this->pars.bands.soc(), this->pars.bands.nspins(), 
            this->pars.atom, this->pars.in,
            this->pars.in.get().hyb_func,
            this->pars.in.get().hyf_xc_alpha,
            this->pars.in.get().flag_hyf_dc_mode );

      if(this->pars.in.get().initial_guess==1 && char_step==1 &&
         !this->pars.in.get().flag_restart)
      {
        this->initialize_hubbard_i();
        hubbard_i_initialized = true;
      }

      GLV::ofs_running << "\n<><><><><><><><><> DMFT loop <><><><><><><><><>" << std::endl;
      //=============================================================
      //            DMFT loop
      //=============================================================
      const int max_dmft_step_current = (charge_loop_count>1
          ? this->pars.in.get().max_dmft_step
          : this->pars.in.get().dmft_step_first);
      for(int dmft_step = (charge_loop_count>1? 1 : this->pars.in.get().start_DMFT_step);
          dmft_step <= max_dmft_step_current; dmft_step++)
      {
        if(dmft_step>1 && sigma_convergency) break;   //Run at least one dmft step under each charge step

        GLV::ofs_running << "================  DMFT step "  << dmft_step << " ================" << std::endl;

        if(char_step==1 && dmft_step==1)
        {
          if(this->pars.in.get().initial_guess==0 || !hubbard_i_initialized)
            this->imp.sigma.initial_guess(
                  this->flag_axis,
                  this->pars.bands.soc(),
                  this->pars.bands.nspins(),
                  this->pars.atom );
        }
        else
          if(this->pars.in.get().flag_restart && loop_count==1)
            this->imp.read_self_energy(
              true, last_char_step, last_DMFT_step,
              pars.in.get().flag_impurity_solver,
              this->pars.bands, this->pars.in, this->pars.atom );

        this->projecting_embeding(char_step, dmft_step);

        this->impurity_solving(
            this->pars.in.get().flag_impurity_solver,
              char_step, dmft_step, this->pars.atom );

        sigma_convergency = this->sigma_scf_update(char_step, dmft_step);

        last_DMFT_step = dmft_step;

        loop_count++;
        dmft_loop_count++;
      }//dmft loop
      if(this->pars.in.get().dc_occupation==1){
        GLV::ofs_running << "DMFT converged: ";
        if(sigma_convergency)
          GLV::ofs_running << "true" << std::endl;
        else
          GLV::ofs_running << "false (maximum iteration number reached)" << std::endl;
      }
      GLV::ofs_running << "================ End of DMFT loop ================\n" << std::endl;

      if(abacus_charge){
        if(!sigma_convergency){
          std::cerr<<"ABACUS charge loop stopped: DMFT did not converge"<<std::endl;
          MPI_Abort(MPI_COMM_WORLD,1);
        }
        if(char_step<pars.in.get().max_charge_step){
          try{ density_convergency=abacus_backend.update(*this,char_step); }
          catch(const std::exception& error){
            std::cerr<<error.what()<<std::endl;
            MPI_Abort(MPI_COMM_WORLD,1);
          }
          if(density_convergency){
            GLV::ofs_running<<"The DFT+DMFT calculation has converged!!!"<<std::endl;
            break;
          }
        }else{
          GLV::ofs_running<<"ABACUS charge loop reached max_charge_step without charge convergence"<<std::endl;
        }
      }
      else if( this->pars.in.get().max_charge_step > 1 &&
          char_step < this->pars.in.get().max_charge_step )
      {
        //==============================================================
        //            DMFT charge density updating
        //==============================================================
        GLV::ofs_running << "================ Starting charge updating... ================" << std::endl;
        if(mix_step==1){
          this->Char_scf.init(this->pars.in.get().flag_DFT_solver,
                this->pars.in.get().charge_mix_param,
                this->pars.in.get().mixing_step,
                this->pars.in.get().delta_rho,
                this->pars.bands.nk(), this->pars.bands.nspins(), proj.nbasis() );
          
          this->Char_scf.prepare_nscf_dft();

          //Reading initial input charge density 
          this->Char_scf.read_charge_density(true, false);

          //Calculate and store initial input DFT charge density matrix
          this->Char_scf.evaluate_DFT_charge_density_matrix(this->pars.bands);
          this->Char_scf.store_initial_DFT_charge_density_matrix();
        }

        this->DMFT_charge_updating();

        density_convergency = this->Char_scf.charge_mixing(mix_step);
        mix_step++;

        if(density_convergency && sigma_convergency){
          GLV::ofs_running << "\nThe DFT+DMFT calculation has converged!!!" << std::endl;
          break;
        }

        GLV::ofs_running << "================ End of charge updating ================\n" << std::endl;
        GLV::ofs_running << "<><><><><><><><><> DFT loop <><><><><><><><><>" << std::endl;
        //=========================================
        //            DFT loop
        //=========================================
        for(int dft_step=1; dft_step <= this->pars.in.get().max_dft_step; dft_step++)
        {
          GLV::ofs_running << "================  DFT step "  << dft_step << " ================" << std::endl;
          this->run_nscf_dft(pars.in.get().flag_DFT_solver); //Run at least one dft step under each charge step
          loop_count++;

          if(dft_step>1 && density_convergency) break;

          if(dft_step < this->pars.in.get().max_dft_step){

            density_convergency = this->DFT_loop_charge_mixing(mix_step);
            mix_step++;
              
            GLV::ofs_running << std::endl;
          }
        }//DFT loop
        GLV::ofs_running << "<><><><><><><><><> End of DFT loop <><><><><><><><><>" << std::endl;
      }

      last_char_step = char_step;
      GLV::ofs_running << "<><><><><><><><><> End charge step " << char_step << " <><><><><><><><><><><><><>\n" << std::endl;
      charge_loop_count++;
    }//charge loop

    timer::get_time(time, seconds, minutes, hours, days);
    timer::get_date_time(end_date);

    GLV::ofs_running << "Congratulations!!! The DFT+DMFT calculation finished" << std::endl;
    GLV::ofs_running << "========================== The full time records ==========================" << std::endl;
    GLV::ofs_running << "       starting time              ending time              time-consumption" << std::endl;
    GLV::ofs_running << "      " << start_date
                     << "       " << end_date 
                     << "           " 
                     << days << "d "
                     << hours << "h " 
                     << minutes << "m "
                     << (int)seconds << "s" << std::endl;

    return;
  }
  
  void solver::initialize_hubbard_i()
  {
    debug::codestamp("solver::initialize_hubbard_i");

    const auto& in = this->pars.in.get();
    GLV::ofs_running << "Initial self-energy: Hubbard-I" << std::endl;

    this->Mu.evaluate_mu_bisection_imag_DFT(
          this->pars.bands, this->pars.atom, this->pars.in, this->space);
    GLV::ofs_running << "Reference chemical potential: "
                     << this->Mu.mu_DFT()*GLC::Hartree_to_eV << " eV" << std::endl;

    this->Umat.update_coulomb_tensor(in.flag_interaction_type, this->pars.atom);
    this->imp.evaluate_impurity_level(
          this->space, this->pars.bands, this->proj, this->pars.atom);

    const int ineq_num = this->pars.atom.inequ_atoms();
    const int nspin = this->pars.bands.nspins();
    const int nomega = this->pars.in.get().n_omega;
    auto& Sigma_new = this->imp.sigma.sigma_new(0);
    Sigma_new.resize(ineq_num);
    for(int ineq=0; ineq<ineq_num; ineq++)
    {
      const int m_tot = this->pars.atom.iatom_norb()[this->pars.atom.ineq_iatom(ineq)];
      Sigma_new[ineq].resize(nspin);
      for(int is=0; is<nspin; is++)
      {
        Sigma_new[ineq][is].resize(nomega);
        for(int iw=0; iw<nomega; iw++)
          Sigma_new[ineq][is][iw].setZero(m_tot,m_tot);
      }
    }

    if(mpi_rank()==0)
    {
      try
      {
        const auto& local_level = this->imp.local_impurity_level();
        const auto& Coulomb = this->Umat.Coulomb_matrix();
        const auto& omega = this->imp.sigma.sigma_imag.Matsubara_freq();
        for(int ineq=0; ineq<ineq_num; ineq++)
        {
          const int iatom = this->pars.atom.ineq_iatom(ineq);
          const int m_tot = this->pars.atom.iatom_norb()[iatom];
          if(in.initial_guess_nf > 0.0 && in.initial_guess_nf >= 2.0*m_tot)
            throw std::runtime_error("initial_guess_nf must be smaller than the number of spin orbitals for every impurity");
          std::vector<double> levels(2*m_tot);
          for(int m=0; m<m_tot; m++)
          {
            levels[m] = local_level[ineq][0](m,m).real();
            levels[m_tot+m] = local_level[ineq][nspin==1 ? 0 : 1](m,m).real();
          }

          const auto atomic = DMFT::hubbard_i::solve(
                levels, Coulomb[ineq], in.beta, this->Mu.mu_DFT(), omega,
                in.initial_guess_nf);

          for(int is=0; is<nspin; is++)
          {
            for(int iw=0; iw<nomega; iw++)
            {
              std::vector<std::complex<double>> diagonal(m_tot);
              for(int m=0; m<m_tot; m++)
                diagonal[m] = 0.5 * (
                    atomic.self_energy[m][iw]
                    + atomic.self_energy[m_tot+m][iw]);
              DFT_output::atoms_info::symmetry_operation_vector<std::complex<double>>(
                    in.local_symmetry, this->pars.atom.L(iatom), m_tot, diagonal.data());
              for(int m=0; m<m_tot; m++)
                Sigma_new[ineq][is][iw](m,m) = diagonal[m];
            }
          }

          GLV::ofs_running << "\nImpurity " << ineq << '\n'
                           << "  Number of spatial orbitals: " << m_tot << '\n'
                           << "  Atomic target occupation: " << in.initial_guess_nf << '\n'
                           << "  Atomic chemical potential: " << atomic.mu*GLC::Hartree_to_eV << " eV\n"
                           << "  Atomic occupation: " << atomic.occupation << '\n'
                           << "  Atomic sector weights:\n";
          const int sector_num = atomic.sector_weight.size();
          for(int N=0; N<sector_num; N++)
            if(atomic.sector_weight[N] > 1.0e-6)
              GLV::ofs_running << "    N=" << N << "  " << atomic.sector_weight[N] << '\n';
        }
      }
      catch(const std::exception& error)
      {
        std::cerr << "Hubbard-I initialization failed: " << error.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD,1);
      }
    }

    for(int ineq=0; ineq<ineq_num; ineq++)
    {
      const int m_tot = this->pars.atom.iatom_norb()[this->pars.atom.ineq_iatom(ineq)];
      for(int is=0; is<nspin; is++)
        for(int iw=0; iw<nomega; iw++)
          MPI_Bcast(Sigma_new[ineq][is][iw].data(), m_tot*m_tot,
                    MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD);
    }
    this->imp.sigma.sigma_save(0) = Sigma_new;

    return;
  }

  void solver::projecting_embeding(
        const int charge_step, 
        const int DMFT_step)
  {
    debug::codestamp("solver::projecting_embeding");

    this->imp.sigma.subtract_double_counting(this->flag_axis);

    this->Umat.update_coulomb_tensor(this->pars.in.get().flag_interaction_type, this->pars.atom);

    this->Mu.update_chemical_potential(
             this->flag_axis, this->pars.bands, 
             this->pars.atom, this->proj, 
             this->imp.sigma, this->pars.in, this->space );

    if(this->pars.in.get().dc_occupation==1){
      try{
        this->imp.evaluate_dmft_local_occupation(
              this->pars.in, this->pars.bands, this->proj,
              this->pars.atom, this->space, this->Mu.mu_corrected(),
              this->pars.in.get().flag_magnetism);
      }
      catch(const std::exception& error){
        std::cerr << "DMFT local occupation evaluation failed on rank "
                  << mpi_rank() << ": " << error.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD,1);
      }
    }

    this->update_Anderson_impurities();

    //prepare the files needed by the impurity solvers
    if(mpi_rank()==0) this->output_to_impurity_solver(charge_step, DMFT_step); 
    MPI_Barrier(MPI_COMM_WORLD);  //Blocks until all processes reach here

    /*
    this->space.KS_bands_window(
          this->current_charge_step,
          this->pars.bands, 
          this->pars.atom,
          this->pars.in );

    this->Mu.evaluate_mu_bisection_imag_DFT(
          this->pars.bands, this->pars.atom, 
          this->pars.in, this->space);
    
    this->proj.evaluate_projector(
          pars.in.get().flag_DFT_solver,
          pars.bands, this->space, this->pars.atom );
    
    this->imp.evaluate_local_occupation( 
          this->pars.in, this->pars.bands, 
          this->proj, this->pars.atom,
          this->space, this->Mu.mu_DFT(),
          this->pars.in.get().n_omega,
          this->pars.in.get().flag_magnetism );

    this->imp.sigma.dc.cal_double_counting( 
          this->pars.in.get().flag_double_counting,
          this->pars.bands.soc(), this->pars.bands.nspins(), 
          this->pars.atom, this->pars.in,
          this->pars.in.get().hyb_func,
          this->pars.in.get().hyf_xc_alpha,
          this->pars.in.get().flag_hyf_dc_mode );

    if(this->flag_eva_spectrum) this->cal_spectrum_func();
    else if(this->flag_update_density) this->charge_solve();
    else this->DMFT_solve();
    */
    
    return;
  }

  void solver::impurity_solving(
        const int impurity_solver,
        const int char_step,
        const int DMFT_step,
        DFT_output::atoms_info& atom )
  {
    debug::codestamp("solver::impurity_solving");

    GLV::ofs_running << "\nImpurity solver starts working......" << std::endl;
    GLV::ofs_running << "  Impurities       starting time              ending time              time-consumption" << std::endl;

    switch(impurity_solver)
    {
      case 1:
        // this->ALPS_hyb.solving(char_step, DMFT_step, 
        //        mu, in, atom, band, this->impurity_level, 
        //        this->sigma.sigma_new(0), this->Weiss_omega, this->hyb_omega);
        break;
      case 2:
        // this->ALPS_hyb_segment.output(char_step, DMFT_step,
        //        mu, in, atom, band, this->impurity_level, 
        //        this->sigma.sigma_new(0), this->Weiss_omega);
        break;
      case 3:
        this->imp.pacs.impurities_solving(char_step, DMFT_step, atom);
        break;
      case 4:
        this->imp.Rutgers.impurities_solving(char_step, DMFT_step, atom);
        break;
      case 5: 
        this->imp.iQIST_narcissus.impurities_solving(char_step, DMFT_step, atom);
        break;
      case 6:
        this->imp.comctqmc.impurities_solving(char_step, DMFT_step, atom);
        break;
      default:
        std::cerr << "Not supported impurity solver" << std::endl;
        std::exit(EXIT_FAILURE);
    }
    

    return;
  }

  void solver::working_init()
  {
    debug::codestamp("solver::working_init");

    this->calculation_type = this->pars.in.get().calculation_type;

    if(this->calculation_type == 1) this->flag_axis = 1;   //spectra
    else if(this->calculation_type == 0){                  //DFT+DMFT scf
      const int impurity_solver = this->pars.in.get().flag_impurity_solver;
      const double beta = pars.in.get().beta;
      const int nomega = pars.in.get().n_omega;

      if(impurity_solver==1 || 
         impurity_solver==2 || 
         impurity_solver==3 ||
         impurity_solver==4 ||
         impurity_solver==5 ||
         impurity_solver==6 )
         this->flag_axis = 0;       //imaginary axis
      else this->flag_axis = 1;     //real axis

      if(this->flag_axis==0){
        this->imp.sigma.sigma_imag.nomega() = nomega;
        this->imp.sigma.sigma_imag.inverse_T() = beta;
        this->imp.sigma.sigma_imag.Matsubara_freq().resize(nomega);
        auto& freq=this->imp.sigma.sigma_imag.Matsubara_freq();
        for(int iomega=0; iomega<nomega; iomega++)
            freq[iomega] = (2*iomega+1)*GLC::PI/beta;
      }
    }

    return;
  }

  void solver::cal_spectrum_func()
  {
    debug::codestamp("solver::cal_spectrum_func");

    GLV::ofs_running << "\n================ Begin calculating DFT+DMFT spectra ================" << std::endl;

    this->pars.bands.read();
    if(this->pars.in.get().dc_occupation==1 && this->pars.bands.soc()){
      std::cerr << "dc_occupation dmft does not support SOC" << std::endl;
      std::exit(EXIT_FAILURE);
    }

    this->space.KS_bands_window(
          1, this->pars.bands,
          this->pars.atom,
          this->pars.in );

    // this->Mu.evaluate_mu_bisection_imag_DFT(
    //       this->pars.bands, this->pars.atom, 
    //       this->pars.in, this->space);

    this->proj.evaluate_projector(
          pars.in.get().flag_projector,
          pars.in.get().flag_DFT_solver,
          pars.bands, this->space, this->pars.atom,
          pars.in.get().cwf_ep0,
          pars.in.get().cwf_ep1,
          pars.in.get().cwf_t,
          pars.in.get().projection_min_weight );

    this->imp.evaluate_local_occupation( 
          this->pars.in, this->pars.bands, 
          this->proj, this->pars.atom, this->space,
          this->pars.in.get().n_omega,
          this->pars.in.get().flag_magnetism );

    double saved_mu = 0.0;
    if(this->pars.in.get().dc_occupation==1)
      this->imp.sigma.dc.load_used_dc(
            "dc_fll_dmft.dat", this->pars.bands.soc(),
            this->pars.bands.nspins(), this->pars.atom, saved_mu);
    else
      this->imp.sigma.dc.cal_double_counting(
            this->pars.in.get().flag_double_counting,
            this->pars.bands.soc(), this->pars.bands.nspins(),
            this->pars.atom, this->pars.in,
            this->pars.in.get().hyb_func,
            this->pars.in.get().hyf_xc_alpha,
            this->pars.in.get().flag_hyf_dc_mode );

    this->imp.sigma.sigma_real.read_AC_sigma(
          this->pars.bands, 
          this->pars.in, 
          this->pars.atom );
    
    this->imp.sigma.subtract_double_counting(this->flag_axis);

    if(this->pars.in.get().dc_occupation==1)
      this->Mu.mu_corrected(saved_mu);
    else
      this->Mu.read_chemical_potential();

    // this->Aw.eva_spectrum(
    //       this->Mu.mu_corrected(),
    //       this->pars.bands, this->pars.atom, 
    //       this->proj, this->imp.sigma, 
    //       this->pars.in, this->space );

    this->Aw.eva_spectrum_normalization(
          this->Mu.mu_corrected(),
          this->pars.bands, this->pars.atom, 
          this->proj, this->imp.sigma, 
          this->pars.in, this->space );

    if(mpi_rank()==0) this->Aw.out_spectrum();

    GLV::ofs_running << "DFT+DMFT spectra calculation stop successfuly!!!" << std::endl;

    return;
  }
  
  void solver::DMFT_charge_updating()
  {
    debug::codestamp("solver::DMFT_charge_updating");

    GLV::ofs_running << "Start updating DMFT corrected charge density..." << std::endl;

    MPI_Barrier(MPI_COMM_WORLD);  //Blocks until all processes reach here
    int ierr = chdir("./dft");
    if(ierr != 0){
      std::cerr << "Process " << mpi_rank() << " fails to enter to the directory dft" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if(mpi_rank()==0){
      if(access("outputs_to_DMFT",0)==0){
        // mv_dir("outputs_to_DMFT", ".outputs_to_DMFT");
        system("cp -a outputs_to_DMFT .outputs_to_DMFT");
      }
    }
    ierr = chdir("../");
    if(ierr != 0){
      std::cerr << "Process " << mpi_rank() << " fails to enter to the root directory of the DFT+DMFT calculation" << std::endl;
      std::exit(EXIT_FAILURE);
    }

    MPI_Barrier(MPI_COMM_WORLD);   //Blocks until all processes reach here

    this->imp.sigma.subtract_double_counting(this->flag_axis);

    this->Mu.update_chemical_potential(
            this->flag_axis, this->pars.bands, 
            this->pars.atom, this->proj, 
            this->imp.sigma, this->pars.in, this->space );

    this->Char_scf.update_charge_density_matrix(
            this->flag_axis, this->Mu,
            this->pars.bands, this->pars.atom, 
            this->proj, this->imp.sigma, this->space );

    this->Char_scf.output_DMFT_charge_density_matrix();

    //Call DFT solver to compute the charge density corresponding to 
    //the DMFT corrected density matrix
    // GLV::ofs_running << "Calculating DMFT corrected charge density..." << std::endl;
    this->run_nscf_dft(pars.in.get().flag_DFT_solver);
  
    //Read the charge density corresponding to 
    //the DMFT corrected density matrix
    this->Char_scf.read_charge_density(false, true);

    MPI_Barrier(MPI_COMM_WORLD);  //Blocks until all processes reach here
    ierr = chdir("./dft");
    if(ierr != 0){
      std::cerr << "Process " << mpi_rank() << " fails to enter to the directory dft" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if(mpi_rank()==0){
      rm_dir("outputs_to_DMFT");
      mv_dir(".outputs_to_DMFT", "outputs_to_DMFT");
    }
    ierr = chdir("../");
    if(ierr != 0){
      std::cerr << "Process " << mpi_rank() << " fails to enter to the root directory of the DFT+DMFT calculation" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    MPI_Barrier(MPI_COMM_WORLD);  //Blocks until all processes reach here

    GLV::ofs_running << "End updating DMFT corrected charge density\n" << std::endl;
   
    return;
  }

  bool solver::DFT_loop_charge_mixing(
        const int mix_step )
  {
    debug::codestamp("solver::DFT_loop_charge_mixing");
    bool density_convergency = false;

    GLV::ofs_running << "\nStart updating charge density..." << std::endl;

    this->pars.bands.read();

    // this->Mu.evaluate_mu_bisection_imag_DFT(
    //         this->pars.bands, this->pars.atom, 
    //         this->pars.in, this->space);

    this->proj.evaluate_projector(
          pars.in.get().flag_projector,
          pars.in.get().flag_DFT_solver,
          pars.bands, this->space, this->pars.atom,
          pars.in.get().cwf_ep0,
          pars.in.get().cwf_ep1,
          pars.in.get().cwf_t,
          pars.in.get().projection_min_weight );

    this->imp.evaluate_local_occupation( 
          this->pars.in, this->pars.bands, 
          this->proj, this->pars.atom, this->space,
          this->pars.in.get().n_omega,
          this->pars.in.get().flag_magnetism );

    this->imp.sigma.dc.cal_double_counting( 
          this->pars.in.get().flag_double_counting,
          this->pars.bands.soc(), this->pars.bands.nspins(), 
          this->pars.atom, this->pars.in,
          this->pars.in.get().hyb_func,
          this->pars.in.get().hyf_xc_alpha,
          this->pars.in.get().flag_hyf_dc_mode );

    this->DMFT_charge_updating();

    GLV::ofs_running << "End updating charge density" << std::endl;

    density_convergency = this->Char_scf.charge_mixing(mix_step);

    return density_convergency;
  }

  bool solver::sigma_scf_update(
        const int charge_step, 
        const int DMFT_step)
  {
    debug::codestamp("solver::sigma_scf_update");

    bool convergency = false;

    this->imp.read_self_energy(
          false, charge_step, DMFT_step,
          pars.in.get().flag_impurity_solver,
          this->pars.bands, this->pars.in, this->pars.atom );

    // Save the DC that was actually used for this impurity iteration,
    // before constructing or mixing the target for the next iteration.
    if(this->pars.in.get().dc_occupation==1)
      this->imp.sigma.dc.save_used_dc(
            "dc_fll_dmft.dat", charge_step, DMFT_step, this->Mu.mu_corrected());

    convergency = this->imp.scf_condition(
          this->flag_axis, this->pars.bands, 
          this->pars.atom, this->pars.in );

    GLV::ofs_running << "Self-consistency of self-energy in charge step " 
              << charge_step 
              << " DMFT step " << DMFT_step;
    if(convergency)
      GLV::ofs_running << ": true" << std::endl;
    else
      GLV::ofs_running << ": false" << std::endl;

    GLV::ofs_running.setf(std::ios::scientific, std::ios_base::floatfield);
    GLV::ofs_running.setf(std::ios::dec, std::ios_base::basefield);  
    GLV::ofs_running << "    impuritys            Delta_Sigma (eV)" << std::endl;
    for(int ineq=0; ineq<this->pars.atom.inequ_atoms(); ineq++){
      GLV::ofs_running << "    impurity" << ineq << "              "
                // << std::setprecision(3) << std::setiosflags(std::ios::scientific)
                << std::setprecision(3) << this->imp.delta_scf()[ineq] 
                << std::endl;
    }
    GLV::ofs_running << std::endl;
    GLV::ofs_running.unsetf(std::ios::scientific);

    if(this->pars.in.get().dc_occupation==1)
    {
      auto& Vdc = this->imp.sigma.dc.Vdc();
      const auto Vdc_current = Vdc;
      this->imp.sigma.dc.cal_double_counting(
            this->pars.in.get().flag_double_counting,
            this->pars.bands.soc(), this->pars.bands.nspins(),
            this->pars.atom, this->pars.in,
            this->pars.in.get().hyb_func,
            this->pars.in.get().hyf_xc_alpha,
            this->pars.in.get().flag_hyf_dc_mode,
            this->imp.dmft_local_occupation());
      const auto& Vdc_target = Vdc;

      const int ineq_num = this->pars.atom.inequ_atoms();
      std::vector<std::vector<double>> dc_residual(ineq_num);
      double max_dc_residual = 0.0;
      for(int ineq=0; ineq<ineq_num; ineq++)
      {
        dc_residual[ineq].assign(Vdc[ineq].size(), 0.0);
        const int m_tot = this->pars.atom.iatom_norb()[this->pars.atom.ineq_iatom(ineq)];
        for(int is=0; is<Vdc[ineq].size(); is++)
        {
          for(int m=0; m<m_tot; m++)
          {
            const double residual = GLC::Hartree_to_eV * std::abs(
                Vdc_target[ineq][is][m*m_tot+m] - Vdc_current[ineq][is][m*m_tot+m]);
            dc_residual[ineq][is] = std::max(dc_residual[ineq][is], residual);
          }
          max_dc_residual = std::max(max_dc_residual, dc_residual[ineq][is]);
        }
      }

      const bool dc_convergency = max_dc_residual <= this->pars.in.get().delta_dc;
      GLV::ofs_running << "Self-consistency of double counting: "
                       << (dc_convergency ? "true" : "false")
                       << ", maximum residual " << max_dc_residual << " eV" << std::endl;

      const double alpha_dc = this->pars.in.get().dc_mix_param;
      for(int ineq=0; ineq<ineq_num; ineq++)
      {
        const int iatom = this->pars.atom.ineq_iatom(ineq);
        const int m_tot = this->pars.atom.iatom_norb()[iatom];
        for(int is=0; is<Vdc[ineq].size(); is++)
        {
          const double current = GLC::Hartree_to_eV * Vdc_current[ineq][is][0].real();
          const double target = GLC::Hartree_to_eV * Vdc_target[ineq][is][0].real();
          const double mixed = (1.0-alpha_dc)*current + alpha_dc*target;
          GLV::ofs_running << std::fixed << std::setprecision(6)
                << "DC impurity " << ineq << " spin " << is
                << ": DFT occ " << this->pars.atom.occ_num(iatom,is)
                << ", DMFT occ " << this->imp.dmft_local_occupation()[ineq][is]
                << ", current DC " << current << " eV"
                << ", target DC " << target << " eV"
                << ", mixed DC " << mixed << " eV"
                << ", residual " << dc_residual[ineq][is] << " eV" << std::endl;

          for(int m_index=0; m_index<m_tot*m_tot; m_index++)
            Vdc[ineq][is][m_index] = (1.0-alpha_dc)*Vdc_current[ineq][is][m_index]
                                   + alpha_dc*Vdc_target[ineq][is][m_index];
        }
      }
      convergency = convergency && dc_convergency;
    }

    return convergency;
  }

  void solver::update_Anderson_impurities()
  {
    debug::codestamp("solver::update_Anderson_impurities"); 

    this->imp.evaluate_impurity_level(
            this->space, this->pars.bands, 
            this->proj, this->pars.atom );

    if(this->flag_axis==0)
    {
      this->imp.evaluate_Weiss_hybridization_imag(
            this->pars.bands, this->proj, 
            this->pars.atom, this->space, this->Mu.mu_corrected(),
            this->pars.in.get().n_omega,
            this->pars.in.get().flag_magnetism);

      if( this->pars.in.get().flag_impurity_solver==1 ||
          this->pars.in.get().flag_impurity_solver==2 )
        this->imp.evaluate_delta_Weiss_tau(
              this->pars.in.get().flag_impurity_solver,
              this->pars.atom, this->pars.bands.nspins(),
              this->pars.in.get().beta,
              this->pars.in.get().n_tau,
              this->pars.in.get().n_omega );
    }

// timer::get_time(time,seconds);
// GLV::ofs_running << "evaluate_hybridization_function_imag time consuming " << seconds << '\n';

    return;
  }

  void solver::output_to_impurity_solver(
        const int charge_step, 
        const int DMFT_step )
  {
    this->imp.out(charge_step, DMFT_step,
            this->pars.in.get().flag_impurity_solver,
            this->Mu.mu_corrected(), this->pars.bands, 
            this->pars.in, this->pars.atom, this->Umat );

    this->Umat.out_coulomb_tensor(
            this->pars.in.get().flag_interaction_type, charge_step, DMFT_step,
            this->pars.in.get().flag_impurity_solver,
            this->pars.atom, this->pars.bands );
  }

  void solver::set_ios(
    std::ofstream& ofs_running )
  {
    if(mpi_rank()==0){
      ofs_running.open("DMFT_running.log", std::ios::app);
      // ofs_error.open("DMFT_running.error", std::ios::out);
    }

    //debug
    bool debug = false;
    if(debug){
      std::stringstream ss1;
      ss1 << "debug_proc" << mpi_rank() << ".log";
      GLV::ofs_debug.open(ss1.str(), std::ios_base::app);
    }
    
    // std::stringstream ss2;
    // ss2 << "DMFT_running_proc" << mpi_rank() << ".error";
    // ofs_error.open(ss2.str(), std::ios_base::out);

  }

  void solver::unset_ios(
    std::ofstream& ofs_running)
  {
    if(mpi_rank()==0){
      ofs_running.close();
      // ofs_error.close();
    }

    // ofs_running.close();
    // ofs_error.close();
  }

  void solver::run_nscf_dft(
      const int dft_solver )
  {
    debug::codestamp("solver::run_nscf_dft");

    double time, seconds;
    int minutes;
    timer::timestamp(time);

    GLV::ofs_running << "Start non-self-consistent DFT..." << std::endl;

    int ierr = chdir("./dft");
    if(ierr != 0){
      std::cerr << "Process " << mpi_rank() << " fails to enter to the directory dft" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if(mpi_rank()==0){
      if(access("outputs_to_DMFT",0)==0){
        int info = rm_dir("outputs_to_DMFT");
        if(info==-1){
          std::cerr << "Fail to remove the directory outputs_to_DMFT!!!" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
    }
    
    MPI_Barrier(MPI_COMM_WORLD);  //Blocks until all processes reach here

    switch(dft_solver)
    {
      case 1: //FHI-aims
      {
        #ifdef __FHIaims
          int unit = 6;
          bool use_mpi = true;
          int mpi_comm_global = MPI_COMM_WORLD;
        
          aims_(&mpi_comm_global, &unit, &use_mpi);    //run FHI-aims
          
          /*
          if(mpi_rank()==0){
            std::string dft_exe = "mpirun " + this->pars.in.get().dft_solver_exe + " 1>job.log 2>job.error";
            // std::string dft_exe = this->pars.in.get().dft_solver_exe + " 1>job.log 2>job.error";
            std::ofstream ofs("task.sh", std::ios::out);
            ofs << "#!/bin/sh\n" << std:: endl;
            ofs << dft_exe << std::endl;
            ofs.close();

            system("bash task.sh");
          }
          */
         
        #else
          std::cerr << "FHI-aims has not been installed!!!  ";
          std::cerr << "Suggestion:Install FHI-aims and then re-compile the codes." << std::endl;
          std::exit(EXIT_FAILURE);
        #endif   
        break;
      }

      case 2: //ABACUS
      {
        #ifdef __ABACUS
          // this->char_scf_aims.output_charge_density(file, dens_cmplx);
          std::cerr << "Charge sel-consistent DMFT does not support ABACUS at present!!!  ";
          std::exit(EXIT_FAILURE);
        #else
          std::cerr << "ABACUS has not been installed!!!  ";
          std::cerr << "Suggestion:Install ABACUS and then re-compile the codes." << std::endl;
          std::exit(EXIT_FAILURE);
        #endif
        break;
      }
      
      default:
        std::cerr << "Not supported DFT_solver" << std::endl;
        std::exit(EXIT_FAILURE);
    }
    
    MPI_Barrier(MPI_COMM_WORLD);  //Blocks until all processes reach here

    ierr = chdir("../");
    if(ierr != 0){
      std::cerr << "Process " << mpi_rank() << " fails to return to root directory " << std::endl;
      std::exit(EXIT_FAILURE);
    }

    timer::get_time(time, seconds, minutes);
    GLV::ofs_running << "End non-self-consistent DFT.\nThe time consumption of this DFT step: " 
                         << minutes << "m "
                         << (int)seconds << "s" << std::endl;

    return;
  }

}
