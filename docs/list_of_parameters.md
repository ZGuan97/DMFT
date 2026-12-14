## List of all available parameters
  [dft_solver](#dft_solver) | [calculation](#calculation) | [temperature](#temperature) | [magnetism](#magnetism) | [projection_window](#projection_window) | [DOS_window](#dos_window) | [impurity_solver](#impurity_solver) | [interaction_type](#interaction_type) | [initial_guess](#initial_guess) | [initial_guess_nf](#initial_guess_nf) | [dc_occupation](#dc_occupation) | [dc_mix_param](#dc_mix_param) | [delta_dc](#delta_dc) | [max_charge_step](#max_charge_step) | [max_dmft_step](#max_dmft_step) | [max_dft_step](#max_dft_step) | [mc_step](#mc_step) | [charge_mix_param](#charge_mix_param) | [delta_sigma](#delta_sigma) | [delta_rho](#delta_rho) | [local_symmetry](#local_symmetry) | [restart](#restart)

[back to top](#list-of-all-available-parameters)

### dft_solver
- **Type**: String
- **Description**: Specify the DFT package used in DFT+DMFT calculation.
  - *aims*: the DFT calculations are carried out by FHI-aims
  - *abacus*: the DFT calculations are carried out by ABACUS
- **Default**: aims.

[back to top](#list-of-all-available-parameters)

### calculation
- **Type**: String
- **Description**: Specify the DFT+DMFT calculation type.
  - *scf*: self-consistency iteration
  - *spectra*: calculating the spectra
- **Default**: scf.

[back to top](#list-of-all-available-parameters)

### temperature
- **Type**: real
- **Description**: Specify the temperatue in the unit of Kelvin.
- **Default**: 300.

### magnetism
- **Type**: String
- **Description**: Specify the magnetism of the system.
  - *para*: paramagnetic
  - *none*: none-magnetic
  - *fm*: ferromagnetic
  - *afm*: antiferromagnetic
- **Default**: para.
- **!!!NOTE**: At present, only paramagnetism and none-magnetism are supported.

[back to top](#list-of-all-available-parameters)

### projection_window
- **Type**: Two reals
- **Description**: Specify the energy window for correlated subset of Kohn-Sham bands by two real values, where the first and second values are the lower and upper limit of the window respectively. The unit is electronvolt and the Fermi energy level is zero.
- **Default**: -5.0 5.0.

[back to top](#list-of-all-available-parameters)

### dos_window
- **Type**: Two reals
- **Description**: Specify the energy window for DOS claculation by two real values, where the first and second values are the lower and upper limit of the window respectively. The unit is electronvolt and the Fermi energy level is zero.
- **Default**: same as projection_window.

[back to top](#list-of-all-available-parameters)

### impurity_solver
- **Type**: String
- **Description**: Specify the impurity solver used for DMFT calculations.
  - *rutgers-cthyb*: A CT-HYB impurity solver. Refer to [Here](http://hauleweb.rutgers.edu/tutorials/Tutorial0.html)
  - *pacs*: A CT-HYB impurity solver
  - *iqist*: A CT-HYB impurity solver. Refer to [Here](https://github.com/huangli712/iQIST)
- **Default**: rutgers-cthyb.

[back to top](#list-of-all-available-parameters)

### interaction_type
- **Type**: String
- **Default**: density_density.
- **Values**:
  - *density_density*: the existing static density-density interaction using per-atom U and J.
  - *kanamori*: full static Kanamori, including spin-flip and pair-hopping; requires Rutgers.
  - *slater_condon*: p/d/f-shell Slater integrals from optional `Slater_integrals_impurityN.dat` (eV), otherwise generated from shell-averaged U,J with TRIQS default ratios; requires Rutgers. See [basis, input and validation](../temp_docs/slater_condon.md).
  - *tensor*: real static spin-orbital tensor from `Uijkl_impurityN.dat` in the calculation root; requires Rutgers.
- **Convention**: `H_int = 1/2 sum U_ijkl c_i^dagger c_j^dagger c_k c_l`. File entries are zero-based `i j k l value_eV`, with all up-spin orbitals before all down-spin orbitals.
- **Scope**: conserved Sz, no SOC, and the current diagonal bath/self-energy interface. See [tensor conventions, limitations and validation](../temp_docs/rutgers_general_interaction.md).

[back to top](#list-of-all-available-parameters)

### initial_guess
- **Type**: String
- **Description**: Select the initial impurity self-energy used before the first DMFT iteration.
  - *noninteracting*: keep the original initialization, Sigma = V_DC, so the initial correlated self-energy is zero.
  - *hubbard_i*: solve the finite-temperature atomic Hubbard-I problem once and use its self-energy as the initial guess. Subsequent impurity iterations still use the selected CT-HYB solver.
- **Default**: noninteracting.
- **!!!NOTE**: The `hubbard_i` mode currently supports only paramagnetic, non-SOC calculations with a fixed DFT charge density (`max_charge_step 1`) and density-density, Kanamori, or Slater-Condon interactions. Restart is not supported with this initial guess.

[back to top](#list-of-all-available-parameters)

### initial_guess_nf
- **Type**: Real
- **Description**: Optional target atomic occupation used only when `initial_guess hubbard_i`. A positive value solves the atomic chemical potential by bisection so that the grand-canonical Hubbard-I occupation matches the target. The value `0` keeps the DFT reference chemical potential. This does not fix an atomic sector and does not change the first self-consistent DMFT chemical potential.
- **Default**: 0.
- **!!!NOTE**: The target must be positive and smaller than the number of spin orbitals of every impurity.

[back to top](#list-of-all-available-parameters)

### dc_occupation
- **Type**: String
- **Description**: Select the local occupation source for FLL double counting. This parameter has no effect on nominal double counting.
  - *dft*: use the DFT projected occupations, preserving the original FLL calculation.
  - *dmft*: use the interacting DMFT local occupations and update the FLL potential self-consistently. The first DMFT iteration is still initialized from the DFT occupations.
- **Default**: dft.
- **!!!NOTE**: The `dmft` mode currently supports only paramagnetic, non-SOC, non-hybrid-functional calculations with a fixed DFT charge density (`max_charge_step 1`) and density-density, Kanamori, or Slater-Condon interactions. Spectral calculations read the DC and chemical potential actually used by the last completed impurity iteration from `dc_fll_dmft.dat`.

[back to top](#list-of-all-available-parameters)

### dc_mix_param
- **Type**: Real
- **Description**: Linear mixing parameter for the self-consistent FLL double-counting potential when `dc_occupation` is `dmft`. Only the DC potential is mixed; occupations are not mixed separately. In this mode the value must satisfy `0 < dc_mix_param <= 1`.
- **Default**: 0.2.

[back to top](#list-of-all-available-parameters)

### delta_dc
- **Type**: Real
- **Description**: Convergence threshold in eV for the maximum pre-mixing residual between the target and current FLL DC potentials. In `dc_occupation dmft` mode, both the self-energy and DC residual must satisfy their convergence criteria, and this value must be positive.
- **Default**: 0.01.

[back to top](#list-of-all-available-parameters)

### max_charge_step
- **Type**: Integer
- **Description**: Specify the maximum charge loop. If you want to do one-shot DFT+DMFT, it should be set to be 1. If you want to do charge self-consistent DFT+DMFT, it should be set to be greater than 1.
- **!!!NOTE**: At present, only the FHI-aims supports charge self-consistent DFT+DMFT calculations.
- **Default**: 1.

[back to top](#list-of-all-available-parameters)

### max_dmft_step
- **Type**: Integer
- **Description**: Specify the maximum DMFT loop under each chagre step. 
- **Default**: 1.

[back to top](#list-of-all-available-parameters)

### max_dft_step
- **Type**: Integer
- **Description**: Specify the maximum DFT loop under each chagre step. This parameter works only when max_charge_step is greater than 1.  
- **Default**: 1.

[back to top](#list-of-all-available-parameters)

### mc_step
- **Type**: Integer
- **Description**: The number of MC step for solving the impurity problem.  
- **Default**: 5000000.

[back to top](#list-of-all-available-parameters)

### charge_mix_param
- **Type**: Real
- **Description**: Specify the mixing parameter for charge desity mixing in Pulay-DIIS method.  
- **Default**: 0.05.

[back to top](#list-of-all-available-parameters)

### delta_sigma
- **Type**: Real
- **Description**: The convergrncy criterion for self-energy. Unit electronvolt.  
- **Default**: 0.1.

[back to top](#list-of-all-available-parameters)

### delta_rho
- **Type**: Real
- **Description**: The convergrncy criterion for charge density. It works only in the charge self-consistent DFT+DMFT calculations.
- **Default**: 1.0e-3.

[back to top](#list-of-all-available-parameters)

### local_symmetry
- **Type**: Integer
- **Description**: Specify the local symmetry of the strongly correlated electrons.
  - *0*: no symmtry 
  - *1*: cubic symmetry
  - *2*: only t2g orbitals
  - *3*: only eg orbitals 
- **Default**: 0.

[back to top](#list-of-all-available-parameters)

### restart
- **Type**: Four integers
- **Description**: Specify where to restart the DFT+DMFT calculations by four integer values, where the first, second, third and fourth values are the current charge step, current DMFT step, last charge step and last DMFT step respectively.
- **Default**: 1 1 1 1.

[back to top](#list-of-all-available-parameters)
