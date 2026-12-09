## List of all available parameters
  [dft_solver](#dft_solver) | [calculation](#calculation) | [temperature](#temperature) | [magnetism](#magnetism) | [projection_window](#projection_window) | [DOS_window](#dos_window) | [impurity_solver](#impurity_solver) | [interaction_type](#interaction_type) | [qc_solver](#qc_solver) | [qc_n_bath](#qc_n_bath) | [qc_n_nominal](#qc_n_nominal) | [qc_delta_n](#qc_delta_n) | [qc_nroots](#qc_nroots) | [qc_max_iter](#qc_max_iter) | [qc_max_space](#qc_max_space) | [qc_omega_max](#qc_omega_max) | [qc_exe](#qc_exe) | [max_charge_step](#max_charge_step) | [max_dmft_step](#max_dmft_step) | [max_dft_step](#max_dft_step) | [mc_step](#mc_step) | [charge_mix_param](#charge_mix_param) | [delta_sigma](#delta_sigma) | [delta_rho](#delta_rho) | [local_symmetry](#local_symmetry) | [restart](#restart)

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
  - *quantum-chemistry*: A finite-temperature exact-diagonalization solver. The C++ code writes the diagonal hybridization and Coulomb tensor, and `qc_exe` solves the discretized Anderson impurity model. Currently only nspin=1 without SOC, diagonal hybridization/self-energy, and the Kanamori or Slater-Condon interaction are supported; density_density and tensor are rejected.
- **Default**: rutgers-cthyb.

[back to top](#list-of-all-available-parameters)

### interaction_type
- **Type**: String
- **Default**: density_density.
- **Values**:
  - *density_density*: the existing static density-density interaction using per-atom U and J.
  - *kanamori*: full static Kanamori, including spin-flip and pair-hopping; requires Rutgers, ComCTQMC or quantum-chemistry.
  - *slater_condon*: p/d/f-shell Slater integrals from optional `Slater_integrals_impurityN.dat` (eV), otherwise generated from shell-averaged U,J with TRIQS default ratios; requires Rutgers, ComCTQMC or quantum-chemistry. See [basis, input and validation](../temp_docs/slater_condon.md).
  - *tensor*: real static spin-orbital tensor from `Uijkl_impurityN.dat` in the calculation root; requires Rutgers or ComCTQMC; quantum-chemistry rejects it.
- **Convention**: `H_int = 1/2 sum U_ijkl c_i^dagger c_j^dagger c_k c_l`. File entries are zero-based `i j k l value_eV`, with all up-spin orbitals before all down-spin orbitals.
- **Scope**: conserved Sz, no SOC, and the current diagonal bath/self-energy interface. See [tensor conventions, limitations and validation](../temp_docs/rutgers_general_interaction.md).

[back to top](#list-of-all-available-parameters)

### qc_solver
- **Type**: String
- **Description**: Impurity solver used inside the quantum-chemistry driver.
  - *det_fci*: determinant-based finite-temperature full configuration interaction using PySCF `direct_spin1`.
  - *csf_fci*: spin-pure CSF-based FCI using `pyscf-forge`'s `pyscf.csf_fci` solver. Each `(N, multiplicity)` sector is solved separately.
- **Default**: csf_fci.

[back to top](#list-of-all-available-parameters)

### qc_n_bath
- **Type**: Integer
- **Description**: Number of bath orbitals used to fit each diagonal hybridization channel. Required when `impurity_solver quantum-chemistry` is used.

[back to top](#list-of-all-available-parameters)

### qc_n_nominal
- **Type**: Integer
- **Description**: Nominal impurity occupation used to center the electron-number window. It is independent of the `nf` parameter used by the double counting. Required when `impurity_solver quantum-chemistry` is used.

[back to top](#list-of-all-available-parameters)

### qc_delta_n
- **Type**: Integer
- **Description**: Half width of the electron-number window. Electron numbers from `n_ref - qc_delta_n` to `n_ref + qc_delta_n` are solved, where `n_ref = qc_n_nominal + 2 * number_of_bath_energies_below_mu`.
- **Default**: 3.

[back to top](#list-of-all-available-parameters)

### qc_nroots
- **Type**: Integer
- **Description**: Number of lowest states computed in each electron-number sector.
- **Default**: 10.

[back to top](#list-of-all-available-parameters)

### qc_max_iter
- **Type**: Integer
- **Description**: Maximum number of Lanczos iterations when evaluating the impurity Green's function.
- **Default**: 100.

[back to top](#list-of-all-available-parameters)

### qc_max_space
- **Type**: Integer
- **Description**: Davidson subspace size used by the FCI solver. If omitted or set to 0, the PySCF default is used. This is independent of `qc_max_iter`, which controls the Lanczos evaluation of the Green's function.
- **Default**: 0.

[back to top](#list-of-all-available-parameters)

### qc_omega_max
- **Type**: Real
- **Description**: Upper limit in eV of the Matsubara frequencies used in the bath fit. The fitted function is still evaluated on the complete grid. If omitted, the complete frequency grid enters the fit.

[back to top](#list-of-all-available-parameters)

### qc_exe
- **Type**: String
- **Description**: Path to the executable Python driver, normally `bin/dmft_qc_solver.py`. The file must be executable and its Python environment must provide NumPy, SciPy and PySCF. Required when `impurity_solver quantum-chemistry` is used.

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
