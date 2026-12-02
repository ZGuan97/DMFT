## List of all available parameters
  [dft_solver](#dft_solver) | [calculation](#calculation) | [temperature](#temperature) | [magnetism](#magnetism) | [projection_window](#projection_window) | [DOS_window](#dos_window) | [impurity_solver](#impurity_solver) | [interaction_type](#interaction_type) | [max_charge_step](#max_charge_step) | [max_dmft_step](#max_dmft_step) | [max_dft_step](#max_dft_step) | [mc_step](#mc_step) | [charge_mix_param](#charge_mix_param) | [delta_sigma](#delta_sigma) | [delta_rho](#delta_rho) | [local_symmetry](#local_symmetry) | [restart](#restart) | [projector](#projector) | [projection_weight](#projection_weight) | [projection_min_weight](#projection_min_weight) | [cwf_ep0](#cwf_ep0) | [cwf_ep1](#cwf_ep1) | [cwf_t](#cwf_t)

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

### projector
- **Type**: String
- **Description**: Select the projector construction method.
  - *default*: NAO projector with Lowdin orthogonalization.
  - *nao*: legacy alias of *default*.
  - *cwf*: legacy alias that enables CWF energy weighting; equivalent to `projector default` plus `projection_weight cwf`.
- **Default**: default.
- **!!!NOTE**: The projector method and the energy weighting are independent. `projector nao` together with `projection_weight cwf` is allowed. The legacy `projector cwf` conflicts only with an explicit `projection_weight none`.

[back to top](#list-of-all-available-parameters)

### projection_weight
- **Type**: String
- **Description**: Select the energy weighting applied before orthogonalization.
  - *none*: no weighting; the projector is orthogonalized by the Lowdin scheme.
  - *cwf*: closest-wannier-function energy weights, followed by SVD polar orthogonalization.
- **Default**: none (or cwf when the legacy `projector cwf` is given).

[back to top](#list-of-all-available-parameters)

### projection_min_weight
- **Type**: Real
- **Description**: Minimum allowed eigenvalue of the unweighted projector Gram matrix `A^dagger A`, used as the KS-window coverage threshold for the projection space. A k/spin point below this threshold is rejected and the run aborts after the global MPI reduction.
- **Default**: 0.9.
- **!!!NOTE**: Must lie in (0, 1].

[back to top](#list-of-all-available-parameters)

### cwf_ep0
- **Type**: Real
- **Description**: Lower edge of the CWF energy window relative to the Fermi level, in eV. Used only when `projection_weight cwf` is active.
- **Default**: -5.0.

[back to top](#list-of-all-available-parameters)

### cwf_ep1
- **Type**: Real
- **Description**: Upper edge of the CWF energy window relative to the Fermi level, in eV. Must satisfy `cwf_ep0 < cwf_ep1`.
- **Default**: 5.0.

[back to top](#list-of-all-available-parameters)

### cwf_t
- **Type**: Real
- **Description**: Smearing temperature of the CWF window in eV. Must be positive.
- **Default**: 0.01.

[back to top](#list-of-all-available-parameters)

### Projector spaces
The KS window (`projection_window`) selects the Kohn-Sham bands used at each k point. The projection space is the set of NAO basis functions whose overlap columns enter the projector; by default it equals the correlated space, i.e. the correlated orbitals defined by `correlated_atoms.info`. The correlated space is the subset of projection-space columns actually stored as impurity orbitals. The coverage check compares the KS window against the whole projection space, while the local energies are extracted only for the correlated columns.

[back to top](#list-of-all-available-parameters)
