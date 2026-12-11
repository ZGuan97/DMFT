
## Prerequisites

To install this package, the minimal requirements are listed as following:
- `C++ compiler:` Intel >= 18.0
- `Fortran compiler`
- `System environment:` gcc>=6.3.0, python3, scipy, numpy, mpi4py
- `Libraries:` Intel MKL

## Complilation

### Building DFT codes
If you want to do DFT+DMFT calculations based on the ABACUS, you need to build the ABACUS at first (Refer to [Building ABACUS](#building-abacus)). If you want to do DFT+DMFT calculations based on the FHI-aims, you need to build the FHI-aims at first (Refer to [Building FHI-aims](#building-fhi-aims)). We suggest you to use the same compliers and libraries when building the DFT codes and this DFT+DMFT package.

#### Building ABACUS

This is optional. It's required if you want to do DFT+DMFT calcualtions with ABACUS.

- `Download:`ABACUS is an open-source package, and you can download the latest version (a safe suggestion) from the [github](https://github.com/abacusmodeling/abacus-develop).

- `Compilation:` Compile the ABACUS following the introduction in its manual.


#### Building FHI-aims

This is optional. It's required if you want to do DFT+DMFT calcualtions with FHI-aims.

- `Download:`FHI-aims is a full-potential all-electrons LCNAO DFT package, and you can get the latest version (a safe suggestion) from its [offical website](https://fhi-aims.org/).

- `Build the FHI-aims executable:`Compile the FHI-aims as introduced in its manual. 

- `Build the FHI-aims shared library:`

    i) copy the file libaims.intel.cmake to the building directory from the aims_root_dir/cmake/toolchains/

    ii) Type the following command in the teminate
    ```bash
    cmake -C libaims.intel.cmake aims_root_dir -DCMAKE_INSTALL_PREFIX=path_to_installing_aims_shared_lib
    ```
    iii) Type the following command in the teminate
    ```bash
    make -j
    ```

    iv) Type the following command in the teminate
    ```bash 
    make install
    ```

    v) Type the following command in the teminate
    ```bash
    cp libaims.so path_to_installing_aims_shared_lib/lib/
    ```

    vi) Add the follwing path 
    ```bash 
    export LD_LIBRARY_PATH=path_to_installing_aims_shared_lib/lib:$LD_LIBRARY_PATH
    ```
    to the file .bashrc

### Minimal macOS build

The minimal build requires only Apple Clang, Open MPI (`mpicxx` on `PATH`), and the Eigen copy in `thirdparty/eigen-3.4.0`. It does not require MKL, Fortran, GSL, external DFT libraries, or externally linked impurity solvers.

From the repository root, run:

```bash
make -f build/Makefile.minimal -j
```

The executable is written to `build/minimal/DFTDMFT`. Incremental builds are supported; remove only this build directory with:

```bash
make -f build/Makefile.minimal clean
```

#### Open MPI on macOS

On the current development machine Open MPI was built from source with `CC=clang CXX=clang++` and installed under `~/opt/openmpi-5.0.10`. Its `mpicxx` already carries the include and library paths:

```text
$ ~/opt/openmpi-5.0.10/bin/mpicxx -show
clang++ -I/Users/zhebin/opt/openmpi-5.0.10/include -L/Users/zhebin/opt/openmpi-5.0.10/lib -lmpi
```

Put that `bin` directory at the front of `PATH` so `make` and the ComCTQMC scripts pick it up:

```bash
export PATH="$HOME/opt/openmpi-5.0.10/bin:$PATH"
```

No `CC`, `CXX`, or library-path environment variables need to be overridden. This is the toolchain used for the minimal DMFT build, the serial and MPI ComCTQMC builds, and all baseline tests. The MPI wrappers shipped with the conda environment are not used.

PACS, iQIST, and Rutgers CTHYB remain available as C++ interfaces, but selecting them in the minimal build raises an explicit error. ComCTQMC is supported through independent serial executables. FHI-aims and ABACUS are accepted as data sources for existing `outputs_to_DMFT` files when `max_charge_step 1` or `calculation spectra`; DFT charge self-consistency remains disabled.

#### Serial ComCTQMC on macOS

Build the bundled CPU-serial ComCTQMC and EVALSIM executables with Apple Clang and Accelerate:

```bash
bash build/install_comctqmc_macos.sh
```

The executables are written to `build/minimal/comctqmc/CTQMC` and `build/minimal/comctqmc/EVALSIM`. Configure DMFT to use the macOS launcher:

```text
calculation         scf
dft_solver          abacus
max_charge_step     1
max_dmft_step       2

impurity_solver     comctqmc
comctqmc_nproc      1
comctqmc_exe        /absolute/path/to/build/minimal/comctqmc/CTQMC
comctqmc_evalsim    /absolute/path/to/build/minimal/comctqmc/EVALSIM
comctqmc_launcher   /absolute/path/to/build/comctqmc-launch-macos

warmup              10000
mc_step             100000
```

The launcher requires `comctqmc_nproc 1`, runs CTQMC before EVALSIM, and writes `ctqmc.log` and `evalsim.log` in each impurity directory. ComCTQMC MPI parallelism, GPU support, and non-diagonal hybridization are not implemented in this macOS path.

### Building DFT+DMFT codes
i) Go to the directory `build/` under the root directory of the DFT+DMFT code

ii) Adjust the follwing variables according to the environment of your system in the file install.vars
 
  ```bash 
  #============Compilers===============
  CXX     =   icpc          #C++ compiler
  CC      =   icc           #C complier
  FC      =   ifort         #Fortran compiler
  MPI_FC  =   mpiifort      #MPI version fortran compiler
  MPI_CXX =   mpiicpc       #MPI version C++ compiler
  MPI_CC  =   mpiicc        #MPI version C compiler

  #============DFT library path=========
  FHIaims_lib_path   =  path_to_installing_aims_shared_lib  #Required if DFT calculations were carried out by FHI-aims
  ABACUS_lib_path    =  path_of_ABACUS                      #Required if DFT calculations were carried out by ABACUS
  ```
  
iii) Type the following command in the teminate to start compilation
  ```bash 
  bash install.sh
   ```
The compilation will take several minutes. If the compilation runs successfully, there will be two binary executables, i.e., DFTDMFT and maxent, and three executable python scripts, i.e., Gw_AC.py, kpath_generate.py and Sigma_AC.py, in the directory `bin/` under the root directory of the DFT+DMFT code

iv) Add the following paht 
  ```bash 
  export PATH=root_DFT_plus_DMFT/bin:$PATH
  ```
to the file .bashrc