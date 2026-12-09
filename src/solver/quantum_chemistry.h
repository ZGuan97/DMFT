#pragma once
#include "../matrix_types.h"
#include "coulomb_tensor.h"
#include "../para/input.h"
#include "../para/KS_bands.h"
#include "../para/correlated_atoms.h"

#include <complex>
#include <string>
#include <vector>

namespace DMFT
{
    class QuantumChemistry
    {
        public:
        // Hartree inputs; beta in Ha^-1. Spin orbitals: all up, then all down.
        void output(int charge_step, int dmft_step, double mu, input_info& in,
            DFT_output::atoms_info& atom, DFT_output::KS_bands& band,
            const std::vector<std::vector<DFT_plus_DMFT::Matrix>>& Eimp,
            const std::vector<std::vector<std::vector<DFT_plus_DMFT::Matrix>>>& hyb,
            coulomb_tensor& Umat);

        void impurities_solving(int charge_step, int dmft_step,
            DFT_output::atoms_info& atom);

        // Sigma.dat contains one spin block in eV; the returned values are in Hartree.
        void read_self_energy(int charge_step, int dmft_step,
            DFT_output::KS_bands& band, input_info& in,
            DFT_output::atoms_info& atom,
            std::vector<std::vector<std::vector<DFT_plus_DMFT::Matrix>>>& S);

        private:
        std::string qc_exe;

        void read_functions(const std::string& directory, int M, int N,
            std::vector<std::vector<std::complex<double>>>& S);
    };
}
