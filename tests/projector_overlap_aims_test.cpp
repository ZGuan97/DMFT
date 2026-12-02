#include "../src/para/overlap_matrix_aims.h"
#include "../src/global_variables.h"

#include <Eigen/Dense>

#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

using DFT_plus_DMFT::Matrix;
using Complex = std::complex<double>;

namespace
{
    void check(const bool condition, const std::string& message)
    {
        if(!condition)
            throw std::runtime_error(message);
    }

    template <typename Function>
    void expect_invalid_argument(Function function, const std::string& message)
    {
        try
        {
            function();
        }
        catch(const std::invalid_argument&)
        {
            return;
        }
        throw std::runtime_error(message);
    }
}

int main()
{
    char path[] = "/tmp/dmft-projector-overlap-aims-XXXXXX";
    const char* directory = mkdtemp(path);
    if(directory == nullptr)
        return 1;
    const std::string root(directory);

    {
        std::ofstream f(root + "/k_phase.dat");
        f << "2 2\n"
          << "0 0 1.0 0.0\n"
          << "0 1 0.0 -1.0\n"
          << "1 0 0.0 0.0\n"
          << "1 1 0.0 0.0\n";
    }
    {
        std::ofstream f(root + "/index_hamiltonian.dat");
        f << "0 0 2\n"
          << "0 0 0 0\n"
          << "0 0 1 1\n"
          << "1 0 0 0\n"
          << "1 0 1 1\n"
          << "0 1 0 -1\n"
          << "0 1 1 -1\n"
          << "1 1 0 -1\n"
          << "1 1 1 -1\n";
    }
    {
        std::ofstream f(root + "/colum_index_hamiltonian.dat");
        f << "2\n0 0\n1 1\n";
    }
    {
        std::ofstream f(root + "/overlap_matrix.dat");
        f << "2\n0 1.0\n1 1.0\n";
    }

    GLV::ofs_debug.open(root + "/debug.log");
    DFT_output::aims::overlap_matrix overlap;
    overlap.read(root);
    check(overlap.nbasis() == 2, "FHI-aims basis dimension accessor");

    overlap.evaluate_ovlp_k(0, {1, 0});
    const Matrix& columns = overlap.ovlp_mat();
    const Matrix& local = overlap.local_ovlp();
    check(columns.rows() == 2 && columns.cols() == 2, "FHI-aims overlap column shape");
    check(std::abs(columns(0, 0)) < 1.0e-14 &&
          std::abs(columns(1, 0) - 1.0) < 1.0e-14 &&
          std::abs(columns(0, 1) - 1.0) < 1.0e-14 &&
          std::abs(columns(1, 1)) < 1.0e-14,
          "FHI-aims overlap preserves reordered noncontiguous indices");
    check(std::abs(local(0, 0) - 1.0) < 1.0e-14 &&
          std::abs(local(1, 1) - 1.0) < 1.0e-14 &&
          std::abs(local(0, 1)) < 1.0e-14,
          "FHI-aims local overlap follows projection-space ordering");

    overlap.evaluate_ovlp_k(1, {0, 1});
    const Complex phase(0.0, -1.0);
    check(std::abs(columns(0, 0) - phase) < 1.0e-14 &&
          std::abs(columns(1, 1) - phase) < 1.0e-14 &&
          std::abs(columns(0, 1)) < 1.0e-14 &&
          std::abs(local(0, 0) - phase) < 1.0e-14,
          "FHI-aims overlap applies the stored Bloch phase");

    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(0, {}); },
        "empty FHI-aims basis list must fail");
    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(0, {1, 1}); },
        "duplicate FHI-aims basis indices must fail");
    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(0, {0, 2}); },
        "out-of-range FHI-aims basis index must fail");
    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(2, {0, 1}); },
        "out-of-range FHI-aims k point must fail");

    GLV::ofs_debug.close();
    std::remove((root + "/k_phase.dat").c_str());
    std::remove((root + "/index_hamiltonian.dat").c_str());
    std::remove((root + "/colum_index_hamiltonian.dat").c_str());
    std::remove((root + "/overlap_matrix.dat").c_str());
    std::remove((root + "/debug.log").c_str());
    rmdir(directory);

    std::cout << "projector FHI-aims overlap tests passed\n";
    return 0;
}