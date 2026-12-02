#include "../src/para/overlap_matrix_abacus.h"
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
using DFT_output::abacus::overlap_matrix;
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
    char path[] = "/tmp/dmft-projector-overlap-XXXXXX";
    const char* directory = mkdtemp(path);
    if(directory == nullptr)
        return 1;

    const std::string root(directory);
    {
        std::ofstream kpoints(root + "/k_vector.dat");
        kpoints << "1\n0 0.25 0 0\n";
    }
    {
        std::ofstream csr(root + "/SR.csr");
        csr << "MATRIX 4\nCELLS 2\n"
            << "0.0 0.0 0.0 16\n"
            << "2.0 0.1 0.2 0.3 "
               "0.1 1.5 -0.2 0.4 "
               "0.2 -0.2 1.2 0.5 "
               "0.3 0.4 0.5 1.8\n"
            << "0 1 2 3 0 1 2 3 0 1 2 3 0 1 2 3\n"
            << "0 4 8 12 16\n"
            << "1.0 0.0 0.0 16\n"
            << "0.1 0.0 0.0 0.0 "
               "0.0 0.1 0.0 0.0 "
               "0.0 0.0 0.1 0.0 "
               "0.0 0.0 0.0 0.1\n"
            << "0 1 2 3 0 1 2 3 0 1 2 3 0 1 2 3\n"
            << "0 4 8 12 16\n";
    }

    GLV::ofs_debug.open(root + "/debug.log");
    overlap_matrix overlap(root);
    check(overlap.basis_n() == 4, "ABACUS basis dimension accessor");
    const std::vector<int> indices{3, 1};
    overlap.evaluate_ovlp_k(0, indices);

    const Matrix& columns = overlap.ovlp_mat();
    const Matrix& local = overlap.local_ovlp();
    check(columns.rows() == 4 && columns.cols() == 2,
          "ABACUS overlap column shape");
    check(local.rows() == 2 && local.cols() == 2,
          "ABACUS local overlap shape");

    const Complex expected[8] = {
        0.3, 0.1,
        0.4, Complex(1.5, -0.1),
        0.5, -0.2,
        Complex(1.8, -0.1), 0.4
    };
    for(int row = 0; row < 4; ++row)
    {
        for(int col = 0; col < 2; ++col)
        {
            check(std::abs(columns(row, col) - expected[2*row + col]) < 1.0e-14,
                  "ABACUS overlap preserves reordered noncontiguous indices");
        }
    }

    check(std::abs(local(0, 0) - Complex(1.8, -0.1)) < 1.0e-14 &&
          std::abs(local(0, 1) - 0.4) < 1.0e-14 &&
          std::abs(local(1, 0) - 0.4) < 1.0e-14 &&
          std::abs(local(1, 1) - Complex(1.5, -0.1)) < 1.0e-14,
          "ABACUS local overlap follows projection-space ordering");

    overlap.evaluate_ovlp_k(0, indices);
    check(std::abs(columns(0, 0) - 0.3) < 1.0e-14 &&
          std::abs(local(0, 1) - 0.4) < 1.0e-14,
          "repeated ABACUS evaluation with unchanged indices remains valid");

    const std::vector<int> switched{1, 3};
    overlap.evaluate_ovlp_k(0, switched);
    check(std::abs(columns(0, 0) - 0.1) < 1.0e-14 &&
          std::abs(columns(0, 1) - 0.3) < 1.0e-14 &&
          std::abs(local(0, 0) - Complex(1.5, -0.1)) < 1.0e-14,
          "ABACUS basis indices update when the ordering changes");

    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(0, {}); },
        "empty ABACUS basis list must fail");
    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(0, {1, 1}); },
        "duplicate ABACUS basis indices must fail");
    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(0, {0, 4}); },
        "out-of-range ABACUS basis index must fail");
    expect_invalid_argument(
        [&] { overlap.evaluate_ovlp_k(1, indices); },
        "out-of-range ABACUS k point must fail");

    GLV::ofs_debug.close();
    std::remove((root + "/k_vector.dat").c_str());
    std::remove((root + "/SR.csr").c_str());
    std::remove((root + "/debug.log").c_str());
    rmdir(directory);

    std::cout << "projector overlap tests passed\n";
    return 0;
}
