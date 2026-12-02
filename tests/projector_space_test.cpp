#include "../src/solver/projector.h"
#include "../src/global_variables.h"
#include "../src/para/input.h"

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include <sys/stat.h>
#include <unistd.h>

namespace
{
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
    char path[] = "/tmp/dmft-projector-space-XXXXXX";
    const char* directory = mkdtemp(path);
    if(directory == nullptr)
        return 1;
    if(chdir(directory) != 0)
        return 1;
    mkdir("dft", 0700);
    mkdir("dft/outputs_to_DMFT", 0700);

    {
        std::ofstream input("DMFT.in");
        input << "local_symmetry 0\n";
    }
    {
        std::ofstream symmetry("dft/outputs_to_DMFT/symmetry.dat");
        symmetry << "1\n1\n0 0\n";
    }
    {
        std::ofstream atoms("dft/outputs_to_DMFT/correlated_atoms.info");
        atoms << "atom 0\nangular_moment 1\n8 1 1\n"
              << "-1 0\n0 1\n1 2\n";
    }

    GLV::ofs_debug.open("debug.log");
    DMFT::input_info input;
    DFT_output::atoms_info atom;
    atom.read(input);

    DFT_plus_DMFT::ProjectionSpace space;
    space.basis_indices = {0, 1, 2};
    space.correlated_columns = {0, 1, 2};
    DFT_plus_DMFT::validate_projection_space(space, 3, 6, atom);

    space.basis_indices = {5, 1, 3, 0, 2, 4};
    space.correlated_columns = {3, 1, 4};
    DFT_plus_DMFT::validate_projection_space(space, 3, 6, atom);

    expect_invalid_argument(
        [&] {
            auto invalid = space;
            invalid.basis_indices[1] = 5;
            DFT_plus_DMFT::validate_projection_space(invalid, 3, 6, atom);
        },
        "duplicate projection basis index must fail");
    expect_invalid_argument(
        [&] {
            auto invalid = space;
            invalid.basis_indices[0] = 6;
            DFT_plus_DMFT::validate_projection_space(invalid, 3, 6, atom);
        },
        "out-of-range projection basis index must fail");
    expect_invalid_argument(
        [&] {
            auto invalid = space;
            invalid.correlated_columns[1] = 3;
            DFT_plus_DMFT::validate_projection_space(invalid, 3, 6, atom);
        },
        "duplicate correlated column must fail");
    expect_invalid_argument(
        [&] {
            auto invalid = space;
            invalid.correlated_columns = {3, 4, 1};
            DFT_plus_DMFT::validate_projection_space(invalid, 3, 6, atom);
        },
        "correlated column must preserve the atoms_info NAO mapping");

    GLV::ofs_debug.close();
    std::remove("DMFT.in");
    std::remove("dft/outputs_to_DMFT/symmetry.dat");
    std::remove("dft/outputs_to_DMFT/correlated_atoms.info");
    std::remove("debug.log");
    rmdir("dft/outputs_to_DMFT");
    rmdir("dft");
    rmdir(directory);

    std::cout << "projector space tests passed\n";
    return 0;
}
