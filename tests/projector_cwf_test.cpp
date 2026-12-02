#include "../src/solver/math_zone.h"
#include "../src/constants.h"

#include <Eigen/Dense>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
    void check(const bool condition, const std::string& message)
    {
        if(!condition)
            throw std::runtime_error(message);
    }

    template <typename Function>
    void expect_throw(Function function, const std::string& message)
    {
        try
        {
            function();
        }
        catch(const std::runtime_error&)
        {
            return;
        }
        throw std::runtime_error(message);
    }
}

int main()
{
    const double eV = GLC::Hartree_to_eV;
    const std::vector<double> energies{
        -2.0/eV, -0.2/eV, 0.0, 0.4/eV, 2.0/eV};
    const Eigen::VectorXd weights = DFT_plus_DMFT::compute_cwf_weights(
        energies, 0.0, -1.0, 1.0, 0.1);

    check(weights.size() == static_cast<Eigen::Index>(energies.size()),
          "CWF weight count");
    check(weights[0] < 1.0e-4 && weights[4] < 1.0e-4,
          "CWF weights vanish outside the window");
    check(weights[2] > 0.99, "CWF weight at the Fermi level");
    check(weights[1] > weights[3], "CWF lower-window weight ordering");
    check(weights.maxCoeff() > 0.0, "CWF window contains usable states");

    expect_throw(
        [&] { DFT_plus_DMFT::compute_cwf_weights({}, 0.0, -1.0, 1.0, 0.1); },
        "empty CWF energy list must fail");
    expect_throw(
        [&] { DFT_plus_DMFT::compute_cwf_weights(energies, 0.0, 1.0, -1.0, 0.1); },
        "reversed CWF window must fail");
    expect_throw(
        [&] { DFT_plus_DMFT::compute_cwf_weights(energies, 0.0, -1.0, 1.0, 0.0); },
        "nonpositive CWF temperature must fail");

    const std::vector<double> outside{10.0/eV, 11.0/eV, 12.0/eV};
    const Eigen::VectorXd outside_weights = DFT_plus_DMFT::compute_cwf_weights(
        outside, 0.0, -1.0, 1.0, 0.1);
    check(outside_weights.maxCoeff() == 0.0,
          "CWF window with no usable states must be detectable");

    std::cout << "projector CWF tests passed\n";
    return 0;
}
