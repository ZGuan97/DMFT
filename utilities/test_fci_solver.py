"""Tests of utilities/fci_solver.py; no DMFT self-consistency is run."""
from math import comb
from pathlib import Path
import sys
import unittest

import numpy as np

utilities = Path(__file__).resolve().parent
sys.path.insert(0, str(utilities))
from impurity_hamiltonian import build_hamiltonian  # noqa: E402

try:
    from pyscf import fci
    from pyscf.fci import addons
except ImportError:
    fci = None

if fci is not None:
    from fci_solver import solve_impurity, thermal_weights  # noqa: E402


def kanamori_tensor(n_orb, U, J):
    """Same tensor as Kanamori_parameterization::kanamori."""
    L = 2 * n_orb
    tensor = np.zeros((L, L, L, L))
    for a in range(L):
        for b in range(L):
            m, n = a % n_orb, b % n_orb
            same = a // n_orb == b // n_orb
            if a != b:
                tensor[a, b, b, a] = U if m == n else U - (3.0 if same else 2.0) * J
            if m != n and not same:
                tensor[a, b, (b // n_orb) * n_orb + m, (a // n_orb) * n_orb + n] = J
                tensor[a, (b // n_orb) * n_orb + m, b, (a // n_orb) * n_orb + n] = J
    return tensor


def exact_states(h1e, eri, norb):
    """All eigenstates of every electron-number sector."""
    states = []
    for nalpha in range(norb + 1):
        for nbeta in range(norb + 1):
            nelec = (nalpha, nbeta)
            dim = comb(norb, nalpha) * comb(norb, nbeta)
            energies, ci_vectors = fci.direct_spin1.FCI().kernel(
                h1e, eri, norb, nelec, nroots=dim)
            energies = np.atleast_1d(energies)
            if dim == 1:
                ci_vectors = [ci_vectors]
            states += [(float(e), nelec, np.asarray(c))
                       for e, c in zip(energies, ci_vectors)]
    return states


def exact_greens_function(h1e, eri, norb, n_imp, z, beta):
    """Full-spectrum finite-temperature Lehmann Green's function."""
    states = exact_states(h1e, eri, norb)
    weights = thermal_weights(
        np.array([state[0] for state in states]), beta, np.ones(len(states)))
    groups = {}
    for energy, nelec, ci in states:
        groups.setdefault(nelec, []).append((energy, ci.ravel()))

    G = np.zeros((n_imp, z.size), dtype=complex)
    for (energy_a, nelec, ci_a), p in zip(states, weights):
        nalpha, nbeta = nelec
        for ispin, (cre, des) in enumerate(((addons.cre_a, addons.des_a),
                                            (addons.cre_b, addons.des_b))):
            n_up = nalpha if ispin == 0 else nbeta
            for op, step, sign in ((cre, 1, 1.0), (des, -1, -1.0)):
                if not 0 <= n_up + step <= norb:
                    continue
                target = (nalpha + step, nbeta) if ispin == 0 else (nalpha, nbeta + step)
                for m in range(n_imp):
                    b = op(ci_a, norb, nelec, m).ravel()
                    for energy_b, ci_b in groups[target]:
                        G[m] += 0.5 * p * abs(np.vdot(ci_b, b))**2 / (
                            z + sign * (energy_a - energy_b))
    return G


@unittest.skipIf(fci is None, "PySCF is not installed")
class NonInteractingAIMTests(unittest.TestCase):
    def setUp(self):
        self.n_imp = 1
        self.norb = 3
        self.beta = 20.0
        self.h1e, self.eri = build_hamiltonian(
            np.array([[0.3]]), 0.2, np.zeros((2, 2, 2, 2)),
            np.array([[-1.5, 1.2]]), np.array([[0.7, 0.4]]))

    def test_finite_temperature(self):
        result = solve_impurity(self.h1e, self.eri, self.n_imp, self.beta,
                                n_ref=self.norb, delta_n=self.norb, nroots=10)
        z = 1j * (2 * np.arange(6) + 1) * np.pi / self.beta
        np.testing.assert_allclose(result["G"](z), result["G0"](z), atol=1.0e-9)
        np.testing.assert_allclose(result["Sigma"](z), 0.0, atol=1.0e-9)

        eigval, eigvec = np.linalg.eigh(self.h1e)
        fermi = 1.0 / (1.0 + np.exp(self.beta * eigval))
        occupation = 2.0 * np.abs(eigvec[:self.n_imp, :])**2 @ fermi
        np.testing.assert_allclose(result["occupation"], occupation, atol=1.0e-9)
        self.assertAlmostEqual(result["N_average"], 2.0 * float(fermi.sum()), places=9)


@unittest.skipIf(fci is None, "PySCF is not installed")
class HubbardAtomTests(unittest.TestCase):
    def setUp(self):
        self.U = 1.2
        self.beta = 6.0
        self.z = np.concatenate([
            1j * (2 * np.arange(5) + 1) * np.pi / self.beta,
            np.linspace(-3.0, 3.0, 7) + 0.05j,
        ])

    def test_analytic_green_function(self):
        eri = np.zeros((1, 1, 1, 1))
        eri[0, 0, 0, 0] = self.U
        for level in (-0.5 * self.U, -0.35 * self.U):
            h1e = np.array([[level]])
            result = solve_impurity(h1e, eri, 1, self.beta,
                                    n_ref=1, delta_n=1, nroots=10)

            partition = (1.0 + 2.0 * np.exp(-self.beta * level)
                         + np.exp(-self.beta * (2.0 * level + self.U)))
            n = (np.exp(-self.beta * level)
                 + np.exp(-self.beta * (2.0 * level + self.U))) / partition
            G = (1.0 - n) / (self.z - level) + n / (self.z - level - self.U)
            np.testing.assert_allclose(result["G"](self.z)[0], G, atol=1.0e-10)
            np.testing.assert_allclose(result["occupation"][0], 2.0 * n, atol=1.0e-10)
            self.assertAlmostEqual(result["N_average"], 2.0 * n, places=10)

            energy = (2.0 * level * np.exp(-self.beta * level)
                      + (2.0 * level + self.U)
                      * np.exp(-self.beta * (2.0 * level + self.U))) / partition
            self.assertAlmostEqual(result["energy"], energy, places=10)
            self.assertAlmostEqual(
                result["E0"], min(0.0, level, 2.0 * level + self.U), places=12)
            if level == -0.5 * self.U:
                np.testing.assert_allclose(
                    result["Sigma"](self.z)[0],
                    0.5 * self.U + self.U**2 / (4.0 * self.z), atol=1.0e-10)

@unittest.skipIf(fci is None, "PySCF is not installed")
class InteractingAIMTests(unittest.TestCase):
    def setUp(self):
        self.norb = 3
        self.n_imp = 1
        h1e = np.zeros((self.norb, self.norb))
        h1e[0, 0] = -0.15
        h1e[1, 1] = -0.9
        h1e[2, 2] = 0.7
        h1e[0, 1] = h1e[1, 0] = 0.4
        h1e[0, 2] = h1e[2, 0] = 0.25
        eri = np.zeros((self.norb,) * 4)
        eri[0, 0, 0, 0] = 0.7
        self.h1e, self.eri = h1e, eri
        self.beta = 5.0
        self.z = np.concatenate([
            1j * (2 * np.arange(6) + 1) * np.pi / self.beta,
            np.linspace(-2.0, 2.0, 9) + 0.05j,
        ])

    def full_result(self):
        return solve_impurity(self.h1e, self.eri, self.n_imp, self.beta,
                              n_ref=self.norb, delta_n=self.norb,
                              nroots=100, max_iter=100, ghost_weight=0.0)

    def test_lehmann(self):
        result = self.full_result()
        reference = exact_greens_function(
            self.h1e, self.eri, self.norb, self.n_imp, self.z, self.beta)
        np.testing.assert_allclose(result["G"](self.z), reference, atol=1.0e-9)
        Sigma = 1.0 / result["G0"](self.z) - 1.0 / reference
        np.testing.assert_allclose(result["Sigma"](self.z), Sigma, atol=1.0e-8)

        states = exact_states(self.h1e, self.eri, self.norb)
        weights = thermal_weights(
            np.array([state[0] for state in states]), self.beta, np.ones(len(states)))
        occupation = np.zeros(self.n_imp)
        energy = 0.0
        n_average = 0.0
        for (state_energy, nelec, ci), p in zip(states, weights):
            dm_a, dm_b = fci.direct_spin1.make_rdm1s(ci, self.norb, nelec)
            occupation += p * np.diag(dm_a + dm_b)[:self.n_imp]
            energy += p * state_energy
            n_average += p * sum(nelec)
        np.testing.assert_allclose(result["occupation"], occupation, atol=1.0e-9)
        self.assertAlmostEqual(result["energy"], energy, places=9)
        self.assertAlmostEqual(result["N_average"], n_average, places=9)

    def test_thermal_truncation(self):
        result = self.full_result()
        with self.assertWarns(UserWarning):
            truncated = solve_impurity(
                self.h1e, self.eri, self.n_imp, self.beta,
                n_ref=self.norb, delta_n=self.norb, nroots=1)
        self.assertGreater(
            np.max(np.abs(truncated["G"](self.z) - result["G"](self.z))), 1.0e-6)

        with self.assertWarns(UserWarning):
            narrow = solve_impurity(
                self.h1e, self.eri, self.n_imp, self.beta,
                n_ref=self.norb, delta_n=0)
        self.assertGreater(
            np.max(np.abs(narrow["G"](self.z) - result["G"](self.z))), 1.0e-4)


@unittest.skipIf(fci is None, "PySCF is not installed")
class SpinMultiplicityTests(unittest.TestCase):
    def setUp(self):
        self.U = 1.0
        self.n_imp = 2

    def test_degenerate_singlet_triplet(self):
        tensor = kanamori_tensor(self.n_imp, self.U, 0.0)
        h1e, eri = build_hamiltonian(
            np.zeros((self.n_imp, self.n_imp)), 0.0, tensor,
            np.zeros((self.n_imp, 0)), np.zeros((self.n_imp, 0)))
        with self.assertWarns(UserWarning):
            result = solve_impurity(h1e, eri, self.n_imp, 100.0,
                                    n_ref=2, delta_n=0, nroots=10)

        np.testing.assert_allclose(result["state_energies"], eri[0, 0, 0, 0],
                                    atol=1.0e-12)
        np.testing.assert_array_equal(
            np.sort(result["state_multiplicities"]), [1, 1, 1, 3])
        np.testing.assert_allclose(
            np.sort(result["state_weights"]), np.array([1.0, 1.0, 1.0, 3.0]) / 6.0,
            atol=1.0e-12)
        self.assertAlmostEqual(result["N_average"], 2.0, places=12)

    def test_triplet_greens_function(self):
        tensor = kanamori_tensor(self.n_imp, self.U, 0.2)
        h1e, eri = build_hamiltonian(
            -self.U * np.eye(self.n_imp), 0.0, tensor,
            np.zeros((self.n_imp, 0)), np.zeros((self.n_imp, 0)))
        beta = 2000.0
        z = np.array([0.2j, 0.5j, 1.0 + 0.1j, -1.0 + 0.1j])

        with self.assertWarns(UserWarning):
            result = solve_impurity(h1e, eri, self.n_imp, beta,
                                    n_ref=2, delta_n=0, nroots=10)
        ground = np.argmin(result["state_energies"])
        self.assertEqual(result["state_multiplicities"][ground], 3)
        reference = exact_greens_function(h1e, eri, self.n_imp, self.n_imp, z, beta)
        np.testing.assert_allclose(result["G"](z), reference, atol=1.0e-9)
        self.assertAlmostEqual(result["N_average"], 2.0, places=6)


if __name__ == "__main__":
    unittest.main()
