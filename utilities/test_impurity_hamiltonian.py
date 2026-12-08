"""Unit tests of utilities/impurity_hamiltonian.py; no DMFT or QMC run is launched."""
from math import comb
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

utilities = Path(__file__).resolve().parent
sys.path.insert(0, str(utilities))
from bath_fitting import fit_diagonal_hybridization, read_rutgers_delta  # noqa: E402
from impurity_hamiltonian import (  # noqa: E402
    HARTREE_TO_EV,
    build_hamiltonian,
    read_rutgers_local_hamiltonian,
)

try:
    from pyscf import fci
except ImportError:
    fci = None


def kanamori_tensor(n_orb, U, J, full=True):
    """Same tensor as Kanamori_parameterization::kanamori."""
    L = 2 * n_orb
    tensor = np.zeros((L, L, L, L))
    for a in range(L):
        for b in range(L):
            m, n = a % n_orb, b % n_orb
            same_spin = a // n_orb == b // n_orb
            if a != b:
                tensor[a, b, b, a] = U if m == n else U - (3.0 if same_spin else 2.0) * J
            if full and m != n and not same_spin:
                tensor[a, b, (b // n_orb) * n_orb + m, (a // n_orb) * n_orb + n] = J
                tensor[a, (b // n_orb) * n_orb + m, b, (a // n_orb) * n_orb + n] = J
    return tensor


def slater_condon_p_tensor():
    """Two-orbital p-shell Slater-Condon tensor, F0 = 8 eV, F2 = 5 eV.

    Rutgers atomic solver N=2 CIX spectrum at mu = 0: 7, 7, 7, 8.2, 8.2, 9.4 eV.
    """
    values = [
        (0, 0, 0, 0, 8.8), (0, 0, 1, 1, 0.6), (0, 1, 0, 1, 0.6), (0, 1, 1, 0, 7.6),
        (0, 2, 2, 0, 8.8), (0, 2, 3, 1, 0.6), (0, 3, 2, 1, 0.6), (0, 3, 3, 0, 7.6),
        (1, 0, 0, 1, 7.6), (1, 0, 1, 0, 0.6), (1, 1, 0, 0, 0.6), (1, 1, 1, 1, 8.8),
        (1, 2, 2, 1, 7.6), (1, 2, 3, 0, 0.6), (1, 3, 2, 0, 0.6), (1, 3, 3, 1, 8.8),
        (2, 0, 0, 2, 8.8), (2, 0, 1, 3, 0.6), (2, 1, 0, 3, 0.6), (2, 1, 1, 2, 7.6),
        (2, 2, 2, 2, 8.8), (2, 2, 3, 3, 0.6), (2, 3, 2, 3, 0.6), (2, 3, 3, 2, 7.6),
        (3, 0, 0, 3, 7.6), (3, 0, 1, 2, 0.6), (3, 1, 0, 2, 0.6), (3, 1, 1, 3, 8.8),
        (3, 2, 2, 3, 7.6), (3, 2, 3, 2, 0.6), (3, 3, 2, 2, 0.6), (3, 3, 3, 3, 8.8),
    ]
    tensor = np.zeros((4, 4, 4, 4))
    for i, j, k, l, value in values:
        tensor[i, j, k, l] = value
    return tensor


class NonInteractingTests(unittest.TestCase):
    def test_resolvent_impurity_block(self):
        n_imp, n_bath = 2, 3
        eimp = np.array([[0.3, 0.1], [0.1, -0.2]])
        mu = 0.4
        eps = np.array([[-1.5, 0.2, 1.1], [0.7, -0.9, 2.0]])
        V = np.array([[0.4, 0.8, 0.2], [0.6, 0.3, 0.9]])
        U = np.zeros((2 * n_imp, 2 * n_imp, 2 * n_imp, 2 * n_imp))

        h1e, eri = build_hamiltonian(eimp, mu, U, eps, V)
        norb = n_imp * (1 + n_bath)

        expected = np.zeros((norb, norb))
        expected[:n_imp, :n_imp] = (eimp - mu * np.eye(n_imp)) / HARTREE_TO_EV
        expected[n_imp:, n_imp:] = np.diag(eps.ravel()) / HARTREE_TO_EV
        for m in range(n_imp):
            start = n_imp + m * n_bath
            expected[m, start:start + n_bath] = V[m] / HARTREE_TO_EV
            expected[start:start + n_bath, m] = V[m] / HARTREE_TO_EV
        np.testing.assert_allclose(h1e, expected)
        self.assertFalse(np.any(eri))

        z = 0.7 + 2.3j
        delta = np.array([np.sum(V[m]**2 / (z - eps[m])) for m in range(n_imp)])
        h_imp = eimp - mu * np.eye(n_imp)
        expected_imp = np.linalg.inv(z * np.eye(n_imp) - h_imp - np.diag(delta))
        G0 = np.linalg.inv(z * np.eye(norb) - h1e * HARTREE_TO_EV)
        np.testing.assert_allclose(G0[:n_imp, :n_imp], expected_imp)


@unittest.skipIf(fci is None, "PySCF is not installed")
class AtomicLimitTests(unittest.TestCase):
    def test_single_orbital(self):
        eimp = np.array([[1.3]])
        mu = 0.4
        Uval = 2.5
        U = np.zeros((2, 2, 2, 2))
        U[0, 1, 1, 0] = Uval
        U[1, 0, 0, 1] = Uval

        h1e, eri = build_hamiltonian(eimp, mu, U, np.zeros((1, 0)), np.zeros((1, 0)))
        norb = 1
        energy, _ = fci.direct_spin1.kernel(h1e, eri, norb, (0, 0))
        self.assertAlmostEqual(float(energy), 0.0, places=12)
        energy1, _ = fci.direct_spin1.kernel(h1e, eri, norb, (1, 0))
        np.testing.assert_allclose(
            energy1, (eimp[0, 0] - mu) / HARTREE_TO_EV, atol=1.0e-12)
        energy2, _ = fci.direct_spin1.kernel(h1e, eri, norb, (1, 1))
        np.testing.assert_allclose(
            energy2, (2.0 * (eimp[0, 0] - mu) + Uval) / HARTREE_TO_EV, atol=1.0e-12)

    def test_full_kanamori_two_electrons(self):
        n_imp = 2
        Uval, Jval = 6.0, 1.0
        U = kanamori_tensor(n_imp, Uval, Jval)
        h1e, eri = build_hamiltonian(
            np.zeros((n_imp, n_imp)), 0.0, U, np.zeros((n_imp, 0)), np.zeros((n_imp, 0)))

        energies = []
        for nelec in [(2, 0), (1, 1), (0, 2)]:
            na, nb = nelec
            nroots = comb(n_imp, na) * comb(n_imp, nb)
            energy, _ = fci.direct_spin1.kernel(h1e, eri, n_imp, nelec, nroots=nroots)
            energies.extend(np.atleast_1d(energy) * HARTREE_TO_EV)

        expected = [Uval - 3.0 * Jval] * 3 + [Uval - Jval] * 2 + [Uval + Jval]
        np.testing.assert_allclose(np.sort(energies), expected, atol=1.0e-10)

    def test_slater_condon_two_electrons(self):
        n_imp = 2
        U = slater_condon_p_tensor()
        h1e, eri = build_hamiltonian(
            np.zeros((n_imp, n_imp)), 0.0, U, np.zeros((n_imp, 0)), np.zeros((n_imp, 0)))

        energies = []
        for nelec in [(2, 0), (1, 1), (0, 2)]:
            na, nb = nelec
            nroots = comb(n_imp, na) * comb(n_imp, nb)
            energy, _ = fci.direct_spin1.kernel(h1e, eri, n_imp, nelec, nroots=nroots)
            energies.extend(np.atleast_1d(energy) * HARTREE_TO_EV)

        np.testing.assert_allclose(
            np.sort(energies), [7.0, 7.0, 7.0, 8.2, 8.2, 9.4], atol=1.0e-10)


class RutgersOutputTests(unittest.TestCase):
    source = (Path(__file__).resolve().parents[2] / "aims_dmft_example" / "LaTiO3" / "PBE"
              / "DMFT_U6_Tit2g_Op0" / "dmft" / "charge_step1" / "dmft_step30" / "impurity0")

    def setUp(self):
        if not self.source.is_dir():
            self.skipTest(f"Rutgers example not available: {self.source}")
        self.folder = tempfile.TemporaryDirectory()
        self.impurity_dir = Path(self.folder.name) / "impurity0"
        (self.impurity_dir / "bath_fit").mkdir(parents=True)
        for name in ("PARAMS", "ctqmc.cix"):
            shutil.copy(self.source / name, self.impurity_dir / name)
        omega, hyb_func = read_rutgers_delta(self.source / "delta.dat")
        fit = fit_diagonal_hybridization(
            omega, hyb_func, 4, spin_mode="shared", omega_max=20.0)
        np.savez(self.impurity_dir / "bath_fit" / "bath.npz", eps=fit.eps, V=fit.V,
                 spin_mode=fit.spin_mode, n_orb=fit.n_orb, n_bath=fit.n_bath)

    def tearDown(self):
        self.folder.cleanup()

    def test_cli_writes_hamiltonian(self):
        output = Path(self.folder.name) / "hamiltonian.npz"
        completed = subprocess.run(
            [sys.executable, str(utilities / "impurity_hamiltonian.py"),
             str(self.impurity_dir), "--interaction-type", "2", "--output", str(output)],
            capture_output=True, text=True)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertTrue(output.is_file())

        data = np.load(output)
        self.assertEqual(data["h1e"].shape, (15, 15))
        self.assertEqual(data["eri"].shape, (15, 15, 15, 15))
        self.assertEqual(int(data["norb"]), 15)
        self.assertEqual(int(data["n_imp"]), 3)
        self.assertEqual(int(data["n_bath"]), 4)
        self.assertEqual(str(data["energy_unit"]), "Hartree")
        np.testing.assert_allclose(data["h1e"], data["h1e"].T)

    def test_density_density_is_rejected(self):
        with self.assertRaises(ValueError):
            read_rutgers_local_hamiltonian(self.impurity_dir, 1)

    @unittest.skipIf(fci is None, "PySCF is not installed")
    def test_hamiltonian_is_accepted_by_pyscf(self):
        eimp, mu, U, eps, V = read_rutgers_local_hamiltonian(self.impurity_dir, 2)
        h1e, eri = build_hamiltonian(eimp, mu, U, eps, V)
        n_imp, n_bath = eps.shape
        norb = n_imp * (1 + n_bath)
        energy, _ = fci.direct_spin1.kernel(h1e, eri, norb, (1, 1))
        self.assertTrue(np.isfinite(energy))


if __name__ == "__main__":
    unittest.main()
