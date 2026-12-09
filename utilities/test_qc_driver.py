"""Tests of bin/dmft_qc_solver.py; no DMFT self-consistency is run."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

UTILITIES = Path(__file__).resolve().parent
ROOT = UTILITIES.parent
DRIVER = ROOT / "bin" / "dmft_qc_solver.py"
sys.path.insert(0, str(UTILITIES))
from impurity_hamiltonian import HARTREE_TO_EV, build_hamiltonian  # noqa: E402

try:
    from fci_solver import solve_impurity
except ImportError:
    solve_impurity = None

try:
    from pyscf import csf_fci
except ImportError:
    csf_fci = None


def kanamori_tensor(n_orb, U, J=0.0):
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


def write_input(directory, eimp, mu, U, eps, V, beta, n_bath, n_nominal,
                delta_n=3, nroots=10, max_iter=100, omega_max=None, n_freq=40,
                qc_solver="det_fci", max_space=0):
    omega = (2 * np.arange(n_freq) + 1) * np.pi / beta
    hyb = np.sum(V[None, :]**2 / (1j * omega[:, None] - eps[None, :]), axis=1)
    data = {
        "n_imp": int(np.size(eimp, 0)),
        "nspin": 1,
        "beta": beta,
        "mu": mu,
        "omega": omega.tolist(),
        "eimp": np.asarray(eimp, dtype=float).tolist(),
        "hyb_real": [hyb.real.tolist()],
        "hyb_imag": [hyb.imag.tolist()],
        "U": np.asarray(U, dtype=float).tolist(),
        "qc_solver": qc_solver,
        "qc_n_bath": n_bath,
        "qc_n_nominal": n_nominal,
        "qc_delta_n": delta_n,
        "qc_nroots": nroots,
        "qc_max_iter": max_iter,
        "qc_max_space": max_space,
        "qc_omega_max": omega_max,
        "energy_unit": "eV",
    }
    with open(Path(directory) / "input.json", "w") as handle:
        json.dump(data, handle)
    return omega, hyb


def read_complex_table(filename):
    raw = np.loadtxt(filename, ndmin=2)
    return raw[:, 0], raw[:, 1::2] + 1j * raw[:, 2::2]


def run_driver(directory):
    return subprocess.run([sys.executable, str(DRIVER), "input.json"],
                          cwd=directory, capture_output=True, text=True)


@unittest.skipIf(solve_impurity is None, "PySCF is not installed")
class DriverTests(unittest.TestCase):
    def test_noninteracting_aim_has_zero_sigma(self):
        with tempfile.TemporaryDirectory() as directory:
            eimp = np.array([[0.3]])
            U = np.zeros((2, 2, 2, 2))
            omega, hyb = write_input(directory, eimp, 0.1, U,
                                     np.array([-1.0, 0.7]), np.array([0.8, 0.45]),
                                     beta=20.0, n_bath=1, n_nominal=1,
                                     delta_n=3, nroots=10)
            self.assertAlmostEqual(20.0 * omega[0], np.pi)
            completed = run_driver(directory)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            frequencies, sigma = read_complex_table(Path(directory) / "Sigma.dat")
            np.testing.assert_allclose(frequencies, omega)
            np.testing.assert_allclose(sigma, 0.0, atol=1.0e-8)

            with np.load(Path(directory) / "bath.npz") as bath:
                eps = bath["eps"][0]
                V = bath["V"][0]
                delta_fit = bath["delta_fit"][0]
            # One fitted pole cannot reproduce the two-pole input.
            self.assertEqual(eps.shape, (1, 1))
            self.assertGreater(np.max(np.abs(delta_fit - hyb)), 1.0e-3)

    def test_interacting_aim_matches_direct_fci(self):
        with tempfile.TemporaryDirectory() as directory:
            eimp = np.array([[0.2]])
            eps = np.array([-0.5])
            V = np.array([0.6])
            U = kanamori_tensor(1, 1.5)
            beta = 10.0
            omega, _ = write_input(directory, eimp, 0.0, U, eps, V, beta,
                                   n_bath=1, n_nominal=1, delta_n=3,
                                   nroots=10, omega_max=None)
            completed = run_driver(directory)
            self.assertEqual(completed.returncode, 0, completed.stderr)

            with np.load(Path(directory) / "bath.npz") as bath:
                eps_fit = bath["eps"][0]
                V_fit = bath["V"][0]
            with np.load(Path(directory) / "hamiltonian.npz") as hamiltonian:
                h1e = hamiltonian["h1e"]
                eri = hamiltonian["eri"]
                n_ref = int(hamiltonian["n_ref"])
                self.assertEqual(n_ref, 1 + 2 * np.count_nonzero(eps_fit < 0))

            direct = solve_impurity(h1e, eri, 1, beta=beta * HARTREE_TO_EV,
                                    n_ref=n_ref, delta_n=3, nroots=10, max_iter=100)
            z = 1j * omega / HARTREE_TO_EV
            sigma_direct = direct["Sigma"](z) * HARTREE_TO_EV
            G_direct = direct["G"](z) / HARTREE_TO_EV

            _, sigma = read_complex_table(Path(directory) / "Sigma.dat")
            _, G = read_complex_table(Path(directory) / "Gw.out")
            np.testing.assert_allclose(sigma.T, sigma_direct, atol=1.0e-10)
            np.testing.assert_allclose(G.T, G_direct, atol=1.0e-10)

            log = (Path(directory) / "solver.log").read_text()
            self.assertIn("N_average", log)
            self.assertIn("state energies", log)

    @unittest.skipIf(csf_fci is None, "pyscf-forge CSF FCI is not installed")
    def test_csf_fci_matches_direct_fci(self):
        with tempfile.TemporaryDirectory() as directory:
            eimp = np.array([[0.2]])
            eps = np.array([-0.5])
            V = np.array([0.6])
            U = kanamori_tensor(1, 1.5)
            beta = 10.0
            omega, _ = write_input(directory, eimp, 0.0, U, eps, V, beta,
                                   n_bath=1, n_nominal=1, delta_n=3,
                                   nroots=6, max_space=200, qc_solver="csf_fci")
            completed = run_driver(directory)
            self.assertEqual(completed.returncode, 0, completed.stderr)

            with np.load(Path(directory) / "bath.npz") as bath:
                eps_fit = bath["eps"][0]
                V_fit = bath["V"][0]
            with np.load(Path(directory) / "hamiltonian.npz") as hamiltonian:
                h1e = hamiltonian["h1e"]
                eri = hamiltonian["eri"]
                n_ref = int(hamiltonian["n_ref"])
            direct = solve_impurity(h1e, eri, 1, beta=beta * HARTREE_TO_EV,
                                    n_ref=n_ref, delta_n=3, nroots=6, max_iter=100,
                                    max_space=200, solver="det_fci")
            z = 1j * omega / HARTREE_TO_EV
            sigma_direct = direct["Sigma"](z) * HARTREE_TO_EV
            G_direct = direct["G"](z) / HARTREE_TO_EV

            _, sigma = read_complex_table(Path(directory) / "Sigma.dat")
            _, G = read_complex_table(Path(directory) / "Gw.out")
            np.testing.assert_allclose(sigma.T, sigma_direct, atol=1.0e-8)
            np.testing.assert_allclose(G.T, G_direct, atol=1.0e-8)

    def test_stale_sigma_is_removed_on_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            Path(directory, "Sigma.dat").write_text("1.0 0.0 0.0\n")
            Path(directory, "input.json").write_text("{}\n")
            completed = run_driver(directory)
            self.assertNotEqual(completed.returncode, 0)
            self.assertFalse(Path(directory, "Sigma.dat").exists())
            self.assertTrue(Path(directory, "solver.log").exists())


if __name__ == "__main__":
    unittest.main()
