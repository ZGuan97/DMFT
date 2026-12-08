"""Unit tests of utilities/bath_fitting.py; no DMFT or QMC run is launched."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest
import numpy as np

utilities = Path(__file__).resolve().parent
sys.path.insert(0, str(utilities))
from bath_fitting import (  # noqa: E402
    _relative_error,
    evaluate_hybridization,
    fit_diagonal_hybridization,
    fit_hybridization,
    read_rutgers_delta,
    write_rutgers_delta,
)

BETA = 10.0
N_FREQ = 60


def matsubara_mesh(n_freq=N_FREQ, beta=BETA):
    return (2 * np.arange(n_freq) + 1) * np.pi / beta


def write_delta(path, omega, hyb_func):
    write_rutgers_delta(path, omega, hyb_func)


class RutgersDeltaReaderTests(unittest.TestCase):
    def test_orbital_spin_and_mesh_ordering(self):
        omega = matsubara_mesh()
        n_orb = 3
        hyb_func = np.zeros((2, n_orb, omega.size), dtype=complex)
        for ispin in range(2):
            for iorb in range(n_orb):
                hyb_func[ispin, iorb] = -(1.0 + ispin) - 1j * (1.0 + iorb)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "delta.dat"
            write_delta(path, omega, hyb_func)
            read_omega, read_hyb_func = read_rutgers_delta(path)
        self.assertEqual(read_omega.shape, (N_FREQ,))
        self.assertEqual(read_hyb_func.shape, (2, 3, N_FREQ))
        self.assertEqual(read_hyb_func.dtype, np.complex128)
        np.testing.assert_allclose(read_omega, omega, rtol=0.0, atol=1.0e-12)
        np.testing.assert_allclose(read_hyb_func, hyb_func, rtol=0.0, atol=1.0e-12)
        np.testing.assert_allclose(
            read_omega, (2 * np.arange(N_FREQ) + 1) * np.pi / BETA, rtol=1.0e-12)
        self.assertAlmostEqual(np.pi / read_omega[0], BETA)

    def test_single_row_keeps_two_dimensions(self):
        omega = matsubara_mesh(1)
        hyb_func = np.zeros((2, 2, 1), dtype=complex)
        hyb_func[0, 0, 0] = -0.5 - 1.0j
        hyb_func[1, 1, 0] = -1.5 - 2.0j
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "delta.dat"
            write_delta(path, omega, hyb_func)
            read_omega, read_hyb_func = read_rutgers_delta(path)
        self.assertEqual(read_omega.shape, (1,))
        self.assertEqual(read_hyb_func.shape, (2, 2, 1))
        np.testing.assert_allclose(read_hyb_func, hyb_func, rtol=0.0, atol=1.0e-12)


class SingleChannelFitTests(unittest.TestCase):
    def test_exact_one_pole(self):
        omega = matsubara_mesh()
        eps = np.array([0.7])
        V = np.array([1.2])
        hyb_func = evaluate_hybridization(1j * omega, eps, V)
        result = fit_hybridization(omega, hyb_func, 1)
        self.assertTrue(result.success)
        self.assertLess(result.weighted_relative_error, 1.0e-6)
        np.testing.assert_allclose(result.hyb_func_fit, hyb_func, rtol=1.0e-6)
        self.assertEqual(result.eps.shape, (1,))
        self.assertEqual(result.V.shape, (1,))

    def test_multi_pole(self):
        omega = matsubara_mesh()
        eps = np.array([-3.0, -0.5, 0.8, 2.5])
        V = np.array([0.7, 0.4, 0.6, 0.9])
        hyb_func = evaluate_hybridization(1j * omega, eps, V)
        result = fit_hybridization(omega, hyb_func, 4)
        self.assertTrue(result.success)
        self.assertLess(result.weighted_relative_error, 1.0e-6)
        self.assertLess(result.relative_error_full, 1.0e-6)
        self.assertLess(result.low_frequency_error, 1.0e-6)
        np.testing.assert_allclose(result.hyb_func_fit, hyb_func, rtol=1.0e-5)
        self.assertTrue(np.all(np.diff(result.eps) > 0.0))
        self.assertTrue(np.all(result.V >= 0.0))
        self.assertLess(result.moment_error, 1.0e-2)

    def test_relative_error_with_zero_target(self):
        target = np.zeros(3)
        self.assertEqual(_relative_error(np.zeros(3), target), 0.0)
        self.assertEqual(_relative_error(np.full(3, 1.0e-9), target), 0.0)
        self.assertEqual(_relative_error(np.ones(3), target), float("inf"))
        self.assertEqual(_relative_error(np.array([1.0e-8]), np.array([1.0e-13])), 0.0)


class MultiOrbitalFitTests(unittest.TestCase):
    def build_delta(self, omega):
        poles = [
            (np.array([-1.0, 1.5]), np.array([0.8, 0.5])),
            (np.array([-2.5, 0.2, 3.0]), np.array([0.6, 0.9, 0.4])),
            (np.array([0.5]), np.array([1.1])),
        ]
        hyb_func = np.zeros((2, len(poles), omega.size), dtype=complex)
        for iorb, (eps, V) in enumerate(poles):
            hyb_func[0, iorb] = evaluate_hybridization(1j * omega, eps, V)
            hyb_func[1, iorb] = evaluate_hybridization(1j * omega, eps, 1.2 * V)
        return hyb_func

    def test_channels_are_independent(self):
        omega = matsubara_mesh()
        hyb_func = self.build_delta(omega)
        fit = fit_diagonal_hybridization(omega, hyb_func, 3)
        self.assertTrue(fit.success)
        self.assertEqual(fit.eps.shape, (2, 3, 3))
        self.assertEqual(fit.V.shape, (2, 3, 3))
        self.assertEqual(fit.hyb_func_fit.shape, (2, 3, omega.size))
        expected_error = (np.linalg.norm(fit.hyb_func_fit - hyb_func)
                          / np.linalg.norm(hyb_func))
        self.assertAlmostEqual(fit.relative_error, expected_error)
        for ispin in range(2):
            for iorb in range(3):
                channel = fit.channels[ispin][iorb]
                self.assertLess(channel.relative_error_full, 1.0e-5)
                np.testing.assert_allclose(
                    fit.hyb_func_fit[ispin, iorb], hyb_func[ispin, iorb], rtol=1.0e-4)

    def test_shared_spin_mode(self):
        omega = matsubara_mesh()
        hyb_func = self.build_delta(omega)
        degenerate = np.stack([hyb_func[0], hyb_func[0]])
        fit = fit_diagonal_hybridization(omega, degenerate, 4, spin_mode="shared")
        self.assertTrue(fit.success)
        self.assertEqual(fit.eps.shape, (2, 3, 4))
        np.testing.assert_array_equal(fit.eps[0], fit.eps[1])
        np.testing.assert_array_equal(fit.V[0], fit.V[1])
        np.testing.assert_array_equal(fit.hyb_func_fit[0], fit.hyb_func_fit[1])
        for iorb in range(3):
            self.assertIs(fit.channels[1][iorb], fit.channels[0][iorb])

    def test_shared_spin_mode_rejects_different_blocks(self):
        omega = matsubara_mesh()
        hyb_func = self.build_delta(omega)
        with self.assertRaises(ValueError):
            fit_diagonal_hybridization(omega, hyb_func, 3, spin_mode="shared")

    def test_separate_spin_mode(self):
        omega = matsubara_mesh()
        hyb_func = self.build_delta(omega)
        fit = fit_diagonal_hybridization(omega, hyb_func, 3, spin_mode="separate")
        self.assertTrue(fit.success)
        self.assertFalse(np.allclose(fit.V[0], fit.V[1]))
        for iorb in range(3):
            self.assertIsNot(fit.channels[1][iorb], fit.channels[0][iorb])


class CausalityTests(unittest.TestCase):
    def test_fit_is_causal_and_reproduces_first_moment(self):
        omega = matsubara_mesh()
        eps = np.array([-3.0, -0.5, 0.8, 2.5])
        V = np.array([0.7, 0.4, 0.6, 0.9])
        hyb_func = evaluate_hybridization(1j * omega, eps, V)
        result = fit_hybridization(omega, hyb_func, 4)
        self.assertTrue(np.all(result.hyb_func_fit.imag <= 0.0))
        self.assertTrue(np.all(result.V >= 0.0))
        z = 1.0e7 * (1.0 + 1.0j)
        moment = z * evaluate_hybridization(np.array([z]), result.eps, result.V)[0]
        self.assertAlmostEqual(moment.real, np.sum(result.V**2), places=5)
        self.assertAlmostEqual(moment.imag, 0.0, places=5)

    def test_non_causal_input_is_rejected(self):
        omega = matsubara_mesh()
        hyb_func = evaluate_hybridization(1j * omega, np.array([0.5]), np.array([1.0]))
        hyb_func = hyb_func.conjugate()
        with self.assertRaises(ValueError):
            fit_hybridization(omega, hyb_func, 2)


class WarmStartAndCutoffTests(unittest.TestCase):
    def test_warm_start(self):
        omega = matsubara_mesh()
        eps = np.array([-2.0, 0.4, 1.8])
        V = np.array([0.5, 0.9, 0.7])
        hyb_func = evaluate_hybridization(1j * omega, eps, V)
        result = fit_hybridization(omega, hyb_func, 3, eps_init=eps, V_init=V)
        self.assertTrue(result.success)
        self.assertLess(result.relative_error_full, 1.0e-6)
        np.testing.assert_allclose(result.eps, eps, rtol=1.0e-5)
        np.testing.assert_allclose(result.V, V, rtol=1.0e-5)

    def test_omega_max_only_limits_the_fit_window(self):
        omega = matsubara_mesh()
        eps = np.array([-3.0, -0.5, 0.8, 2.5])
        V = np.array([0.7, 0.4, 0.6, 0.9])
        hyb_func = evaluate_hybridization(1j * omega, eps, V)
        result = fit_hybridization(omega, hyb_func, 4, omega_max=10.0)
        self.assertTrue(result.success)
        self.assertEqual(result.hyb_func_fit.shape, omega.shape)
        np.testing.assert_allclose(
            result.hyb_func_fit,
            evaluate_hybridization(1j * omega, result.eps, result.V))
        self.assertLess(result.relative_error_full, 1.0e-4)


class CommandLineTests(unittest.TestCase):
    def test_cli_writes_consistent_outputs(self):
        omega = matsubara_mesh()
        eps = np.array([-1.5, 0.3, 2.0])
        V = np.array([0.6, 0.8, 0.5])
        hyb_func = np.zeros((2, 2, omega.size), dtype=complex)
        hyb_func[0, 0] = evaluate_hybridization(1j * omega, eps, V)
        hyb_func[0, 1] = evaluate_hybridization(1j * omega, eps[::-1], V)
        hyb_func[1] = hyb_func[0]
        script = utilities / "bath_fitting.py"
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            delta_file = root / "delta.dat"
            write_delta(delta_file, omega, hyb_func)
            completed = subprocess.run(
                [sys.executable, str(script), str(delta_file), "--n-bath", "3",
                 "--spin-mode", "shared", "--weight-power", "1",
                 "--omega-max", "20", "--energy-scale", "5"],
                capture_output=True, text=True)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            output_dir = root / "bath_fit"
            self.assertTrue((output_dir / "bath.npz").is_file())
            self.assertTrue((output_dir / "delta_fit.dat").is_file())
            self.assertTrue((output_dir / "fit_report.json").is_file())
            self.assertTrue(delta_file.is_file())

            bath = np.load(output_dir / "bath.npz")
            self.assertEqual(bath["eps"].shape, (2, 2, 3))
            self.assertEqual(bath["V"].shape, (2, 2, 3))
            self.assertEqual(str(bath["energy_unit"]), "eV")
            self.assertEqual(str(bath["spin_mode"]), "shared")
            self.assertEqual(int(bath["n_orb"]), 2)
            self.assertEqual(int(bath["n_bath"]), 3)
            self.assertAlmostEqual(float(bath["beta"]), BETA)
            np.testing.assert_allclose(bath["omega"], omega, rtol=0.0, atol=1.0e-12)

            read_omega, read_fit = read_rutgers_delta(output_dir / "delta_fit.dat")
            np.testing.assert_allclose(read_omega, omega, rtol=0.0, atol=1.0e-12)
            np.testing.assert_allclose(
                read_fit, bath["delta_fit"], rtol=0.0, atol=1.0e-12)
            np.testing.assert_allclose(
                bath["delta_fit"], hyb_func, rtol=1.0e-4, atol=1.0e-8)

            report = json.loads((output_dir / "fit_report.json").read_text())
            self.assertTrue(report["all_success"])
            self.assertEqual(report["spin_mode"], "shared")
            self.assertEqual(report["n_bath"], 3)
            self.assertEqual(report["omega_max"], 20.0)
            self.assertEqual(len(report["channels"]), 4)
            self.assertGreaterEqual(report["wall_time_seconds"], 0.0)
            expected_error = (np.linalg.norm(bath["delta_fit"] - hyb_func)
                              / np.linalg.norm(hyb_func))
            self.assertAlmostEqual(report["relative_error"], expected_error)
            self.assertIn("overall relative error", completed.stdout)
            self.assertGreater(report["channels"][0]["n_evaluations"], 0)
            self.assertNotIn("relative_error", report["channels"][0])

    def test_cli_does_not_overwrite_input_fit_file(self):
        omega = matsubara_mesh()
        hyb_func = np.zeros((2, 1, omega.size), dtype=complex)
        hyb_func[:, 0] = evaluate_hybridization(
            1j * omega, np.array([0.5]), np.array([1.0]))
        script = utilities / "bath_fitting.py"
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            delta_file = root / "delta_fit.dat"
            write_delta(delta_file, omega, hyb_func)
            original = delta_file.read_bytes()
            completed = subprocess.run(
                [sys.executable, str(script), str(delta_file), "--n-bath", "1",
                 "--spin-mode", "shared", "--output-dir", str(root)],
                capture_output=True, text=True)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(delta_file.read_bytes(), original)
            self.assertTrue((root / "delta_fit_output.dat").is_file())
            self.assertIn("warning", completed.stderr.lower())

    def test_cli_reports_unconverged_fit(self):
        omega = matsubara_mesh()
        eps = np.array([-1.5, 0.3, 2.0])
        V = np.array([0.6, 0.8, 0.5])
        hyb_func = np.zeros((2, 1, omega.size), dtype=complex)
        hyb_func[:, 0] = evaluate_hybridization(1j * omega, eps, V)
        script = utilities / "bath_fitting.py"
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            delta_file = root / "delta.dat"
            write_delta(delta_file, omega, hyb_func)
            completed = subprocess.run(
                [sys.executable, str(script), str(delta_file), "--n-bath", "3",
                 "--max-nfev", "1"],
                capture_output=True, text=True)
            self.assertEqual(completed.returncode, 1, completed.stderr)
            report = json.loads((root / "bath_fit" / "fit_report.json").read_text())
            self.assertFalse(report["all_success"])

    def test_cli_rejects_invalid_file(self):
        script = utilities / "bath_fitting.py"
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            delta_file = root / "delta.dat"
            delta_file.write_text("0.5 1.0 -1.0\n")
            completed = subprocess.run(
                [sys.executable, str(script), str(delta_file), "--n-bath", "2"],
                capture_output=True, text=True)
            self.assertEqual(completed.returncode, 2)
            self.assertIn("columns", completed.stderr)


class InvalidInputTests(unittest.TestCase):
    def setUp(self):
        self.omega = matsubara_mesh()
        self.hyb_func = evaluate_hybridization(
            1j * self.omega, np.array([-1.0, 1.0]), np.array([0.6, 0.8]))

    def degenerate_delta(self):
        return np.stack([self.hyb_func, self.hyb_func])[:, None, :]

    def test_invalid_column_number(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "delta.dat"
            path.write_text("0.5 1.0 -1.0\n")
            with self.assertRaises(ValueError):
                read_rutgers_delta(path)

    def test_invalid_frequency_mesh(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "delta.dat"
            omega = self.omega.copy()
            omega[1] = omega[2]
            write_delta(path, omega, self.degenerate_delta())
            with self.assertRaises(ValueError):
                read_rutgers_delta(path)

    def test_nan_and_inf(self):
        for bad in (np.nan, np.inf):
            hyb_func = self.hyb_func.copy()
            hyb_func[3] = bad
            with self.assertRaises(ValueError):
                fit_hybridization(self.omega, hyb_func, 2)

    def test_zero_hybridization(self):
        result = fit_hybridization(self.omega, np.zeros_like(self.hyb_func), 3)
        self.assertTrue(result.success)
        self.assertEqual(result.n_evaluations, 0)
        np.testing.assert_array_equal(result.V, np.zeros(3))
        np.testing.assert_array_equal(result.hyb_func_fit, np.zeros(self.omega.size))
        self.assertEqual(result.weighted_relative_error, 0.0)

    def test_mismatched_initialization(self):
        with self.assertRaises(ValueError):
            fit_hybridization(self.omega, self.hyb_func, 2, eps_init=np.zeros(2))
        with self.assertRaises(ValueError):
            fit_hybridization(self.omega, self.hyb_func, 2, V_init=np.ones(2))
        with self.assertRaises(ValueError):
            fit_hybridization(
                self.omega, self.hyb_func, 2, eps_init=np.zeros(3),
                V_init=np.ones(3))
        with self.assertRaises(ValueError):
            fit_hybridization(
                self.omega, self.hyb_func, 2, eps_init=np.array([0.0, np.nan]),
                V_init=np.ones(2))


if __name__ == "__main__":
    unittest.main()
