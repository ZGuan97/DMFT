"""Fit the diagonal Matsubara hybridization function of a Rutgers delta.dat with
Delta_fit(z) = sum_p V_p**2 / (z - eps_p) by least squares. eps_p and V_p are
real, so Im[Delta_fit(i*omega)] <= 0 holds automatically. All energies are in
eV, bath energies are relative to the chemical potential.
"""
import argparse
import json
import sys
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


@dataclass
class BathFitResult:
    """Result of fitting one spin and orbital channel."""

    eps: np.ndarray
    V: np.ndarray
    hyb_func_fit: np.ndarray
    success: bool
    message: str
    status: int
    n_evaluations: int  # SciPy function evaluations
    n_fit_freq: int
    weighted_relative_error: float
    relative_error_full: float
    low_frequency_error: float
    moment0: float
    moment_error: float


@dataclass
class DiagonalBathFitResult:
    """Result of fitting all spin and orbital channels of one impurity."""

    eps: np.ndarray
    V: np.ndarray
    hyb_func_fit: np.ndarray
    channels: list
    spin_mode: str
    n_orb: int
    n_bath: int
    success: bool
    relative_error: float


def evaluate_hybridization(z, eps, V):
    z = np.asarray(z, dtype=complex)
    eps = np.asarray(eps, dtype=float)
    V = np.asarray(V, dtype=float)
    return np.sum(V[None, :]**2 / (z[:, None] - eps[None, :]), axis=1)


def check_causality(hyb_func, label="hybridization function"):
    hyb_func = np.asarray(hyb_func, dtype=complex)
    worst = float(np.max(hyb_func.imag))
    if worst > 0.0 and not np.isclose(worst, 0.0):
        raise ValueError(f"{label} violates causality: max Im[Delta] = {worst:.6e} > 0")


def read_rutgers_delta(filename):
    """Return omega (n_freq,) in eV and hyb_func (2, n_orb, n_freq) as complex128."""
    raw = np.loadtxt(filename, ndmin=2)
    n_columns = raw.shape[1]
    if n_columns < 5 or (n_columns - 1) % 4 != 0:
        raise ValueError(f"{filename}: expected 1 + 4 * n_orb columns, got {n_columns}")
    n_freq, n_orb = raw.shape[0], (n_columns - 1) // 4
    omega = raw[:, 0]
    values = raw[:, 1:].reshape(n_freq, 2, n_orb, 2)
    hyb_func = (values[..., 0] + 1j * values[..., 1]).transpose(1, 2, 0)
    if np.any(omega <= 0.0) or np.any(np.diff(omega) <= 0.0):
        raise ValueError("Matsubara frequencies must be positive and strictly increasing")
    if not np.allclose(omega, (2 * np.arange(n_freq) + 1) * omega[0], rtol=1.0e-8, atol=0.0):
        raise ValueError("frequencies do not form a fermionic mesh omega_n = (2n + 1) * pi / beta")
    return omega, hyb_func


def write_rutgers_delta(filename, omega, hyb_func):
    """Write hyb_func in the format of Rutgers_CTHYB::write_delta_omega()."""
    values = np.asarray(hyb_func).transpose(2, 0, 1)
    values = np.stack((values.real, values.imag), axis=-1)
    data = np.column_stack((omega, values.reshape(len(omega), -1)))
    np.savetxt(filename, data, fmt="%22.15f")


def _relative_error(fitted, target):
    norm = np.linalg.norm(target)
    if np.allclose(fitted, target, rtol=1e-8, atol=1e-8):
        return 0.0
    elif norm == 0.0:
        return float("inf")
    else:
        return float(np.linalg.norm(fitted - target) / norm)

def _initial_guess(omega, hyb_func, n_bath, energy_scale, eps_init, V_init):
    # sum_p V_p**2 = lim z * Delta(z) estimated from the last 10% of the mesh;
    # a negative value can only come from the Im[Delta] > 0 check_causality tolerates.
    tail = -omega * hyb_func.imag
    moment0 = max(float(np.median(tail[-max(1, int(np.ceil(0.1 * omega.size))):])), 0.0)
    if eps_init is not None or V_init is not None:
        eps0 = np.asarray(eps_init, dtype=float)
        V0 = np.asarray(V_init, dtype=float)
        return eps0, V0, moment0
    eps0 = np.zeros(1) if n_bath == 1 else np.linspace(-energy_scale, energy_scale, n_bath)
    if not np.any(hyb_func):
        return eps0, np.zeros(n_bath), moment0
    # sum_p V_p**2 >= -omega * Im[Delta(i*omega)] bounds the couplings from below.
    strength = moment0 if moment0 > 0.0 else float(np.max(-omega * hyb_func.imag))
    return eps0, np.full(n_bath, np.sqrt(strength / n_bath)), moment0


def fit_hybridization(omega, hyb_func, n_bath, *, weight_power=1.0, omega_max=None,
                      energy_scale=5.0, eps_init=None, V_init=None, max_nfev=2000):
    """Fit one spin and orbital channel with n_bath poles.

    hyb_func_fit is always rebuilt on the complete input mesh, while only the
    frequencies below omega_max enter the least-squares objective.
    """
    omega = np.asarray(omega, dtype=float)
    hyb_func = np.asarray(hyb_func, dtype=complex)
    check_causality(hyb_func, "input hybridization function")

    eps0, V0, moment0 = _initial_guess(omega, hyb_func, n_bath, energy_scale, eps_init, V_init)
    z = 1j * omega
    weight = (omega[0] / omega)**weight_power
    mask = np.ones(omega.size, dtype=bool) if omega_max is None else omega <= omega_max
    n_fit_freq = int(mask.sum())
    if not np.any(hyb_func):
        return BathFitResult(
            eps=np.sort(eps0), V=np.zeros(n_bath), hyb_func_fit=np.zeros(omega.size, dtype=complex),
            success=True, message="hybridization function is identically zero; no optimization performed",
            status=0, n_evaluations=0, n_fit_freq=n_fit_freq, weighted_relative_error=0.0,
            relative_error_full=0.0, low_frequency_error=0.0, moment0=moment0, moment_error=abs(moment0))
    if n_fit_freq < 2 * n_bath:
        window = "" if omega_max is None else f" below omega_max = {omega_max}"
        raise ValueError(f"the fit needs at least 2 * n_bath = {2 * n_bath} frequencies, "
                         f"but only {n_fit_freq} are available{window}")

    sqrt_weight = np.sqrt(weight[mask])
    target = hyb_func[mask]
    # Makes the cost the squared weighted relative error, so the ftol and gtol
    # stopping criteria do not scale with the strength of the channel.
    norm = np.linalg.norm(sqrt_weight * target) or 1.0

    def residual(x):
        difference = sqrt_weight * (evaluate_hybridization(z[mask], x[:n_bath], x[n_bath:]) - target) / norm
        return np.concatenate([difference.real, difference.imag])

    solution = least_squares(residual, np.concatenate([eps0, V0]), method="trf", max_nfev=max_nfev)
    eps = solution.x[:n_bath]
    V = np.abs(solution.x[n_bath:])
    order = np.argsort(eps)
    eps, V = eps[order], V[order]
    hyb_func_fit = evaluate_hybridization(z, eps, V)
    n_low = min(10, omega.size)
    return BathFitResult(
        eps=eps, V=V, hyb_func_fit=hyb_func_fit, success=bool(solution.success), message=str(solution.message),
        status=int(solution.status), n_evaluations=int(solution.nfev), n_fit_freq=n_fit_freq,
        weighted_relative_error=_relative_error(sqrt_weight * hyb_func_fit[mask], sqrt_weight * hyb_func[mask]),
        relative_error_full=_relative_error(hyb_func_fit, hyb_func),
        low_frequency_error=_relative_error(hyb_func_fit[:n_low], hyb_func[:n_low]),
        moment0=moment0, moment_error=float(abs(np.sum(V**2) - moment0)))


def fit_diagonal_hybridization(omega, hyb_func, n_bath, *, spin_mode="separate", **kwargs):
    """Fit every spin and orbital channel of one impurity independently."""
    omega = np.asarray(omega, dtype=float)
    hyb_func = np.asarray(hyb_func, dtype=complex)
    n_orb = hyb_func.shape[1]
    eps = np.empty((2, n_orb, n_bath))
    V = np.empty((2, n_orb, n_bath))
    hyb_func_fit = np.empty((2, n_orb, omega.size), dtype=complex)
    channels = [[], []]
    if spin_mode == "shared":
        for iorb in range(n_orb):
            # Per orbital: a global scale would hide a weak orbital that differs.
            channel = hyb_func[:, iorb, :]
            if not np.allclose(channel[0], channel[1]):
                mismatch = float(np.max(np.abs(channel[0] - channel[1])))
                raise ValueError("spin_mode='shared' requires identical spin blocks, but orbital "
                                 f"{iorb} differs by up to {mismatch:.6e}")
        for iorb in range(n_orb):
            source = fit_hybridization(omega, hyb_func[0, iorb], n_bath, **kwargs)
            channels[0].append(source)
            channels[1].append(source)
            eps[:, iorb] = source.eps
            V[:, iorb] = source.V
            hyb_func_fit[:, iorb] = source.hyb_func_fit
    elif spin_mode == "separate":
        for ispin in range(2):
            for iorb in range(n_orb):
                source = fit_hybridization(omega, hyb_func[ispin, iorb], n_bath, **kwargs)
                channels[ispin].append(source)
                eps[ispin, iorb] = source.eps
                V[ispin, iorb] = source.V
                hyb_func_fit[ispin, iorb] = source.hyb_func_fit
    else:
        raise ValueError(f"spin_mode must be 'separate' or 'shared', got {spin_mode!r}")
    return DiagonalBathFitResult(
        eps=eps, V=V, hyb_func_fit=hyb_func_fit, channels=channels, spin_mode=spin_mode, n_orb=n_orb,
        n_bath=n_bath, success=all(channel.success for row in channels for channel in row),
        relative_error=_relative_error(hyb_func_fit, hyb_func))


def write_fit_outputs(output_dir, omega, hyb_func, fit, delta_file, parameters, wall_time):
    """Write bath.npz, delta_fit.dat and fit_report.json into output_dir."""
    output_dir = Path(output_dir)
    fit_path = output_dir / "delta_fit.dat"
    if fit_path.resolve() == Path(delta_file).resolve():
        fit_path = output_dir / "delta_fit_output.dat"
        warnings.warn(f"refusing to overwrite input file {delta_file}; writing fitted data to {fit_path}",
                      stacklevel=2)
    output_dir.mkdir(parents=True, exist_ok=True)
    np.savez(output_dir / "bath.npz", omega=omega, delta=hyb_func, delta_fit=fit.hyb_func_fit, eps=fit.eps,
             V=fit.V, spin_mode=fit.spin_mode, n_orb=fit.n_orb, n_bath=fit.n_bath,
             energy_unit="eV", beta=np.pi / omega[0])
    write_rutgers_delta(fit_path, omega, fit.hyb_func_fit)
    report = dict(parameters, delta_file=str(delta_file), energy_unit="eV", beta=float(np.pi / omega[0]),
                  n_freq=int(omega.size), n_orb=fit.n_orb, n_bath=fit.n_bath, spin_mode=fit.spin_mode,
                  all_success=fit.success, relative_error=fit.relative_error,
                  wall_time_seconds=float(wall_time), channels=[])
    for ispin in range(2):
        for iorb in range(fit.n_orb):
            entry = {"spin": ispin, "orbital": iorb}
            for name, value in vars(fit.channels[ispin][iorb]).items():
                if name != "hyb_func_fit":
                    entry[name] = value.tolist() if isinstance(value, np.ndarray) else value
            report["channels"].append(entry)
    with open(output_dir / "fit_report.json", "w") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Fit a Rutgers delta.dat with a finite set of bath poles.")
    parser.add_argument("delta_file", type=Path, help="Rutgers delta.dat of one impurity")
    parser.add_argument("--n-bath", type=int, required=True, help="bath orbitals per spin and orbital channel")
    parser.add_argument("--spin-mode", choices=["separate", "shared"], default="separate", help="fit both spin blocks or one")
    parser.add_argument("--weight-power", type=float, default=1.0, help="weight w_n = (omega_0 / omega_n)**power")
    parser.add_argument("--omega-max", type=float, default=None, help="only fit frequencies below this value in eV")
    parser.add_argument("--energy-scale", type=float, default=5.0, help="half width of the initial bath window")
    parser.add_argument("--max-nfev", type=int, default=2000, help="maximum number of residual evaluations")
    parser.add_argument("--output-dir", type=Path, default=None, help="default: <delta_file.parent>/bath_fit")
    args = parser.parse_args(argv)

    start = time.time()
    try:
        omega, hyb_func = read_rutgers_delta(args.delta_file)
        fit = fit_diagonal_hybridization(
            omega, hyb_func, args.n_bath, spin_mode=args.spin_mode, weight_power=args.weight_power,
            omega_max=args.omega_max, energy_scale=args.energy_scale, max_nfev=args.max_nfev)
        output_dir = args.output_dir or args.delta_file.parent / "bath_fit"
        parameters = {name: getattr(args, name) for name in ("n_bath", "spin_mode", "weight_power", "omega_max", "energy_scale", "max_nfev")}
        write_fit_outputs(output_dir, omega, hyb_func, fit, args.delta_file, parameters, time.time() - start)
    except (ValueError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    print(f"overall relative error = {fit.relative_error:.3e}")
    for ispin in range(2):
        for iorb in range(fit.n_orb):
            channel = fit.channels[ispin][iorb]
            print(f"spin {ispin} orbital {iorb}: {'ok' if channel.success else 'FAILED'}, "
                  f"n_evaluations = {channel.n_evaluations}, "
                  f"weighted relative error = {channel.weighted_relative_error:.3e}, "
                  f"moment error = {channel.moment_error:.3e}")
    print(f"output written to {output_dir}")
    return 0 if fit.success else 1


if __name__ == "__main__":
    sys.exit(main())
