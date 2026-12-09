#!/usr/bin/env python3
"""Driver for the quantum-chemistry impurity solver of DFT+DMFT.

The C++ DMFT code writes input.json in each impurity working directory. This
script fits the Matsubara hybridization function, builds the discretized
Anderson Hamiltonian, calls the finite-temperature FCI solver and writes
Sigma.dat for the C++ code. All input energies are in eV; h1e and eri are
converted to Hartree before the FCI calculation.
"""
import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np

UTILITIES = Path(__file__).resolve().parents[1] / "utilities"
sys.path.insert(0, str(UTILITIES))
from bath_fitting import fit_diagonal_hybridization, write_fit_outputs  # noqa: E402
from impurity_hamiltonian import HARTREE_TO_EV, build_hamiltonian  # noqa: E402
from fci_solver import solve_impurity  # noqa: E402


def write_complex_table(filename, omega, values):
    """Write rows omega Re(f_1) Im(f_1) ... Re(f_M) Im(f_M)."""
    values = np.asarray(values)
    columns = np.stack((values.real.T, values.imag.T), axis=-1).reshape(omega.size, -1)
    np.savetxt(filename, np.column_stack((omega, columns)), fmt="%22.15e")


def read_input(filename):
    with open(filename) as handle:
        data = json.load(handle)
    n_imp = int(data["n_imp"])
    nspin = int(data["nspin"])
    if nspin != 1:
        raise ValueError(f"only nspin=1 is supported, got nspin={nspin}")
    if data.get("energy_unit", "eV") != "eV":
        raise ValueError("input.json energies must be in eV")
    omega = np.asarray(data["omega"], dtype=float)
    eimp = np.asarray(data["eimp"], dtype=float)
    hyb = np.asarray(data["hyb_real"], dtype=float) + 1j * np.asarray(data["hyb_imag"], dtype=float)
    U = np.asarray(data["U"], dtype=float)
    if eimp.shape != (n_imp, n_imp):
        raise ValueError(f"eimp has shape {eimp.shape}, expected {(n_imp, n_imp)}")
    if hyb.shape != (n_imp, omega.size):
        raise ValueError(f"hybridization has shape {hyb.shape}, expected {(n_imp, omega.size)}")
    if U.shape != (2 * n_imp, 2 * n_imp, 2 * n_imp, 2 * n_imp):
        raise ValueError(f"U has shape {U.shape}, expected {(2 * n_imp,) * 4}")
    return data, omega, eimp, hyb, U


def log_state_table(lines, result):
    energies = result["state_energies"] * HARTREE_TO_EV
    weights = result["state_weights"]
    nelec = result["state_nelec"]
    multiplicity = result["state_multiplicities"]
    lines.append("  index   N   2S        energy(eV)        weight")
    for index, (energy, weight, (nalpha, nbeta), multip) in enumerate(
            zip(energies, weights, nelec, multiplicity)):
        lines.append(f"  {index:5d} {nalpha + nbeta:4d} {multip:4d} {energy:18.10f} {weight:16.8e}")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Quantum-chemistry impurity solver driver.")
    parser.add_argument("input", nargs="?", default=Path("input.json"), type=Path,
                        help="input file written by the DMFT code")
    args = parser.parse_args(argv)

    start = time.time()
    lines = ["Quantum-chemistry impurity solver"]
    # A failed run must never be masked by results from an earlier DMFT step.
    for name in ("Sigma.dat", "Gw.out"):
        Path(name).unlink(missing_ok=True)

    try:
        data, omega, eimp, hyb_single, U = read_input(args.input)
        n_imp = int(data["n_imp"])
        beta = float(data["beta"])          # eV^-1
        mu = float(data["mu"])
        qc_solver = str(data.get("qc_solver", "csf_fci")).lower()
        n_bath = int(data["qc_n_bath"])
        n_nominal = int(data["qc_n_nominal"])
        delta_n = int(data.get("qc_delta_n", 3))
        nroots = int(data.get("qc_nroots", 10))
        max_iter = int(data.get("qc_max_iter", 100))
        max_space = data.get("qc_max_space")
        max_space = None if max_space is None or int(max_space) <= 0 else int(max_space)
        omega_max = data.get("qc_omega_max")
        omega_max = None if omega_max is None else float(omega_max)
        if qc_solver not in ("det_fci", "csf_fci"):
            raise ValueError(f"unsupported qc_solver {qc_solver!r}")

        lines += [
            f"  qc_solver      {qc_solver}",
            f"  n_imp          {n_imp}",
            f"  beta (1/eV)    {beta:.12g}",
            f"  mu (eV)        {mu:.12g}",
            f"  n_bath         {n_bath}",
            f"  n_nominal      {n_nominal}",
            f"  delta_n        {delta_n}",
            f"  nroots         {nroots}",
            f"  max_iter       {max_iter}",
            f"  max_space      {max_space}",
            f"  omega_max      {omega_max}",
            f"  n_freq         {omega.size}",
            "",
            "Bath fitting",
        ]

        clock = time.time()
        hyb_func = np.stack((hyb_single, hyb_single), axis=0)
        fit = fit_diagonal_hybridization(
            omega, hyb_func, n_bath, spin_mode="shared", omega_max=omega_max)
        fit_time = time.time() - clock
        eps = fit.eps[0]
        V = fit.V[0]
        lines.append(f"  relative error {fit.relative_error:.6e}")
        lines.append(f"  wall time      {fit_time:.3f} s")
        for iorb in range(n_imp):
            channel = fit.channels[0][iorb]
            lines.append(f"  orbital {iorb}: success={channel.success} "
                         f"weighted_error={channel.weighted_relative_error:.3e} "
                         f"moment_error={channel.moment_error:.3e}")
            lines.append(f"    eps (eV) = {np.array2string(eps[iorb], precision=8)}")
            lines.append(f"    V   (eV) = {np.array2string(V[iorb], precision=8)}")

        parameters = dict(qc_solver=qc_solver, n_bath=n_bath, n_nominal=n_nominal,
                          delta_n=delta_n, nroots=nroots, max_iter=max_iter,
                          max_space=max_space, omega_max=omega_max)
        write_fit_outputs(Path.cwd(), omega, hyb_func, fit, args.input, parameters, fit_time)
        if not fit.success:
            raise RuntimeError("bath fitting did not converge; see fit_report.json")

        clock = time.time()
        h1e, eri = build_hamiltonian(eimp, mu, U, eps, V)
        n_ref = n_nominal + 2 * int(np.count_nonzero(eps < 0))
        ham_time = time.time() - clock
        norb = h1e.shape[0]
        lines += [
            "",
            "Hamiltonian",
            f"  norb           {norb}",
            f"  n_ref          {n_ref}",
            f"  wall time      {ham_time:.3f} s",
        ]
        np.savez("hamiltonian.npz", h1e=h1e, eri=eri, norb=norb, n_imp=n_imp,
                 n_bath=n_bath, n_ref=n_ref, energy_unit="Hartree")

        clock = time.time()
        result = solve_impurity(
            h1e, eri, n_imp, beta=beta * HARTREE_TO_EV, n_ref=n_ref,
            delta_n=delta_n, nroots=nroots, max_iter=max_iter, max_space=max_space,
            solver="csf_fci" if qc_solver == "csf_fci" else "det_fci")
        solve_time = time.time() - clock
        lines += [
            "",
            "FCI impurity",
            f"  E0 (eV)        {result['E0'] * HARTREE_TO_EV:.12g}",
            f"  energy (eV)    {result['energy'] * HARTREE_TO_EV:.12g}",
            f"  N_average      {result['N_average']:.12g}",
            f"  discarded      {result['discarded_weight']:.6e}",
            "  occupation (sum of spins):",
            "   " + np.array2string(result["occupation"], precision=10),
            "  state energies and thermal weights:",
        ]
        log_state_table(lines, result)
        lines.append(f"  wall time      {solve_time:.3f} s")

        clock = time.time()
        z = 1j * omega / HARTREE_TO_EV
        G = result["G"](z) / HARTREE_TO_EV
        Sigma = result["Sigma"](z) * HARTREE_TO_EV
        if not np.all(np.isfinite(Sigma)):
            raise RuntimeError("nonfinite self-energy on the Matsubara grid")
        write_complex_table("Sigma.dat", omega, Sigma)
        write_complex_table("Gw.out", omega, G)
        output_time = time.time() - clock

        lines += [
            "",
            "Output",
            f"  Sigma.dat      {Sigma.shape}",
            f"  Gw.out         {G.shape}",
            f"  wall time      {output_time:.3f} s",
            "",
            "Timing",
            f"  bath fitting   {fit_time:.3f} s",
            f"  hamiltonian    {ham_time:.3f} s",
            f"  FCI            {solve_time:.3f} s",
            f"  output         {output_time:.3f} s",
            f"  total          {time.time() - start:.3f} s",
        ]
        Path("solver.log").write_text("\n".join(lines) + "\n")
    except Exception:
        lines += ["", "FAILED", traceback.format_exc()]
        Path("solver.log").write_text("\n".join(lines) + "\n")
        traceback.print_exc()
        return 1

    print("Quantum-chemistry impurity solve finished")
    return 0


if __name__ == "__main__":
    sys.exit(main())
