"""Build the PySCF Hamiltonian of a discretized Anderson impurity model.

Orbital order is impurity first, then the diagonal shared-spin bath. Input
energies are in eV; h1e and eri are returned in Hartree. The DMFT Coulomb
tensor is used as written, so full Kanamori and Slater-Condon work, but
density-density does not.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HARTREE_TO_EV = 27.211386245


def build_hamiltonian(eimp, mu, U, eps, V):
    """Return h1e and eri in Hartree.

    eimp (eV) already contains the double counting correction; eps is relative
    to mu. U is ordered as all up orbitals followed by all down orbitals.
    """
    n_imp, n_bath = eps.shape
    norb = n_imp * (1 + n_bath)

    h1e = np.zeros((norb, norb))
    h1e[:n_imp, :n_imp] = eimp - mu * np.eye(n_imp)
    h1e[n_imp:, n_imp:] = np.diag(eps.ravel())
    for m in range(n_imp):
        start = n_imp + m * n_bath
        end = start + n_bath
        h1e[m, start:end] = V[m]
        h1e[start:end, m] = V[m]

    # eri[p,q,r,s] = U[p, r+n_imp, s+n_imp, q]
    eri_imp = U[:n_imp, n_imp:, n_imp:, :n_imp].transpose(0, 3, 1, 2)
    eri = np.zeros((norb, norb, norb, norb))
    eri[:n_imp, :n_imp, :n_imp, :n_imp] = eri_imp

    h1e /= HARTREE_TO_EV
    eri /= HARTREE_TO_EV
    return h1e, eri


def read_rutgers_local_hamiltonian(impurity_dir, interaction_type):
    """Read PARAMS, ctqmc.cix and bath_fit/bath.npz; return eimp, mu, U, eps, V in eV.

    interaction_type must be 2 (full Kanamori) or 3 (Slater-Condon); the
    density-density tensor cannot be converted this way. spin_mode='shared'
    only describes the bath, so the first CIX spin block is used and the
    impurity levels must be spin degenerate (nspin=1).
    """
    if interaction_type not in (2, 3):
        raise ValueError("only interaction_type 2 (full Kanamori) and 3 (Slater-Condon) are supported")
    impurity_dir = Path(impurity_dir)

    with open(impurity_dir / "ctqmc.cix") as handle:
        lines = handle.readlines()

    start = next(index for index, line in enumerate(lines)
                 if line.startswith("# cluster energies for unique baths"))
    levels = np.asarray([float(value) for value in lines[start + 1].split()])
    n_imp = levels.size // 2
    if not np.allclose(levels[:n_imp], levels[n_imp:]):
        raise ValueError("spin-dependent impurity levels are not supported; use nspin=1")
    eimp = np.diag(levels[:n_imp])

    with open(impurity_dir / "PARAMS") as handle:
        for line in handle:
            fields = line.split()
            if fields and fields[0] == "mu":
                mu = float(fields[1])
                break

    L = 2 * n_imp
    U = np.zeros((L, L, L, L))
    start = next(index for index, line in enumerate(lines)
                 if line.strip() == "HB2")
    for line in lines[start + 2:]:
        if line.startswith("# number of operators needed"):
            break
        i, j, k, l, value = line.split()
        U[int(i), int(j), int(k), int(l)] = float(value)

    with np.load(impurity_dir / "bath_fit" / "bath.npz", allow_pickle=False) as bath:
        spin_mode = str(bath["spin_mode"])
        if spin_mode != "shared":
            raise ValueError(f"only spin_mode='shared' is supported, got {spin_mode!r}")
        eps = np.asarray(bath["eps"][0], dtype=float)
        V = np.asarray(bath["V"][0], dtype=float)
    return eimp, mu, U, eps, V


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Build a PySCF Hamiltonian from one Rutgers impurity directory.")
    parser.add_argument("impurity_dir", type=Path, help="directory with PARAMS, ctqmc.cix and bath_fit/bath.npz")
    parser.add_argument("--interaction-type", type=int, choices=(2, 3), required=True,
                        help="2: full Kanamori, 3: Slater-Condon")
    parser.add_argument("--output", type=Path, default=None,
                        help="default: <impurity_dir>/hamiltonian.npz")
    args = parser.parse_args(argv)

    try:
        eimp, mu, U, eps, V = read_rutgers_local_hamiltonian(
            args.impurity_dir, args.interaction_type)
        h1e, eri = build_hamiltonian(eimp, mu, U, eps, V)
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    n_imp, n_bath = eps.shape
    norb = n_imp * (1 + n_bath)
    output = args.output or args.impurity_dir / "hamiltonian.npz"
    np.savez(output, h1e=h1e, eri=eri, norb=norb, n_imp=n_imp, n_bath=n_bath,
             energy_unit="Hartree")

    print(f"n_imp = {n_imp}, n_bath = {n_bath}, norb = {norb}")
    print(f"Hamiltonian written to {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
