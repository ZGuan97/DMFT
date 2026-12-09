"""Finite-temperature FCI impurity solver for a discretized Anderson model.

Energies are in Hartree. det_fci uses the minimal-|Ms| determinant space of
PySCF direct_spin1; csf_fci solves each (N, multiplicity) sector with
pyscf-forge's CSF solver. Only real, spin-independent Hamiltonians with
diagonal G are supported.
"""
import warnings
import time
from dataclasses import dataclass
from math import comb

import numpy as np
from pyscf import fci
from pyscf.fci import addons, direct_spin1, spin_op
from scipy.linalg import eigh_tridiagonal

DEGENERACY_TOL = 1.0e-8
GHOST_WEIGHT = 1.0e-6
TRUNCATION_WEIGHT = 1.0e-8


@dataclass
class FCIState:
    """One FCI eigenstate of a fixed electron-number sector."""

    energy: float
    nelec: tuple
    ci: np.ndarray
    multiplicity: int


def _spin_resolve(energies, ci_vectors, norb, nelec):
    """Return spin multiplicities, diagonalizing S^2 in degenerate groups."""
    multiplicities = np.zeros(energies.size, dtype=int)
    start = 0
    while start < energies.size:
        end = start + 1
        while (end < energies.size
               and abs(energies[end] - energies[start]) <= DEGENERACY_TOL):
            end += 1
        size = end - start
        if size == 1:
            values = [spin_op.spin_square0(ci_vectors[start], norb, nelec)]
        else:
            s2 = np.zeros((size, size))
            for j in range(size):
                ss_ci = spin_op.contract_ss(ci_vectors[start + j], norb, nelec)
                for i in range(size):
                    s2[i, j] = np.vdot(ci_vectors[start + i], ss_ci).real
            eigenvalues, eigenvectors = np.linalg.eigh(s2)
            rotated = [sum(eigenvectors[i, k] * ci_vectors[start + i]
                           for i in range(size))
                       for k in range(size)]
            for k in range(size):
                ci_vectors[start + k] = rotated[k]
            values = [(value, np.sqrt(1.0 + 4.0 * value)) for value in eigenvalues]
        for k, (ss, multip) in enumerate(values):
            if abs(multip - round(multip)) > 1.0e-6:
                raise RuntimeError(
                    f"S^2 = {ss:.6f} is not a total spin; increase nroots")
            multiplicities[start + k] = int(round(multip))
        start = end
    return multiplicities


def solve_low_energy_states_csf(h1e, eri, norb, nroots, n_ref, delta_n=3, max_space=None):
    """Return spin-pure states from the CSF-based FCI solver.

    CI vectors are returned in the determinant basis. nroots is applied to
    each (N, multiplicity) sector.
    """
    from pyscf import csf_fci

    n_min = max(0, n_ref - delta_n)
    n_max = min(2 * norb, n_ref + delta_n)
    states = []
    for n_elec in range(n_min, n_max + 1):
        nalpha = (n_elec + 1) // 2
        nbeta = n_elec // 2
        nelec = (nalpha, nbeta)
        if nelec == (0, 0):
            states.append(FCIState(0.0, nelec, np.ones((1, 1)), 1))
            continue

        max_s = min(nalpha, nbeta, norb - nalpha, norb - nbeta)
        if nalpha == nbeta:
            multiplicities = range(2 * max_s + 1, 0, -2)
        else:
            multiplicities = range(2 * max_s + 2, 1, -2)
        for multiplicity in multiplicities:
            solver = csf_fci.csf_solver(smult=multiplicity, symm=False)
            solver.max_memory = 20000
            solver.pspace_size = 100
            solver.max_cycle = 500
            if max_space is not None:
                solver.max_space = max_space
            start = time.time()
            energies, ci_vectors = solver.kernel(h1e, eri, norb, nelec, nroots=nroots)
            elapsed = time.time() - start
            print(f"CSF sector N={n_elec} nelec={nelec} mult={multiplicity} "
                  f"elapsed={elapsed:.2f}s", flush=True)
            if not np.all(solver.converged):
                raise RuntimeError(
                    f"CSF FCI did not converge for nelec = {nelec}, "
                    f"multiplicity = {multiplicity}, nroots = {nroots}")
            energies = np.atleast_1d(energies)
            if nroots == 1:
                ci_vectors = [ci_vectors]
            ci_vectors = [np.asarray(ci) for ci in ci_vectors]
            for energy, ci in zip(energies, ci_vectors):
                states.append(FCIState(float(energy), nelec, ci, int(multiplicity)))
    return states


def solve_low_energy_states(h1e, eri, norb, nroots, n_ref, delta_n=3, max_space=None):
    """Return the lowest nroots states of the minimal-|Ms| sector of each N."""
    n_min = max(0, n_ref - delta_n)
    n_max = min(2 * norb, n_ref + delta_n)
    states = []
    for n_elec in range(n_min, n_max + 1):
        nalpha = (n_elec + 1) // 2
        nbeta = n_elec // 2
        nelec = (nalpha, nbeta)
        dim = comb(norb, nalpha) * comb(norb, nbeta)
        if nelec == (0, 0):
            states.append(FCIState(0.0, nelec, np.ones((1, 1)), 1))
            continue

        nroots_sector = min(nroots, dim)
        solver = fci.direct_spin1.FCI()
        energies, ci_vectors = solver.kernel(
            h1e, eri, norb, nelec, nroots=nroots_sector, max_space=max_space)
        if not np.all(solver.converged):
            raise RuntimeError(
                f"FCI did not converge for nelec = {nelec} with nroots = {nroots_sector}")

        energies = np.atleast_1d(energies)
        if nroots_sector == 1:
            ci_vectors = [ci_vectors]
        ci_vectors = [np.asarray(ci) for ci in ci_vectors]
        multiplicities = _spin_resolve(energies, ci_vectors, norb, nelec)
        for energy, ci, multiplicity in zip(energies, ci_vectors, multiplicities):
            states.append(FCIState(float(energy), nelec, ci, int(multiplicity)))
    return states


def thermal_weights(energies, beta, multiplicities):
    """Normalized Boltzmann weights, including the multiplet degeneracy."""
    energies = np.asarray(energies, dtype=float)
    weights = np.asarray(multiplicities) * np.exp(-beta * (energies - energies.min()))
    return weights / weights.sum()


def lanczos(hop, v0, max_iter=100, tol=1e-12):
    """Return Lanczos tridiagonal coefficients, len(alpha) = len(beta) + 1."""
    v0 = np.asarray(v0)
    norm0 = np.linalg.norm(v0)
    if norm0 < tol:
        return np.zeros(0), np.zeros(0)

    q = v0 / norm0
    q_prev = np.zeros_like(q)
    beta_prev = 0.0
    alpha, beta = [], []
    n_iter = min(max_iter, v0.size)
    for iteration in range(n_iter):
        r = hop(q)
        a = float(np.vdot(q, r).real)
        r = r - a * q - beta_prev * q_prev
        b = float(np.linalg.norm(r))
        alpha.append(a)
        if b < tol or iteration == n_iter - 1:
            break
        beta.append(b)
        q_prev, q = q, r / b
        beta_prev = b
    return np.asarray(alpha), np.asarray(beta)


def _sector_hop(h1e, eri, norb, nelec, cache):
    """Hamiltonian-vector product of one electron-number sector, cached by nelec."""
    if nelec not in cache:
        if nelec == (0, 0):
            def hop(ci):
                return np.zeros_like(ci)
        else:
            h2e = direct_spin1.absorb_h1e(h1e, eri, norb, nelec, 0.5)

            def hop(ci, h2e=h2e, nelec=nelec):
                return direct_spin1.contract_2e(h2e, ci, norb, nelec)

        cache[nelec] = hop
    return cache[nelec]


def greens_function(states, weights, h1e, eri, n_imp, max_iter=100, tol=1e-12):
    """Return G(z) = sum_a p_a (G_a_alpha + G_a_beta) / 2."""
    norb = h1e.shape[0]
    terms = []
    hops = {}

    for state, p in zip(states, weights):
        nalpha, nbeta = state.nelec
        for ispin, (cre, des) in enumerate(((addons.cre_a, addons.des_a),
                                            (addons.cre_b, addons.des_b))):
            n_up = nalpha if ispin == 0 else nbeta
            for op, step, sign in ((cre, 1, 1.0), (des, -1, -1.0)):
                if not 0 <= n_up + step <= norb:
                    continue
                nelec = (nalpha + step, nbeta) if ispin == 0 else (nalpha, nbeta + step)
                for m in range(n_imp):
                    b = op(state.ci, norb, state.nelec, m)
                    weight = np.linalg.norm(b)**2
                    if weight == 0.0:
                        continue
                    hop = _sector_hop(h1e, eri, norb, nelec, hops)
                    alpha, beta = lanczos(hop, b, max_iter, tol)
                    if not alpha.size:
                        continue
                    lam, vec = eigh_tridiagonal(alpha, beta)
                    terms.append((m, sign * (lam - state.energy),
                                  0.5 * p * weight * np.abs(vec[0, :])**2))

    def G(z):
        z = np.asarray(z, dtype=complex)
        result = np.zeros((n_imp, z.size), dtype=complex)
        for m, poles, spectral in terms:
            result[m] += np.sum(
                spectral[None, :] / (z[:, None] - poles[None, :]), axis=1)
        return result

    return G


def solve_impurity(h1e, eri, n_imp, beta, n_ref, delta_n=3,
                   nroots=10, max_iter=100, tol=1e-12, max_space=None, solver="det_fci",
                   ghost_weight=GHOST_WEIGHT):
    """Return G, G0, Sigma and state data in the grand-canonical ensemble.

    solver is "det_fci" or "csf_fci".
    """
    norb = h1e.shape[0]

    if solver == "csf_fci":
        states = solve_low_energy_states_csf(
            h1e, eri, norb, nroots, n_ref, delta_n, max_space=max_space)
    elif solver == "det_fci":
        states = solve_low_energy_states(
            h1e, eri, norb, nroots, n_ref, delta_n, max_space=max_space)
    else:
        raise ValueError(f"unknown FCI solver {solver!r}")
    energies = np.array([state.energy for state in states])
    multiplicities = np.array([state.multiplicity for state in states])
    E0 = float(energies.min())
    weights = thermal_weights(energies, beta, multiplicities)

    groups = {}
    for index, state in enumerate(states):
        groups.setdefault(sum(state.nelec), []).append(index)
    n_min = max(0, n_ref - delta_n)
    n_max = min(2 * norb, n_ref + delta_n)
    for n_elec, indices in groups.items():
        nalpha, nbeta = states[indices[0]].nelec
        dim = comb(norb, nalpha) * comb(norb, nbeta)
        if len(indices) < dim and weights[indices[-1]] > TRUNCATION_WEIGHT:
            warnings.warn(
                f"electron sector nalpha, nbeta = {(nalpha, nbeta)}: the last of "
                f"{len(indices)} solved states (dimension {dim}) has Boltzmann "
                f"weight {weights[indices[-1]]:.3e}; increase nroots", stacklevel=2)
        if n_elec in (n_min, n_max) and n_elec not in (0, 2 * norb):
            boundary_weight = weights[indices].sum()
            if boundary_weight > TRUNCATION_WEIGHT:
                warnings.warn(
                    f"electron-number boundary N = {n_elec} carries thermal weight "
                    f"{boundary_weight:.3e}; increase delta_n", stacklevel=2)

    keep = weights > ghost_weight
    discarded_weight = float(weights[~keep].sum())
    kept_states = [state for state, flag in zip(states, keep) if flag]
    kept_weights = weights[keep] / weights[keep].sum()

    G = greens_function(
        kept_states, kept_weights, h1e, eri, n_imp, max_iter=max_iter, tol=tol)

    occupation = np.zeros(n_imp)
    energy = 0.0
    n_average = 0.0
    for state, p in zip(kept_states, kept_weights):
        dm_a, dm_b = direct_spin1.make_rdm1s(state.ci, norb, state.nelec)
        occupation += p * np.diag(dm_a + dm_b)[:n_imp]
        energy += p * state.energy
        n_average += p * (state.nelec[0] + state.nelec[1])

    eigval, eigvec = np.linalg.eigh(h1e)
    overlap = np.abs(eigvec[:n_imp, :])**2

    def G0(z):
        z = np.asarray(z, dtype=complex)
        return overlap @ (1.0 / (z[None, :] - eigval[:, None]))

    def Sigma(z):
        return 1.0 / G0(z) - 1.0 / G(z)

    return dict(
        E0=E0,
        energy=float(energy),
        N_average=float(n_average),
        occupation=occupation,
        G=G,
        G0=G0,
        Sigma=Sigma,
        state_energies=energies,
        state_nelec=np.array([state.nelec for state in states]),
        state_multiplicities=multiplicities,
        state_weights=weights,
        discarded_weight=discarded_weight,
    )
