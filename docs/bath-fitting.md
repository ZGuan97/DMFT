# Bath fitting

`utilities/bath_fitting.py` converts the Matsubara hybridization function
written by the DMFT code into a finite set of bath parameters. It is a
standalone Python tool: it does not modify the C++ code, does not call an
impurity solver and does not change the DMFT self-consistency loop.

Dependencies: NumPy, SciPy and the Python standard library.

## 1. Mathematical definition

For every impurity orbital and spin channel the scalar hybridization function
is approximated by

    Delta_fit(z) = sum_p V_p**2 / (z - eps_p)

with real bath energies `eps_p` and real couplings `V_p >= 0`. Because the
hybridization is scalar, the phase of each bath orbital can be chosen freely,
so complex couplings are not needed. With real `eps_p` and positive `V_p**2`
the fitted function satisfies `Im[Delta_fit(i*omega)] <= 0` automatically, and
no causality constraint has to be imposed during the fit.

Only the diagonal elements of the hybridization function are computed by the
current DMFT code, so this stage fits scalar channels only. General matrix
hybridization fitting is out of scope.

## 2. Input file format

The input is the file written by `Rutgers_CTHYB::write_delta_omega()`:

    dmft/charge_step<X>/dmft_step<Y>/impurity<Z>/delta.dat

The first column is the Matsubara frequency. The remaining columns are ordered
as

    spin 0, orbital 0, real
    spin 0, orbital 0, imag
    spin 0, orbital 1, real
    spin 0, orbital 1, imag
    ...
    spin 1, orbital 0, real
    spin 1, orbital 0, imag
    ...

The number of spatial orbitals follows from the column count,

    n_orb = (n_columns - 1) // 4

and two spin blocks are always present, even when the underlying DFT
calculation used `nspin == 1`. In that case both blocks are identical.

`read_rutgers_delta()` returns

- `omega` with shape `(n_freq,)`, real and positive;
- `hyb_func` with shape `(2, n_orb, n_freq)` and dtype `complex128`, ordered as
  `[spin, orbital, frequency]`.

It rejects files whose column count is not `1 + 4 * n_orb`, frequencies that
are not positive and strictly increasing, and frequencies that do not form a
fermionic Matsubara mesh
`omega_n = (2n + 1) * pi / beta`. No `DMFT.in`, `PARAMS` or `ctqmc.cix` input
is required.

## 3. Energy unit and chemical potential

All energies, including the frequencies in `delta.dat`, are in eV. The reader
performs no Hartree-to-eV conversion, because the C++ writer already stores
eV. The inverse temperature follows from the first frequency,

    beta = pi / omega[0]

in eV^-1.

All bath energies are measured relative to the chemical potential. No chemical
potential, double counting or impurity level is introduced during the fit; the
impurity level enters only through the hybridization function that the DMFT
code writes.

## 4. Fitting objective

The fit minimizes

    loss = sum_n w_n * |Delta_fit(i*omega_n) - Delta(i*omega_n)|**2

with

    w_n = (omega[0] / omega[n])**weight_power

using `scipy.optimize.least_squares` with `method="trf"` and a numerical
Jacobian. Real and imaginary parts are fitted simultaneously. `weight_power`
is a non-negative number; `0.0`, `1.0` and `2.0` are the intended choices.

The residual is divided by `sqrt(sum_n w_n |Delta(i*omega_n)|**2)` of the
fitting grid, so the cost equals the squared weighted relative error. Without
this normalization the `ftol` and `gtol` stopping criteria of `scipy` scale
with the strength of the channel, and a weak channel terminates after a single
evaluation with `success = True` and a large relative error.

`omega_max` restricts the frequencies that enter the objective, but the
returned `hyb_func_fit` is always rebuilt on the complete input mesh. The DMFT
code samples `n_omega = 100 / (pi * T * k_B)` Matsubara points, so the highest
frequency is of the order of 200 eV; `omega_max = 10` or `20` eV is a
reasonable starting point for narrowing the fit window. The fit needs at least
`2 * n_bath` frequencies inside the window, otherwise it is underdetermined
and an error is raised. The number of frequencies actually used is reported as
`n_fit_freq`.

### Initialization

Bath energies start on an equidistant grid

    eps_init = np.linspace(-energy_scale, energy_scale, n_bath)

with `energy_scale = 5.0` eV by default, and `eps_init = 0` for a single bath
orbital. `energy_scale` only sets the initial guess and is not an optimization
bound.

The couplings start from the first high-frequency moment

    M0 = lim(z -> infinity) z * Delta(z) = sum_p V_p**2

estimated from the last 10% of the *original* mesh as
`M0 = median(-omega * Im[Delta])`, which is independent of `omega_max`. The
initial couplings are `V_init = sqrt(M0 / n_bath)`. The moment is used for
initialization only; it is not enforced in the objective.

The causality check tolerates `Im[Delta] <= 1e-8 * max|Delta| + 1e-12`, so a
tail inside that tolerance can produce a marginally negative moment estimate.
Such a value is treated as zero instead of being rejected, which keeps the
moment step consistent with the causality check. Since
`sum_p V_p**2 >= -omega * Im[Delta(i*omega)]` holds for every frequency, the
maximum of `-omega * Im[Delta]` over the mesh is then used as a lower bound for
the initial coupling. A clearly non-causal tail is still rejected by
`check_causality()` itself, and the original data is never modified. If the
hybridization function is identically zero, `V = 0` is returned without
running the optimizer.

### Warm start

`eps_init` and `V_init` may be passed to `fit_hybridization()` to start from a
previous result, for example from the previous DMFT step. They must be given
together and both have shape `(n_bath,)`. This stage does not search previous
DMFT steps automatically.

## 5. Python API

```python
import sys
sys.path.insert(0, "/path/to/DMFT/utilities")
from bath_fitting import (
    read_rutgers_delta, fit_hybridization, fit_diagonal_hybridization,
    evaluate_hybridization,
)

omega, hyb_func = read_rutgers_delta(
    "dmft/charge_step1/dmft_step1/impurity0/delta.dat")

# one spin and orbital channel
result = fit_hybridization(omega, hyb_func[0, 0], n_bath=4, omega_max=20.0)
print(result.eps, result.V, result.weighted_relative_error)

# all channels of one impurity
fit = fit_diagonal_hybridization(omega, hyb_func, n_bath=4, spin_mode="shared")
print(fit.eps.shape, fit.V.shape, fit.hyb_func_fit.shape, fit.relative_error)
```

`evaluate_hybridization(z, eps, V)` evaluates the pole sum on any complex
frequency grid, not only on Matsubara frequencies.

`fit_hybridization()` returns a `BathFitResult` with `eps`, `V`, `hyb_func_fit`,
`success`, `message`, `status`, `n_evaluations`, `n_fit_freq`,
`weighted_relative_error`, `relative_error_full`, `low_frequency_error`,
`moment0` and `moment_error`. `n_evaluations` is the number of function
evaluations reported by SciPy, not the number of optimization iterations.

`fit_diagonal_hybridization()` returns a `DiagonalBathFitResult` with

- `eps` of shape `(2, n_orb, n_bath)`;
- `V` of shape `(2, n_orb, n_bath)`;
- `hyb_func_fit` of shape `(2, n_orb, n_freq)`;
- `channels`, indexed as `channels[spin][orbital]`, holding the
  `BathFitResult` of every channel;
- `spin_mode`, `n_orb`, `n_bath` and `success`;
- `relative_error`, computed directly from all spin, orbital and frequency
  entries of `hyb_func_fit` and `hyb_func`, rather than by averaging channel
  errors.

## 6. Spin modes and bath counting

- `separate` fits spin-up and spin-down independently.
- `shared` is intended for spin-degenerate calculations. The two spin blocks
  must agree within floating point error, otherwise an error is raised. The
  comparison is done per orbital, each against its own magnitude, so a weak
  orbital that differs between the two spins is not hidden by a strong one.
  Only one fit per orbital is performed and the result is copied to both
  blocks.

Equal spin blocks do not imply that the underlying DFT calculation used
`nspin == 1`; `spin_mode` has to be chosen by the user. With `n_orb = 5`,
`n_bath = 4` and `spin_mode = "shared"` the impurity is described by
`5 * 4 = 20` spatial bath orbitals, not 40. `spin_mode` is stored in
`bath.npz` so that a later Hamiltonian construction does not count the bath
twice. There is no bath coupling between different impurity orbitals, and no
multiprocessing or MPI is used.

## 7. Diagnostics

After the optimization the poles are sorted by increasing `eps`, `V` is
replaced by its absolute value and `hyb_func_fit` is rebuilt on the full mesh.
Each channel reports the following errors:

1. `weighted_relative_error` — `||sqrt(w) (Delta_fit - Delta)|| / ||sqrt(w) Delta||`
   on the fitting grid, corresponding to the fitting objective.
2. `relative_error_full` — the unweighted ratio on the complete frequency grid.
3. `low_frequency_error` — the unweighted ratio on the lowest 10 Matsubara
   points, or on all available points if there are fewer.
4. `moment_error` — `|sum(V**2) - M0|`.

The `DiagonalBathFitResult.relative_error` is the unweighted relative error
over all spin, orbital and frequency entries. Values accepted by
`np.allclose(..., rtol=1e-8, atol=1e-8)` are assigned zero error. Otherwise the
norm ratio is used, with infinity for a zero target norm and a nonzero residual.
The input hybridization function is checked for causality,
`Im[Delta(i*omega)] <= 0`,
allowing a small floating point tolerance; a clear violation raises an error
and the original data is never modified.

`scipy` reports `success = True` whenever the optimizer terminates normally,
which is not the same as a sufficiently accurate fit. Judge the quality from
the error measures above.

## 8. Command line interface

```bash
python /path/to/DMFT/utilities/bath_fitting.py \
    dmft/charge_step1/dmft_step1/impurity0/delta.dat \
    --n-bath 4 \
    --spin-mode shared \
    --weight-power 1 \
    --omega-max 20 \
    --energy-scale 5
```

Options: `--n-bath` (required), `--spin-mode`, `--weight-power`, `--omega-max`,
`--energy-scale`, `--max-nfev`, `--output-dir`.

The default output directory is `<delta_file.parent>/bath_fit/`. If the fitted
output path would overwrite the input file, the code instead writes
`delta_fit_output.dat` and issues a warning before writing any output file.
The original input is never overwritten.

The exit status is `0` when every channel converged, `1` when at least one
channel failed, and `2` for invalid input.

## 9. Output files

    bath_fit/
        bath.npz
        delta_fit.dat
        fit_report.json

`bath.npz` stores `omega`, `delta`, `delta_fit`, `eps`, `V`, `spin_mode`,
`n_orb`, `n_bath`, `energy_unit` (`"eV"`) and `beta`. `eps` and `V` use the
unified layout `[spin, orbital, bath_index]`; in `shared` mode the two spin
blocks are two representations of the same spatial bath.

`delta_fit.dat` uses exactly the format of the Rutgers `delta.dat`, so
`delta.dat` and `bath_fit/delta_fit.dat` can be compared directly. It is meant
for error analysis only and must not replace the CTQMC input at this stage.

`fit_report.json` records the fitting parameters and overall relative error,
together with each channel's error measures, optimizer status, number of
function evaluations and high-frequency moment estimate and error. It also
records the fitting wall time. A channel whose optimization failed is recorded
as failed and the CLI returns a non-zero exit status.

## 10. Tests

```bash
python -m unittest discover -s utilities -p test_bath_fitting.py -v
```

The tests use synthetic data only; neither DMFT nor DFT/CTQMC has to be run.

## 11. References

1. TRIQS `discretize_bath`,
   <https://triqs.github.io/triqs/latest/_modules/triqs/gfs/tools.html#discretize_bath>
2. A. Liebsch and N. Ishida, J. Phys.: Condens. Matter 24, 053201 (2012).
3. K. Mejuto-Zaera et al., Phys. Rev. B 101, 035143 (2020).

The method follows the TRIQS approach, but the implementation is independent.
