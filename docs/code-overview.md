# BEShydro code overview

Notes for working on the code. For running it see the [user guide](user-guide.md); for the tests see
[validation.md](validation.md).

## Repository layout

```
CMakeLists.txt          build (GSL, libconfig, OpenMP)
src/, include/          the code
src/freezeout/          freeze-out surface finder (class FreezeOutFinder); #included into HydroPlugin.cpp
external/cornelius-1.3/ Cornelius surface finder (Huovinen and Holopainen), unmodified
configs/                documented example configuration
eos/                    equation-of-state tables (neosb = NEOS-B, neosbqs = NEOS-BQS, EOS3 = conformal with baryons)
tables/baryon-diffusion/ holographic baryon transport coefficients (kappaType = 1 only)
tests/regression/       small runs used to check that changes do not alter results
tests/validation/       the validation tests (configs, reference data, validate.py, figures.py)
tests/validation/notebooks/  original Mathematica notebooks of the validation tests
tests/data/gubser/      initial profiles of the Gubser tests (initialConditionType = 1, 3)
docs/                   this documentation
```

## Source files

| file | content |
|---|---|
| `Run.cpp` | `main()`: command line, configuration, output directory |
| `CommandLineArguments.cpp`, `Properties.cpp`, `LatticeParameters.cpp`, `InitialConditionParameters.cpp`, `HydroParameters.cpp` | reading the three `.properties` files |
| `Physics.cpp`, `Physics.h` | run-time physics/numerics/output options, global `physics` struct |
| `HydroPlugin.cpp` | `run()`: allocation, initialization, time loop, output, freeze-out |
| `DynamicalVariables.cpp/.h` | variable layout, memory, $T^{\tau\mu}$/$N^\tau$ from primary variables, ghost cells |
| `InitialConditions.cpp` | dispatcher, Navier-Stokes initialization, Glauber/MC-Glauber, file input, dynamical sources |
| `TestInitialConditions.cpp` | analytic and test initial conditions (Bjorken, Gubser, Sod, ...) |
| `GlauberModel.cpp`, `MonteCarloGlauberModel.cpp` | nuclear thickness, wounded nucleons |
| `FullyDiscreteKurganovTadmorScheme.cpp` | Runge-Kutta step: `rungeKutta2()` and the Euler-step kernels |
| `SemiDiscreteKurganovTadmorScheme.cpp` | KT numerical flux: limiter, half-site extrapolation, flux functions, propagation speeds |
| `SourceTerms.cpp` | source terms of $T^{\tau\mu}$, $N^\tau$ (Milne geometry, dissipative gradients) and the relaxation equations of $\pi^{\mu\nu}$, $\Pi$, $n^\mu$ |
| `PrimaryVariables.cpp` | root solver: $(\mathcal{E}, n, u^\mu)$ from the conserved variables |
| `RegulationScheme.cpp` | regulation of dissipative currents in dilute regions |
| `EquationOfState.cpp` | EOS tables and functions $\mathcal{P}, T, \mu_B/T, c_s^2, \partial\mathcal{P}/\partial\mathcal{E}, \partial\mathcal{P}/\partial n$ |
| `TransportCoefficients.cpp` | $\zeta/s(T)$, $\kappa_B$ parametrizations |
| `DynamicalSources.cpp` | external source terms (initial condition 13) |
| `FileIO.cpp` | writing snapshots |

## Evolved variables

All components have a fixed slot (`DynamicalVariables.h`); components of switched-off currents stay zero.

| index | variable |
|---|---|
| 0–3 | $T^{\tau\tau}, T^{\tau x}, T^{\tau y}, T^{\tau\eta}$ |
| 4–13 | $\pi^{\tau\tau}, \pi^{\tau x}, \pi^{\tau y}, \pi^{\tau\eta}, \pi^{xx}, \pi^{xy}, \pi^{x\eta}, \pi^{yy}, \pi^{y\eta}, \pi^{\eta\eta}$ |
| 14 | $\Pi$ |
| 15 | $N^\tau$ |
| 16–19 | $n^\tau, n^x, n^y, n^\eta$ |

Arrays are stored column-major including two ghost cells on each side,
`s = columnMajorLinearIndex(i, j, k, nx+4, ny+4)` with interior cells `i = 2 … nx+1`. Ghost cells copy
the nearest interior cell (outflow boundaries).

## One time step

`rungeKutta2()` (Heun's method):

1. **Predictor.** `eulerStepKernelSource` (local source terms, including the relaxation equations) and
   `eulerStepKernelX/Y/Z` (KT fluxes plus gradient terms of the dissipative currents) give `qS = q + Δτ·L(q)`.
2. `setInferredVariablesKernel(qS)`: in dilute cells $n^\mu$ is first switched off (see below); then the
   root solver for $\mathcal{E}$, $n$, $u^\mu$, `regulateDissipativeCurrents` and `setGhostCells`.
3. **Corrector.** The same kernels evaluated on `qS`, then `convexCombinationEulerStepKernel` forms
   `Q = (q + qS + Δτ·L(qS))/2`, followed again by the root solver, regulation and ghost cells.

The KT flux (`flux()`) reconstructs the conserved variables at cell interfaces with the generalized
minmod limiter (`fluxLimiterTheta`) and needs the flow velocity there, so it calls the root solver on the
reconstructed states. If a reconstructed state has no physical solution (typically next to a steep,
dilute edge), that interface falls back to first order, and if even the cell averages have none, the
cell's own primary variables are used. As in MUSIC (`Reconst`), a cell with
$T^{\tau\tau} - \pi^{\tau\tau} < 10^{-10}$ fm$^{-4}$ is vacuum ($\mathcal{E} = 10^{-10}$ fm$^{-4}$, $n = 0$, at rest),
and a cell without physical solution (including a non-finite pressure, temperature or $u^\mu$) keeps its
previous $\mathcal{E}$, $n$, $u^\mu$; the regulator sets non-finite dissipative currents to zero. At the end of the
run the log reports how often these safety nets fired, split by the energy density of the cell (dilute,
$\mathcal{E} <$ `diluteEnergyDensityGeV`; intermediate, below the freeze-out energy density; dense). In a
3D heavy-ion run they fire often, but in the nearly empty cells around the fireball: for a coarse Au+Au
run at 19.6 GeV about 8% of the cell updates keep their previous values and 10% of the interface fluxes are
first order, more than 99.9% of them in dilute cells and none above the freeze-out energy density.
Recomputing $T^{\tau\mu}$ of kept cells, scaling the reconstruction towards the cell average, or adding
the sound speed to the KT propagation speed did not reduce these numbers and left the surface unchanged.
Events in dense cells print a warning; they mean the run is under-resolved or unstable.

The root solver finds $|\vec v|$ from $v = M/(M^0 + \mathcal{P}(\mathcal{E}, n) + \Pi)$ with
$\mathcal{E} = M^0 - v M$, $n = N^0\sqrt{1 - v^2}$. The root lies in $[0, M/M^0]$; Newton steps that leave
this bracket are replaced by bisection, so the solve converges in at most 100 iterations. For
$v > 0.56$ it switches to $u^\tau$ as the unknown, with the bracketed $v$ as fallback.

$n = (N^\tau - n^\tau)/u^\tau$ uses the diffusion current before `regulateDissipativeCurrents` has acted
on it. In dilute cells this lets $n$, hence $\mu_B/T$ and its gradients, and hence $n^\mu$ grow from one
stage to the next without bound. Therefore $n^\mu$ is multiplied by a smooth factor that goes from 0 at
$T^{\tau\tau} - \pi^{\tau\tau} = 0$ to 1 well above `diluteEnergyDensityGeV` (default 0.05 GeV/fm$^3$,
width a fifth of it) before the root solver is called.

At the edges of the fireball, nearly empty cells can be driven to ultra-relativistic velocities; their
energy in the lab frame grows like $\mathcal{E} (u^\tau)^2$ and, at the forward/backward corners of a 3D
fireball, this ran away to $10^4$ GeV/fm$^3$. Therefore, where $\mathcal{E}$ is below
`diluteEnergyDensityGeV` after the root solver, $u^\tau$ is capped at `diluteMaxLorentzFactor` (keeping the
direction of $\vec u$), and $T^{\tau\mu}$, $N^\tau$ of the cell are recomputed from $(\mathcal{E}, n, u^\mu)$.

## Making changes

* **Run the regression suite before and after a change.** Results are deterministic and independent of
  the number of threads, so a refactoring should give `0 problems` with `--rtol 0`:

  ```bash
  tests/regression/run.sh ./beshydro /tmp/ref     # with the old build
  tests/regression/run.sh ./beshydro /tmp/new     # with the new build
  python3 tests/regression/compare.py /tmp/ref /tmp/new --rtol 0
  ```

  For a change that is meant to alter results, look at which cases and where (e.g. only dilute cells),
  and rerun the validation tests.
* **A new configuration key:** add it to the struct and loader of the corresponding file
  (`Physics.cpp` for physics/numerics/output), give it a default that keeps the old behaviour, and
  document it in `configs/` and the user guide.
* **A new initial condition:** write `setXxxInitialCondition()` in `InitialConditions.cpp` (or
  `TestInitialConditions.cpp` for test setups), declare it in `InitialConditions.h`, and add a `case` in
  `setInitialConditions()`. Set $\mathcal{E}$, $\mathcal{P}$, $n$ and $u^\mu$ on the interior cells;
  dissipative currents may be left at zero or set via the Navier-Stokes helpers.
* **A new output variable:** add it to the table in `outputArray()` in `HydroPlugin.cpp`.
* **Physics switches** are read through the global `physics` (`physics.shear`, `physics.eos`, …); there
  are no compile-time switches.

## Known limitations

* Milne coordinates only; `coordinates = "cartesian"` merely removes the geometric source terms and is
  allowed for ideal fluids with a single cell in $\eta_s$.
* The freeze-out finder works only for (2+1)D and (3+1)D grids.
* $\eta/s$ is constant; $\zeta/s(T)$ is fixed to the parametrization in `TransportCoefficients.cpp`.
