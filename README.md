# BEShydro

**BEShydro** is a (3+1)-dimensional diffusive relativistic hydrodynamic code which solves the equations of motion of second-order Denicol-Niemi-Molnar-Rischke (DNMR) theory, including bulk and shear viscous currents and baryon diffusion currents.

Instructions on how to use the code can be found in [`docs/BEShydro_User_Manual.pdf`](docs/BEShydro_User_Manual.pdf) (LaTeX source in `docs/main.tex`; it predates the run-time configuration described below). Physics and design of the code can be found in the user manual and the following references:
*  _Massively parallel simulations of relativistic fluid dynamics on graphics processing units with CUDA_, Dennis Bazow, Ulrich W. Heinz and Michael Strickland, Comput.Phys.Commun. 225 (2018) 92-113, [arXiv:1608.06577](http://inspirehep.net/record/1482957);
*  _(3+1)-dimensional dissipative relativistic fluid dynamics at non-zero net baryon density_, Lipei Du and Ulrich W. Heinz, [arXiv:1906.11181](http://inspirehep.net/record/1741415).

## Building

Requirements: a C++11 compiler, CMake ≥ 3.16, [GSL](https://www.gnu.org/software/gsl/), [libconfig](https://hyperrealm.github.io/libconfig/), and optionally OpenMP (on macOS with Apple clang: `brew install libomp`).

```bash
cmake -S . -B build
cmake --build build -j
```

This produces `./beshydro` in the repository root.

## Running

```bash
./run.sh 4 rhic-conf output   # threads, config directory, output directory
```

or directly `./beshydro --config rhic-conf --output output --hydro`. The run must start from the repository root, since equation-of-state tables (`eos/`) and inputs (`input/`, `tests/`) are read relative to it.

## Configuration

A run reads three files from the config directory:

- `lattice.properties` – grid size and spacings, number of time steps
- `ic.properties` – initial condition type and its parameters
- `hydro.properties` – transport coefficients, **which currents are evolved**, equation of state, and output

Physics and output options in `hydro.properties` (no recompilation needed):

| key | values | default |
|---|---|---|
| `shear`, `bulk`, `baryon`, `baryonDiffusion` | `0` / `1` | all `1` |
| `equationOfState` | `"neos"`, `"conformal-baryon"`, `"wb"`, `"conformal"`, `"boltzmann"` | `"neos"` |
| `outputEveryNSteps` | integer | `100` |
| `freezeoutEveryNSteps` | integer | `10` |
| `outputVariables` | list of names, e.g. `["e", "T", "pinn"]` | set matching the enabled physics |
| `coordinates` | `"milne"`, `"cartesian"` (ideal fluid, one cell in η) | `"milne"` |
| `fluxLimiterTheta` | 1 – 2 | `1.8` |
| `regulation` | `0` / `1` | `1` |
| `delta_pipi`, `tau_pipi`, `delta_PiPi`, `lambda_piPi`, `tau_piw`, `delta_nn`, `lambda_nn`, `tau_nw` | numbers | see `rhic-conf/hydro.properties` |
| `kappaType` | `0`–`4` (kinetic, table, AdS/CFT, zero, MUSIC test) | `0` |
| `baryonRelaxationTimeType` | `0`: τ_n = c_B/T, `1`: τ_n = 9/(4n) | `0` |

See `rhic-conf/hydro.properties` for the documented defaults.

## Regression tests

```bash
tests/regression/run.sh ./beshydro /tmp/new          # run all cases
python3 tests/regression/compare.py /tmp/ref /tmp/new # compare against a reference run
```

The cases cover full DNMR with baryon diffusion (`bjorken`, `longitudinal`, `glauber2d`, `gaussian3d`), viscous without baryon (`glauber2d-viscous`), diffusion only (`longitudinal-diffusion`, `gubser` with the conformal EOS) and ideal hydro (`bjorken-ideal`).

## Validation tests

Results and figures: [`docs/validation.md`](docs/validation.md).

The tests of the user manual (Sec. 5) are set up as config directories in `tests/validation/`
(`riemann`, `bjorken`, `gubser`, `longitudinal`, `music`); no source edits are needed.

```bash
tests/validation/run.sh ./beshydro /tmp/val
python3 tests/validation/validate.py /tmp/val            # add --plots docs/validation to redraw the figures (needs matplotlib)
```

`validate.py` needs only numpy. It compares with the exact Riemann solution, the Bjorken and
Gubser semi-analytic solutions (ported from the notebooks in `tests/Plotting/`) and the MUSIC
results in `tests/MUSIC-test/`; for the longitudinal test it checks baryon-number conservation
(its reference is a Mathematica PDE solution, `tests/Plotting/Test_LongitudinalExpansion.nb`).

This code is based on a CPU version of **GPU-VH** developed by [arXiv:1608.06577](http://inspirehep.net/record/1482957). If you use **BEShydro**, please cite the papers above.

**Please give credits to other works where they should be given.**
