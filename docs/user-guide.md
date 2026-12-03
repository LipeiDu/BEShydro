# BEShydro user guide

BEShydro solves second-order (DNMR) relativistic dissipative fluid dynamics in (3+1)D Milne
coordinates $(\tau, x, y, \eta_s)$, with shear stress $\pi^{\mu\nu}$, bulk viscous pressure $\Pi$,
net baryon current $N^\mu$ and baryon diffusion current $n^\mu$. The equations are solved with the
Kurganov-Tadmor algorithm and second-order Runge-Kutta time stepping. Physics and numerics are
described in [arXiv:1906.11181](https://arxiv.org/abs/1906.11181) and
[arXiv:1608.06577](https://arxiv.org/abs/1608.06577); validation tests are in [validation.md](validation.md).

Contents: [Installation](#installation) · [Running](#running) · [Configuration](#configuration) ·
[Initial conditions](#initial-conditions) · [Equations of state](#equations-of-state) ·
[Output](#output) · [Units](#units)

---

## Installation

Requirements: a C++11 compiler, CMake ≥ 3.16, [GSL](https://www.gnu.org/software/gsl/),
[libconfig](https://hyperrealm.github.io/libconfig/), and optionally OpenMP.

```bash
git clone https://github.com/LipeiDu/BEShydro.git
cd BEShydro
cmake -S . -B build
cmake --build build -j
```

This produces `./beshydro` in the repository root.

* **macOS (Homebrew):** `brew install cmake gsl libconfig libomp`. CMake finds Homebrew's `libomp`
  for Apple clang automatically.
* **OSC (Pitzer):** `module load gcc/12.3.0 gsl/2.7.1 cmake/3.25.2`; libconfig is a system library.
* CMake options: `-DBESHYDRO_OPENMP=OFF` to build without OpenMP, `-DBESHYDRO_NATIVE=OFF` to drop
  `-march=native` (e.g. when the build and compute nodes differ).

## Running

```bash
OMP_NUM_THREADS=8 ./beshydro --config configs --output output --hydro
```

| option | meaning |
|---|---|
| `-c`, `--config DIR` | directory with `lattice.properties`, `ic.properties`, `hydro.properties` |
| `-o`, `--output DIR` | output directory (created if it does not exist) |
| `-h`, `--hydro` | run the hydrodynamic evolution |

The code must be started from the repository root: equation-of-state tables (`eos/`), transport
coefficient tables (`tables/`), test profiles (`tests/`) and user-supplied initial data (`input/`,
initial conditions 10, 11, 13) are read relative to it. The number of
threads is set with `OMP_NUM_THREADS`; results do not depend on it.

A run stops after `numProperTimePoints` steps or once all cells have dropped below the freeze-out
energy density; the log then ends with "All cells have dropped below freezeout energy density" or
"Step limit reached before all cells dropped below the freezeout energy density". Progress lines
(every `outputEveryNSteps` steps) appear in the log as they are written. At the end, the log summarizes the
numerical safety nets (cells without a physical solution that keep their previous values, first-order
Kurganov-Tadmor fluxes, capped $u^\tau$, non-finite dissipative currents set to zero), split into dilute cells, cells below the freeze-out energy
density and cells above it; in heavy-ion runs they fire often in the nearly empty cells around the fireball,
which is harmless, and a warning is printed if they fire above the freeze-out energy density (see the
[code overview](code-overview.md)).

## Configuration

The three files are in [libconfig](https://hyperrealm.github.io/libconfig/) syntax
(`key = value;`, the `;` is optional, strings in double quotes, `#` starts a comment). Missing keys
take the defaults below; a syntax error stops the run with the line number. Floating-point values
must be written with a decimal point (`2.0`, not `2`). [`configs/`](../configs) contains a
documented example, and every directory in [`tests/regression/`](../tests/regression) and
[`tests/validation/`](../tests/validation) is a complete working configuration.

### `lattice.properties`

| key | meaning | default |
|---|---|---|
| `numLatticePointsX`, `numLatticePointsY` | cells in $x$, $y$ | 128, 128 |
| `numLatticePointsRapidity` | cells in $\eta_s$ (1 for boost invariance) | 64 |
| `numProperTimePoints` | number of time steps | 10 |
| `latticeSpacingX`, `latticeSpacingY` | $\Delta x$, $\Delta y$ [fm] | 0.08 |
| `latticeSpacingRapidity` | $\Delta\eta_s$ | 0.3 |
| `latticeSpacingProperTime` | $\Delta\tau$ [fm] | 0.01 |

The grid is centred at $x = y = \eta_s = 0$. Use odd numbers of cells to have a cell at the centre.

### `ic.properties`

| key | meaning | default |
|---|---|---|
| `initialConditionType` | see [Initial conditions](#initial-conditions) | 2 |
| `initialEnergyDensity` | energy density scale $\mathcal{E}_0$ [fm$^{-4}$] | 1.0 |
| `initialBaryonDensity` | baryon density scale $n_0$ [fm$^{-3}$] | 0.0 |
| `numberOfNucleonsPerNuclei` | $A$ for the Glauber models | 208 |
| `scatteringCrossSectionNN` | $\sigma_{NN}$ [mb] | 62 |
| `impactParameter` | $b$ [fm] | 7 |
| `fractionOfBinaryCollisions` | binary-collision fraction in the two-component Glauber model | 0.5 |
| `rapidityMean`, `rapidityVariance` | half width of the flat region and Gaussian width of the longitudinal energy-density profile | 0.5, 0.5 |
| `bRapidityMean`, `bRapidityVariance1`, `bRapidityVariance2`, `bNorm` | peak position, inner/outer widths and normalization of the longitudinal baryon profile | 2.0, 0.2, 2.0, 1.0 |
| `energyCutOff`, `baryonCutOff` | background values for some initial conditions | 0.2, 0.1 |
| `initialBaryonDiffusionEta` | initial $n^\eta$ (Bjorken test) | 0.0 |
| `sourceType`, `numberOfSourceFiles` | dynamical sources (type 13) | 0, 30 |

### `hydro.properties`

**Physics**

| key | values | default |
|---|---|---|
| `shear`, `bulk`, `baryon`, `baryonDiffusion` | `0`/`1`: evolve $\pi^{\mu\nu}$, $\Pi$, $N^\mu$, $n^\mu$ | all `1` |
| `equationOfState` | see [Equations of state](#equations-of-state) | `"neos"` |
| `coordinates` | `"milne"`; `"cartesian"` only for ideal fluids with `numLatticePointsRapidity = 1` | `"milne"` |
| `initialProperTimePoint` | $\tau_0$ [fm] | 0.1 |
| `shearViscosityToEntropyDensity` | $\eta/s$ (constant) | 0.0796 |
| `freezeoutEnergyDensityGeV` | freeze-out energy density [GeV/fm$^3$] | 0.155 |
| `initializePimunuNavierStokes`, `initializePiNavierStokes` | `1`: start $\pi^{\mu\nu}$ / $\Pi$ at their Navier-Stokes values, `0`: at zero | 1, 1 |

Switched-off currents stay identically zero. `baryonDiffusion = 1` requires `baryon = 1`. With an
equation of state without baryon density, $N^\mu$ is evolved but does not affect the pressure.

**Transport coefficients.** Shear: $\tau_\pi = 5(\eta/s)/T$, $\beta_\pi = (\mathcal{E}+\mathcal{P})/5$.
Bulk: $\zeta/s(T)$ from Denicol *et al.*, PRC 80, 064901 (2009), $\beta_\Pi = 15(1/3 - c_s^2)^2(\mathcal{E}+\mathcal{P})$,
$\tau_\Pi = (\zeta/s)/[15(1/3-c_s^2)^2 T]$, $\lambda_{\Pi\pi} = 8(1/3-c_s^2)/5$. Baryon diffusion:

| key | meaning | default |
|---|---|---|
| `diluteEnergyDensityGeV` | dilute cells [GeV/fm$^3$]: $n^\mu$ is switched off smoothly where $T^{\tau\tau} - \pi^{\tau\tau}$ is below this, and $u^\tau$ is capped where $\mathcal{E}$ is below it (stabilizes dilute edges; `0.0` disables both) | 0.05 |
| `diluteMaxLorentzFactor` | the cap on $u^\tau$ in dilute cells | 10 |
| `cB` | $C_B$ in $\tau_n = C_B/T$ and in the kinetic-theory $\kappa_B$ | 0.2 |
| `kappaType` | $\kappa_B$: `0` kinetic theory, `1` holographic model (table in [`tables/baryon-diffusion/`](../tables/baryon-diffusion)), `2` AdS/CFT, `3` zero (no Navier-Stokes force), `4` test ($C_B n/\mu_B$; 3/16 with the Boltzmann EOS) | 0 |
| `baryonRelaxationTimeType` | `0`: $\tau_n = C_B/T$, `1`: $\tau_n = 9/(4n)$ | 0 |
| `delta_pipi`, `tau_pipi`, `lambda_piPi`, `tau_piw` | second-order shear coefficients $\delta_{\pi\pi}$, $\tau_{\pi\pi}$, $\lambda_{\pi\Pi}$, $\tau_{\pi\omega}$ | 0, 0, 1.2, 0 |
| `phi7` | $\varphi_7 \mathcal{P}$: adds $(\varphi_7/\tau_\pi)\,\pi^{\langle\mu}{}_\alpha\pi^{\nu\rangle\alpha}$ to the shear equation, with $\varphi_7 =$ `phi7`$/\mathcal{P}$ (DNMR massless Boltzmann gas: $9/70 = 0.128571$) | 0 |
| `delta_PiPi` | $\delta_{\Pi\Pi}$ | 0.666667 |
| `delta_nn`, `lambda_nn`, `tau_nw` | $\delta_{nn}$, $\lambda_{nn}$, $\tau_{n\omega}$ | 1, 0, 0 |

**Numerics and output**

| key | meaning | default |
|---|---|---|
| `fluxLimiterTheta` | generalized minmod limiter, $1 \le \theta \le 2$ | 1.8 |
| `regulation` | regulate dissipative currents where $\mathcal{E} \lesssim 0.15$ GeV/fm$^3$ | 1 |
| `outputEveryNSteps` | write snapshots every N steps | 100 |
| `freezeoutEveryNSteps` | freeze-out hypercubes span N time steps (MUSIC: `average_surface_over_this_many_time_steps`) | 10 |
| `freezeoutCellStepX` | ... and this many cells in $x$ and $y$ (MUSIC: `freeze_Ncell_x_step`) | 1 |
| `freezeoutCellStepEta` | ... and this many cells in $\eta_s$ (MUSIC: `freeze_Ncell_eta_step`) | 1 |
| `outputVariables` | list of quantities to write, e.g. `["e", "T", "ux", "pinn"]`; if absent, a set matching the enabled physics | |

Available output variables: `e p seq T rhob alphaB ut ux uy un ttt ttx tty ttn pitt pitx pity pitn
pixx pixy pixn piyy piyn pinn Pi Nbt nbtau nbx nby nbn muBT`.

## Initial conditions

| type | initial condition | notes |
|---|---|---|
| 0 | constant energy density | |
| 1 | Israel-Stewart Gubser flow with baryon diffusion | reads `tests/data/gubser/Gubser_InitialProfile_IS_Baryon.dat`, $201^2$ cells, $\Delta x = 0.05$ fm |
| 2 | optical Glauber | two-component $\mathcal{E}(x, y) \times$ longitudinal profile; baryons from wounded nucleons |
| 3 | ideal Gubser flow | reads `tests/data/gubser/Gubser_InitialProfile_ideal.dat` |
| 4 | Monte Carlo Glauber | |
| 5 | relativistic Sod shock tube | along $x$ |
| 6 | implosion in a box | |
| 7 | Rayleigh-Taylor instability | |
| 8 | Gaussian pulse | |
| 9 | 2D Sod shock tube | |
| 10 | $T^{\mu\nu}$ from `input/e.dat`, `input/p.dat`, `input/ut.dat`, … | one file per component |
| 11 | $T^{\mu\nu}$ from `input/Tmunu.dat` | |
| 12 | Gaussian profile | |
| 13 | dynamical sources | reads `input/dynamical-source/Sources<n>.dat` for the first `numberOfSourceFiles` steps |
| 14 | MUSIC comparison profile | reads `tests/validation/music/reference/musictest.dat` |
| 15 | Bjorken flow | uniform $\mathcal{E}_0$, $n_0$ |
| 16 | (1+1)D longitudinal expansion | double-Gaussian baryon density on a constant background |
| 17 | 3D Glauber from thickness functions $T_A$, $T_B$ | as MUSIC `Initial_profile = 11`, see below |

The fluid starts at rest ($u^\mu = (1, 0, 0, 0)$) unless the initial condition sets the flow.

### 3D Glauber from $T_A$, $T_B$ (type 17)

The same construction as MUSIC's `Initial_profile = 11` (`Init::initial_MCGlb_with_rhob`), used for
the RHIC BES calibration: from tabulated participant thickness functions $T_A(x,y)$, $T_B(x,y)$,

$$s = s_\mathrm{fac}\,[T_A f_A(\eta_s) + T_B f_B(\eta_s)],\qquad
n = n_\mathrm{norm}\,[T_A g_A(\eta_s) + T_B g_B(\eta_s)],$$

with $f_{A,B} = (1 \mp \eta_s/y_\mathrm{beam})\,H(\eta_s)$ for $|\eta_s| < y_\mathrm{beam}$, $H$ a plateau of
width `etaPlateau` with Gaussian fall-off `etaFallOff`, and $g_{A,B}$ asymmetric Gaussians centred at
$\mp$`etaBaryonPeak` with widths `etaBaryonWidthOuter` (outside) and `etaBaryonWidthInner` (inside),
normalized to $\tau_0\int g\,d\eta_s = 1$. The energy density follows from the EOS at $(s, n)$ by
bisection. The fluid starts at rest. $T_A$, $T_B$ are square tables (`thicknessGridPoints` per side,
`thicknessGridSpacing` apart, centred at 0, row index = $x$); the hydro transverse spacing must be a
multiple of it, with an odd number of cells.

| key | meaning | default |
|---|---|---|
| `thicknessFileA`, `thicknessFileB` | $T_A$, $T_B$ files, relative to the config directory | – |
| `thicknessGridPoints`, `thicknessGridSpacing` | their grid | 261, 0.1 |
| `collisionEnergy` | $\sqrt{s_{NN}}$ [GeV], $y_\mathrm{beam} = \mathrm{acosh}(\sqrt{s_{NN}}/2)$ | 19.6 |
| `etaPlateau`, `etaFallOff` | entropy plateau width and fall-off | 3.0, 0.25 |
| `entropyFactor`, `energyNorm` | $s_\mathrm{fac}$ and an overall factor on $\mathcal{E}$ | 5.56, 1.0 |
| `baryonNorm` | $n_\mathrm{norm}$ | 1.0 |
| `etaBaryonPeak`, `etaBaryonWidthOuter`, `etaBaryonWidthInner` | baryon profile | 1.7, 0.07, 0.93 |
| `initializeWithEntropy` | `1`: profile is $s$; `0`: profile is $\mathcal{E}$ (GeV/fm$^3$) | 1 |
| `baryonCutoffEnergyDensity` | cells with $\mathcal{E}$ below this [GeV/fm$^3$] are vacuum, $n = 0$ | $10^{-4}$ |

Far from the fireball the entropy falls off faster in $\eta_s$ than the baryon density, which would
leave cells with almost no energy but finite $n$ (outside the EOS); `baryonCutoffEnergyDensity` removes
them (about $10^{-5}$ of the baryon number at 19.6 GeV). The narrow outer baryon width (0.07 at
19.6 GeV) must be resolved: use $\Delta\eta_s \lesssim 0.08$.

## Equations of state

| `equationOfState` | | baryon density | tables |
|---|---|---|---|
| `"neos"` | NEOS-B, lattice QCD + hadron resonance gas (Monnai, Schenke, Shen, PRC 100, 024907), $\mu_Q = \mu_S = 0$ | yes | `eos/neosb/` |
| `"neos-bqs"` | NEOS-BQS: same, with $n_S = 0$ and $n_Q = 0.4\,n_B$ (MUSIC `EOS_to_use = 14`) | yes | `eos/neosbqs/` |
| `"conformal-baryon"` | massless quark-gluon gas, $\mathcal{P} = \mathcal{E}/3$ | yes | `eos/EOS3/` |
| `"boltzmann"` | massless Boltzmann gas, $T = \mathcal{E}/3n$ (analytic, for tests) | yes | – |
| `"wb"` | Wuppertal-Budapest parametrization | no | – |
| `"conformal"` | $\mathcal{P} = \mathcal{E}/3$, $T = (\mathcal{E}/13.9)^{1/4}$ ($N_c = 3$, $N_f = 2.5$) | no | – |

## Output

Snapshots are written every `outputEveryNSteps` steps as `<variable>_<tau>.dat`, e.g. `e_1.000.dat`,
one line per cell with columns $x$ [fm], $y$ [fm], $\eta_s$, value. `muBT_<tau>.dat` has
columns $x$, $y$, $\eta_s$, $\mu_B$, $T$.

`surface.dat` is the freeze-out hypersurface at `freezeoutEnergyDensityGeV`, found with
[Cornelius](https://arxiv.org/abs/1206.3371) for (2+1)D and (3+1)D grids, in the format read by
[iS3D](https://github.com/derekeverett/iS3D). One line per surface element:

| columns | content |
|---|---|
| 1–4 | position $\tau, x, y, \eta_s$ |
| 5–8 | normal vector $d\Sigma_\mu$ (including the factor $\tau$) |
| 9–12 | $u^\tau, u^x, u^y, u^\eta$ |
| 13–15 | $\mathcal{E}$, $T$, $\mathcal{P}$ |
| 16–25 | $\pi^{\tau\tau}, \pi^{\tau x}, \pi^{\tau y}, \pi^{\tau\eta}, \pi^{xx}, \pi^{xy}, \pi^{x\eta}, \pi^{yy}, \pi^{y\eta}, \pi^{\eta\eta}$ |
| 26 | $\Pi$ |
| 27–28 | $\mu_B$, $n$ |
| 29–32 | $n^\tau, n^x, n^y, n^\eta$ |

For (2+1)D grids the $\eta_s$ and $d\Sigma_\eta$ columns are 0.

The surface is searched on hypercubes of `freezeoutEveryNSteps` time steps and `freezeoutCellStepX`
× `freezeoutCellStepX` × `freezeoutCellStepEta` cells. Each element has $\mathcal{E}$ =
`freezeoutEnergyDensityGeV`; $n$ is interpolated multilinearly to its centroid, and $u^\mu$,
$\pi^{\mu\nu}$, $\Pi$, $n^\mu$ multilinearly with the corners also weighted by their energy density, so
that nearly empty corners (whose flow velocity is not meaningful) do not contribute; $u^\tau$ is then
fixed by $u^\mu u_\mu = 1$. Only two time slices of this coarse grid are kept in memory
(21 variables each). Hypercubes of 10 time steps give the same $\int d\Sigma_\mu u^\mu$ and
$\int d\Sigma_\mu u^\mu \mathcal{E}$ as single-step ones to 0.1 % in the regression cases, with
about a tenth of the elements. The file does not depend on the number of threads. If the run hits
`numProperTimePoints`, the surface is closed with the last time step.

## Units

Internally everything is in powers of fm: $\mathcal{E}, \mathcal{P}, \pi^{\mu\nu}, \Pi$ in fm$^{-4}$,
$n$ in fm$^{-3}$, $T$ and $\mu_B$ in fm$^{-1}$ (multiply by $\hbar c = 0.197327$ GeV fm for GeV).
`alphaB` is $\mu_B/T$. Components with an $\eta$ index carry the Milne factors, e.g. $u^\eta$ in
fm$^{-1}$, $\pi^{\eta\eta}$ in fm$^{-6}$. The configuration takes $\mathcal{E}_0$ in fm$^{-4}$ and
the freeze-out energy density in GeV/fm$^3$.
