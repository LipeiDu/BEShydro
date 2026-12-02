# BEShydro code validation

This page collects the standard tests of **BEShydro**: comparisons with exact and semi-analytic
solutions of relativistic (dissipative) fluid dynamics and with the independent code MUSIC. They
are the tests of Sec. 5 of the [user manual](BEShydro_User_Manual.pdf) and of
[arXiv:1906.11181](https://arxiv.org/abs/1906.11181), set up so that each one is a configuration
directory in [`tests/validation/`](../tests/validation) and needs no change to the source code.

In every figure the reference solution is drawn as a thick translucent line and the BEShydro result
as a dashed line of the same colour.

| Test | Physics exercised | Reference | Agreement |
|---|---|---|---|
| [Riemann problem](#1-riemann-problem) | ideal fluid, shocks and rarefactions, passive baryon density | exact solution | 0.5 % (L1) in $\mathcal{P}$, $n$ |
| [Bjorken flow](#2-bjorken-flow) | shear, bulk, baryon diffusion; non-conformal EOS | semi-analytic (ODEs) | ≤ 0.13 % in all quantities |
| [Gubser flow](#3-gubser-flow) | (2+1)D shear and baryon diffusion with transverse flow | semi-analytic | 0.6 % in $\mathcal{E}$, $n$, $u^x$; 2–6 % in $\pi^{\mu\nu}$, $n^\eta$ |
| [Comparison with MUSIC](#4-comparison-with-music) | longitudinal dynamics with baryon diffusion, lattice-QCD EOS | MUSIC | 1–3 % (L1) |
| [Longitudinal expansion](#5-longitudinal-expansion-with-baryon-diffusion) | (1+1)D baryon diffusion | conservation law | baryon number conserved to $10^{-8}$ |

## Reproducing

From the repository root, after building (`cmake -S . -B build && cmake --build build`):

```bash
tests/validation/run.sh ./beshydro /tmp/val                      # runs the five tests (~1.5 min with 4 threads)
python3 tests/validation/validate.py /tmp/val                    # prints the deviations below
python3 tests/validation/validate.py /tmp/val --plots docs/validation   # redraws the figures (needs matplotlib)
```

`validate.py` needs only numpy. It contains the reference solutions, ported from the Mathematica
notebooks in [`tests/Plotting/`](../tests/Plotting); the Bjorken reference uses the same
equation of state and $\zeta/s(T)$ as the code, so that only the numerical solution of the
equations of motion is tested. Deviations quoted below are $\sum|f_\mathrm{num}-f_\mathrm{ref}|/\sum|f_\mathrm{ref}|$
over the plotted range ("L1") unless stated otherwise.

---

## 1. Riemann problem

Relativistic Sod shock tube in Cartesian coordinates for an ideal fluid with conformal EOS
$\mathcal{P} = \mathcal{E}/3$ and a passively advected baryon density. Initial state: $\mathcal{P} = 1$,
$n = 1$ for $x < 0$ and $\mathcal{P} = 0.0625$, $n = 0.125$ (fm units) for $x > 0$, fluid at rest.
The exact solution consists of a rarefaction wave moving left, a contact discontinuity (visible in $n$)
and a shock moving right.

Setup ([`riemann/`](../tests/validation/riemann)): 401 cells, $\Delta x = 0.05$ fm, $\Delta t = 0.005$ fm,
flux limiter $\theta = 1$, `coordinates = "cartesian"`, `equationOfState = "conformal"`.

![Riemann problem](validation/riemann.png)

| $t$ [fm] | $\mathcal{P}$ | $u^x/u^\tau$ | $n$ |
|---|---|---|---|
| 2 | 0.51 % | 6.1 % | 0.50 % |
| 4 | 0.56 % | 3.5 % | 0.54 % |
| 8 | 0.59 % | 1.6 % | 0.55 % |

The plateaus and wave speeds are reproduced; the differences come from the numerical smearing of
the shock and contact discontinuity over a few cells, which is why the relative error in the velocity
decreases as the waves spread out.

## 2. Bjorken flow

Boost-invariant longitudinal expansion with shear stress, bulk viscous pressure and baryon diffusion,
Wuppertal-Budapest EOS and the temperature-dependent $\zeta/s$ of Denicol *et al.* The equations of
motion reduce to ordinary differential equations in $\tau$ for $\mathcal{E}$, $\Pi$,
$\pi \equiv -\tau^2\pi^{\eta\eta}$, $n$ and $n^\eta$, which `validate.py` integrates from the code's
values at $\tau_0 = 0.25$ fm.

Setup ([`bjorken/`](../tests/validation/bjorken)): $T_0 = 4.5\ \mathrm{fm}^{-1}$
($\mathcal{E}_0 = 5391\ \mathrm{fm}^{-4}$), $n_0 = 500\ \mathrm{fm}^{-3}$, $n^\eta_0 = 10\ \mathrm{fm}^{-4}$,
$\eta/s = 0.2$, Navier-Stokes initial $\pi^{\mu\nu}$, $\Pi_0 = 0$; $\delta_{\pi\pi} = 4/3$,
$\tau_{\pi\pi} = 10/7$, $\lambda_{\pi\Pi} = 1.2$, $C_B = 4$ ($\tau_n = C_B/T$), $\delta_{nn} = 1$,
$\lambda_{nn} = 0.6$; no Navier-Stokes driving force for $n^\mu$ ($\kappa_B = 0$), so $n^\eta$ relaxes
freely; regulation off.

![Bjorken flow](validation/bjorken.png)

| quantity | max. deviation |
|---|---|
| $\mathcal{E}$ | 0.009 % |
| $\pi$ | 0.13 % |
| $\Pi$ | 0.08 % of its maximum |
| $n$ | $4\times 10^{-10}$ |
| $n^\eta$ | 0.12 % |

## 3. Gubser flow

Gubser flow is boost invariant with azimuthally symmetric transverse expansion. For a conformal fluid,
second-order viscous hydrodynamics with baryon diffusion reduces to ordinary differential equations in
de Sitter time $\rho$; the semi-analytic solution is mapped back to $(\tau, x, y)$.

Setup ([`gubser/`](../tests/validation/gubser)): $201\times 201$ cells, $\Delta x = 0.05$ fm, $\tau_0 = 1$ fm,
initial profile `tests/Gubser-test/Gubser_InitialProfile_IS_Baryon.dat` ($T_0 = 1.2\ \mathrm{fm}^{-1}$,
$n = 50\ \mathrm{fm}^{-3}$ and $n^\eta = 20\ \mathrm{fm}^{-4}$ at $\rho = 0$), conformal EOS
($N_c = 3$, $N_f = 2.5$), $\eta/s = 0.2$, $\delta_{\pi\pi} = 4/3$, $\tau_{\pi\pi} = 0$, $C_B = 4$,
$\delta_{nn} = 1$, $\lambda_{nn} = 0.6$, $\kappa_B = 0$, $\theta = 1.8$, regulation off.

![Gubser flow](validation/gubser.png)

| $\tau$ [fm] | $\mathcal{E}$ | $n$ | $u^x$ | $\pi^{xx}$ | $\pi^{\eta\eta}$ | $n^\eta$ |
|---|---|---|---|---|---|---|
| 1.5 | 0.29 % | 0.23 % | 0.29 % | 3.2 % | 2.4 % | 0.97 % |
| 2.0 | 0.59 % | 0.44 % | 0.49 % | 6.1 % | 4.2 % | 1.8 % |

The larger relative deviations of $\pi^{xx}$ and $\pi^{\eta\eta}$ are where these quantities are small and
change sign (the profiles themselves overlap in the figure).

## 4. Comparison with MUSIC

(1+1)D longitudinal evolution with baryon diffusion, starting from the same initial profile
(`tests/MUSIC-test/musictest.dat`) and compared with MUSIC results stored in `tests/MUSIC-test/`.

Setup ([`music/`](../tests/validation/music)): 695 cells, $\Delta\eta_s = 0.02$, $\tau_0 = 1$ fm,
NEOS-B equation of state, ideal for $T^{\mu\nu}$, baryon diffusion with
$\kappa_B = C_B n/\mu_B$, $\tau_n = C_B/T$, $C_B = 0.2$, $\delta_{nn} = \lambda_{nn} = 0$.

![Comparison with MUSIC](validation/music.png)

| $\tau$ [fm] | $\mathcal{E}$ | $n$ |
|---|---|---|
| 2 | 0.9 % | 0.6 % |
| 5 | 2.2 % | 1.5 % |
| 10 | 2.8 % | 2.6 % |
| 20 | 2.2 % | 3.0 % |

The equation of state used for the stored MUSIC run is not recorded in the repository; part of the
few-percent difference at late times may come from differences in the EOS tables of the two codes.

## 5. Longitudinal expansion with baryon diffusion

(1+1)D longitudinal expansion of a massless Boltzmann gas with two baryon-density bumps, which spread
through baryon diffusion ($\kappa_B = 3/16$, $\tau_n = 9/(4n)$). The reference for this test is a
direct numerical solution of the same partial differential equations in Mathematica
([`Test_LongitudinalExpansion.nb`](../tests/Plotting/Test_LongitudinalExpansion.nb)), which is not
reproduced here. As a check that does not need it, the total baryon number
$\tau\int N^\tau\, d\eta_s$ is conserved to better than $10^{-8}$ up to $\tau = 8$ fm.

Setup ([`longitudinal/`](../tests/validation/longitudinal)): 401 cells, $\Delta\eta_s = 0.02$, $\tau_0 = 1$ fm,
`equationOfState = "boltzmann"`, `kappaType = 4`, `baryonRelaxationTimeType = 1`.

![Longitudinal expansion](validation/longitudinal.png)

---

## Notes

* **Fixed in this version:** a stabilization for dilute regions in the primary-variable solver used the
  baryon density of an earlier Runge-Kutta stage, which is zero at the first time step. As a result the
  initial $n^\mu$ was halved in the first step. Runs that start with $n^\mu = 0$ were essentially
  unaffected; with the fix, $n^\eta$ in the Bjorken and Gubser tests agrees with the semi-analytic
  solutions.
* The figures were produced with the code at the commit that contains this file, on macOS with Apple
  clang and 4 OpenMP threads (results are identical for any number of threads).
