# BEShydro

**BEShydro** is a (3+1)-dimensional diffusive relativistic hydrodynamic code which solves the equations
of motion of second-order Denicol-Niemi-Molnar-Rischke (DNMR) theory, including shear and bulk viscous
currents and baryon diffusion currents. It is written for heavy-ion collisions at the RHIC Beam Energy
Scan, where the net-baryon density and its diffusion matter. The equations are solved in Milne
coordinates $(\tau, x, y, \eta_s)$ with the Kurganov-Tadmor algorithm, and the freeze-out surface is
written in the format read by [iS3D](https://github.com/derekeverett/iS3D).

## Quick start

Requirements: a C++11 compiler, CMake ≥ 3.16, [GSL](https://www.gnu.org/software/gsl/),
[libconfig](https://hyperrealm.github.io/libconfig/), optionally OpenMP
(macOS: `brew install cmake gsl libconfig libomp`).

```bash
cmake -S . -B build && cmake --build build -j
./beshydro --config configs --output output --hydro
```

Everything — which currents are evolved, equation of state, transport coefficients, numerics and
output — is set in the three configuration files; no recompilation is needed.

## Documentation

* [User guide](docs/user-guide.md): installation, running, all configuration keys, initial conditions,
  equations of state, output formats, units
* [Validation](docs/validation.md): Riemann problem, Bjorken and Gubser flow, longitudinal expansion and
  comparison with MUSIC, with figures and reproduction instructions
* [Code overview](docs/code-overview.md): source layout, algorithm, how to make and check changes

## Tests

```bash
tests/regression/run.sh ./beshydro /tmp/new                    # regression runs
python3 tests/regression/compare.py /tmp/ref /tmp/new          # compare with a reference run
tests/validation/run.sh ./beshydro /tmp/val                    # validation tests
python3 tests/validation/validate.py /tmp/val                  # compare with reference solutions
```

## Au+Au collisions at 19.6 GeV

![Au+Au 19.6 GeV, 0-10 %: BEShydro+iS3D+UrQMD compared with PHOBOS and STAR](docs/figures/model_data_AuAu19.6_0-10.png)

BEShydro is used in a multistage simulation of Au+Au collisions at $\sqrt{s_{NN}} = 19.6$ GeV, 0–10 %
centrality: a 3D Glauber initial condition from event-averaged participant thickness functions
(`initialConditionType = 17`), BEShydro with $\eta/s = 0.1$ and the NEOS-BQS equation of state,
particlization at $\mathcal{E} = 0.35$ GeV/fm$^3$ with iS3D, and the hadronic afterburner UrQMD. A single
smooth hydrodynamic evolution is computed; its freeze-out surface is sampled 800 times with iS3D, and
each sample is evolved with UrQMD and analyzed as in the STAR measurements. Baryon diffusion and the
$\phi_7$ term are off in this run. The initial-condition and hydrodynamic parameters are taken from

* L. Du, H. Gao, S. Jeon and C. Gale, "Rapidity scan with multistage hydrodynamic and statistical thermal
  models," Phys. Rev. C **109**, 014907 (2024).
  [arXiv:2302.13852](https://arxiv.org/abs/2302.13852);
  [DOI:10.1103/PhysRevC.109.014907](https://doi.org/10.1103/PhysRevC.109.014907).
* L. Du, "Bulk medium properties of heavy-ion collisions from the beam energy scan with a multistage
  hydrodynamic model," Phys. Rev. C **110**, 014904 (2024).
  [arXiv:2401.00596](https://arxiv.org/abs/2401.00596);
  [DOI:10.1103/PhysRevC.110.014904](https://doi.org/10.1103/PhysRevC.110.014904).

The figure compares the charged-hadron pseudorapidity distribution with PHOBOS (0–6 %), and the
midrapidity yields and transverse-momentum spectra of $\pi^+$, $K^+$, $p$ and $\bar p$ with STAR
(0–10 %, average of the published 0–5 % and 5–10 % results):

* B. B. Back *et al.* (PHOBOS Collaboration), "The significance of the fragmentation region in
  ultrarelativistic heavy ion collisions," Phys. Rev. Lett. **91**, 052303 (2003).
  [arXiv:nucl-ex/0210015](https://arxiv.org/abs/nucl-ex/0210015);
  [DOI:10.1103/PhysRevLett.91.052303](https://doi.org/10.1103/PhysRevLett.91.052303).
* L. Adamczyk *et al.* (STAR Collaboration), "Bulk properties of the medium produced in relativistic
  heavy-ion collisions from the beam energy scan program," Phys. Rev. C **96**, 044904 (2017).
  [arXiv:1701.07065](https://arxiv.org/abs/1701.07065);
  [DOI:10.1103/PhysRevC.96.044904](https://doi.org/10.1103/PhysRevC.96.044904).

The identified-hadron yields and spectra
agree with STAR within the experimental uncertainties; $dN_\mathrm{ch}/d\eta$ lies about 10 % below the
more central PHOBOS class at midrapidity. Protons include weak-decay feed-down, as in the STAR data.
The measurements and reference curves are collected in
[bes-hydro-calibration](https://github.com/LipeiDu/bes-hydro-calibration); the figure is made by
[docs/figures/make_model_data_figure.py](docs/figures/make_model_data_figure.py).

## Evolution of a single event

![Temperature and baryon chemical potential at eta_s = 0](docs/figures/evolution_transverse.gif)

![Temperature and baryon chemical potential in the x-eta_s plane](docs/figures/evolution_longitudinal.gif)

Temperature and baryon chemical potential of one fluctuating Au+Au event at $\sqrt{s_{NN}} = 19.6$ GeV
(nucleon positions sampled with a Monte Carlo Glauber model, impact parameter 3 fm, otherwise the
settings above), in the transverse plane
at $\eta_s = 0$ (top) and in the reaction plane $y = 0$ as a function of space-time rapidity (bottom). The
black line is the freeze-out surface, $\mathcal{E} = 0.35$ GeV/fm$^3$; the fluid fades out below it. The
hot spots of the initial state dissolve within about 2 fm/$c$, and the net baryons deposited near
$\eta_s \approx \pm 1.7$ by baryon stopping expand and cool with the fireball. The NEOS-BQS table
stores $\mu_B = 0.6$ GeV wherever the true value would be higher, hence the flat maximum at early times.
How the movies are made is described in [docs/figures](docs/figures/README.md).

## History and credits

BEShydro grew out of **cpu-vh**, a CPU version of the GPU code **GPU-VH** by Dennis Bazow, Ulrich Heinz and
Michael Strickland [1]. Lipei Du and Ulrich Heinz extended it to non-zero net-baryon density, with baryon
diffusion, equations of state at finite chemical potential, and the second-order DNMR couplings between
the dissipative currents [2]; the code was developed in 2019–2021. Derek Everett implemented the
[Cornelius](https://arxiv.org/abs/1206.3371) freeze-out surface finder [3] in the code.

In 2026 the code was cleaned up for public release, with the help of AI (Claude Code). The changes:

* removed the Hydro+, critical-point and jet-medium code; CMake build; fixed an OpenMP race;
* physics options, equation of state, transport coefficients and output selected at run time instead of
  at compile time;
* conventional source layout (`src/`, `include/`, `configs/`, `tables/`, `external/`); unused data removed;
* regression (`tests/regression`) and validation (`tests/validation`) suites; outputs are bit-identical
  before and after the restructuring, and the validation tests reproduce the analytic and MUSIC reference
  solutions ([docs/validation.md](docs/validation.md));
* 3D Glauber initial condition from the participant thickness functions $T_A$, $T_B$ and the NEOS-BQS
  equation of state, for runs with the calibrated parameters above;
* coarse-grained, parallel freeze-out surface finder whose output does not depend on the number of threads;
* robust recovery of the primary variables in nearly empty cells, and an end-of-run report of how often
  the safety nets acted, split by the cell energy density;
* negative net-baryon density handled by charge-conjugation symmetry of the equation of state, and the
  kinetic-theory baryon diffusion coefficient kept non-negative (no anti-diffusion in dilute cells);
* optional $\phi_7$ term of the DNMR shear equation (key `phi7`).

## How to cite

If you use **BEShydro**, please cite Refs. [1, 2], and Ref. [3] for the freeze-out surface.

1. D. Bazow, U. Heinz and M. Strickland, "Massively parallel simulations of relativistic fluid dynamics on
   graphics processing units with CUDA," Comput. Phys. Commun. **225**, 92 (2018).
   [arXiv:1608.06577](https://arxiv.org/abs/1608.06577);
   [DOI:10.1016/j.cpc.2017.01.015](https://doi.org/10.1016/j.cpc.2017.01.015).
2. L. Du and U. Heinz, "(3+1)-dimensional dissipative relativistic fluid dynamics at non-zero net baryon
   density," Comput. Phys. Commun. **251**, 107090 (2020).
   [arXiv:1906.11181](https://arxiv.org/abs/1906.11181);
   [DOI:10.1016/j.cpc.2019.107090](https://doi.org/10.1016/j.cpc.2019.107090).
3. P. Huovinen and H. Petersen, "Particlization in hybrid models," Eur. Phys. J. A **48**, 171 (2012).
   [arXiv:1206.3371](https://arxiv.org/abs/1206.3371);
   [DOI:10.1140/epja/i2012-12171-9](https://doi.org/10.1140/epja/i2012-12171-9).

## License

BEShydro is distributed under the GNU General Public License v3.0, see [LICENSE](LICENSE).
`external/cornelius-1.3` is distributed under its own terms, see
[external/cornelius-1.3/license.txt](external/cornelius-1.3/license.txt).
