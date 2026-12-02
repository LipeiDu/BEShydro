# BEShydro

**BEShydro** is a (3+1)-dimensional diffusive relativistic hydrodynamic code which solves the equations
of motion of second-order Denicol-Niemi-Molnar-Rischke (DNMR) theory, including shear and bulk viscous
currents and baryon diffusion currents.

## Quick start

Requirements: a C++11 compiler, CMake ≥ 3.16, [GSL](https://www.gnu.org/software/gsl/),
[libconfig](https://hyperrealm.github.io/libconfig/), optionally OpenMP
(macOS: `brew install cmake gsl libconfig libomp`).

```bash
cmake -S . -B build && cmake --build build -j
./beshydro --config rhic-conf --output output --hydro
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

## References

Physics and design of the code:

* _Massively parallel simulations of relativistic fluid dynamics on graphics processing units with CUDA_,
  Dennis Bazow, Ulrich W. Heinz and Michael Strickland, Comput. Phys. Commun. 225 (2018) 92-113,
  [arXiv:1608.06577](https://arxiv.org/abs/1608.06577);
* _(3+1)-dimensional dissipative relativistic fluid dynamics at non-zero net baryon density_, Lipei Du and
  Ulrich W. Heinz, Comput. Phys. Commun. 251 (2020) 107090, [arXiv:1906.11181](https://arxiv.org/abs/1906.11181).

This code is based on a CPU version of **GPU-VH** ([arXiv:1608.06577](https://arxiv.org/abs/1608.06577)).
If you use **BEShydro**, please cite the papers above.

**Please give credits to other works where they should be given.**
