# BEShydro

**BEShydro** is a (3+1)-dimensional diffusive relativistic hydrodynamic code which solves the equations of motion of second-order Denicol-Niemi-Molnar-Rischke (DNMR) theory, including bulk and shear viscous currents and baryon diffusion currents.

Instructions on how to use the code can be found in the `BEShydro_User_Manual.pdf`. Physics and design of the code can be found in the user manual and the following references:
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

Which dissipative currents are evolved (shear `PIMUNU`, bulk `PI`, net baryon `NBMU`, baryon diffusion `VMU`) is currently selected at compile time in `rhic/include/DynamicalVariables.h`.

## Regression tests

```bash
tests/regression/run.sh ./beshydro /tmp/new          # run all cases
python3 tests/regression/compare.py /tmp/ref /tmp/new # compare against a reference run
```

This code is based on a CPU version of **GPU-VH** developed by [arXiv:1608.06577](http://inspirehep.net/record/1482957). If you use **BEShydro**, please cite the papers above.

**Please give credits to other works where they should be given.**
