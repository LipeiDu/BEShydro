//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef PRIMARYVARIABLES_H_
#define PRIMARYVARIABLES_H_

#include "../include/DynamicalVariables.h"

// Safety-net counters. Events are classified by the energy density e [fm^-4] of the cell:
// dilute (e < diluteEnergyDensityGeV), intermediate (below the freeze-out energy density) and dense.
enum { DENSITY_DILUTE, DENSITY_INTERMEDIATE, DENSITY_DENSE, DENSITY_CLASSES };
extern double freezeoutEnergyDensityDiagnostics;  // [fm^-4], set by run()
int energyDensityClass(PRECISION e);

extern long vacuumCells;                     // number of cell updates set to vacuum
extern long revertedCells[DENSITY_CLASSES];  // number of cell updates without solution (previous values kept)
extern long cappedCells;                     // number of dilute cell updates with u^tau capped

// returns 0 on success, non-zero if no physical solution exists
int getInferredVariables(PRECISION t, const PRECISION * const __restrict__ q, PRECISION ePrev, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, PRECISION utPrev, PRECISION * const __restrict__ ut, PRECISION * const __restrict__ ux, PRECISION * const __restrict__ uy, PRECISION * const __restrict__ un, PRECISION rhobPrev, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ T, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ seq);

void setInferredVariablesKernel(CONSERVED_VARIABLES * const __restrict__ q, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, const FLUID_VELOCITY * const __restrict__ uPrev, FLUID_VELOCITY * const __restrict__ u, PRECISION t, void * latticeParams, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ T, PRECISION * const __restrict__ seq);

PRECISION Ttt(PRECISION e, PRECISION p, PRECISION ut, PRECISION pitt);
PRECISION Ttx(PRECISION e, PRECISION p, PRECISION ut, PRECISION ux, PRECISION pitx);
PRECISION Tty(PRECISION e, PRECISION p, PRECISION ut, PRECISION uy, PRECISION pity);
PRECISION Ttn(PRECISION e, PRECISION p, PRECISION ut, PRECISION un, PRECISION pitn);
PRECISION Tnn(PRECISION e, PRECISION p, PRECISION un, PRECISION pinn, PRECISION t);

PRECISION Nbt(PRECISION rhob, PRECISION ut, PRECISION nbt);

#endif /* PRIMARYVARIABLES_H_ */
