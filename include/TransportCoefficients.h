//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef TransportCoefficients_h
#define TransportCoefficients_h

#include <stdio.h>

// second-order transport coefficients (delta_pipi, tau_pipi, ...) are run-time options, see Physics.h

//bulk transport coefficients

PRECISION bulkViscosityToEntropyDensity(PRECISION T);

// baryon transport coefficients

// functions

void getBaryonDiffusionCoefficientTable(int kappaType);

void baryonDiffusionCoefficient(PRECISION T, PRECISION muB, PRECISION * const __restrict__ diffusionCoeff);

PRECISION baryonDiffusionCoefficientKinetic(PRECISION Cb, PRECISION T, PRECISION rhob, PRECISION alphaB, PRECISION e, PRECISION p);

PRECISION baryonDiffusionCoefficientTest(PRECISION Cb, PRECISION T, PRECISION rhob, PRECISION alphaB);

PRECISION baryonDiffusionCoefficientAdscft(PRECISION T, PRECISION rhob, PRECISION alphaB, PRECISION e, PRECISION p, PRECISION seq);



#endif /* TransportCoefficients_hpp */
