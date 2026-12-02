//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef INITIALCONDITIONS_H_
#define INITIALCONDITIONS_H_

#include "../include/DynamicalVariables.h"

void setInitialConditions(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory);

// longitudinal profiles shared by several initial conditions (InitialConditions.cpp)
void longitudinalEnergyDensityDistribution(double * const __restrict__ eL, void * latticeParams, void * initCondParams);
void longitudinalBaryonDensityDistribution(double * const __restrict__ rhoLa, double * const __restrict__ rhoLb, void * latticeParams, void * initCondParams);

// analytic and test initial conditions (TestInitialConditions.cpp)
void setLongitudinalExpansionInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams);
void setConstantDensityInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams);
void setBjorkenExpansionInitialCondition(void * latticeParams, void * initCondParams);
void setIdealGubserInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory);
void setISGubserInitialCondition(void * latticeParams, const char *rootDirectory);
void setMusicInitialCondition(void * latticeParams, const char *rootDirectory);
void setSodShockTubeInitialCondition(void * latticeParams, void * initCondParams);
void set2dSodShockTubeInitialCondition(void * latticeParams, void * initCondParams);
void setImplosionBoxInitialCondition(void * latticeParams, void * initCondParams);
void setRayleighTaylorInstibilityInitialCondition(void * latticeParams, void * initCondParams);
void setGaussianPulseInitialCondition(void * latticeParams, void * initCondParams);
void GaussianProfile(void * latticeParams, void * initCondParams);

#endif /* INITIALCONDITIONS_H_ */
