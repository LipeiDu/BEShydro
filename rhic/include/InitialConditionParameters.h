//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef INITIALCONDITIONPARAMETERS_H_
#define INITIALCONDITIONPARAMETERS_H_

#include <libconfig.h>

struct InitialConditionParameters
{
	int initialConditionType;
	int numberOfNucleonsPerNuclei;
    int sourceType;
    int numberOfSourceFiles;
    
    double initialBaryonDensity;
	double initialEnergyDensity;
	double scatteringCrossSectionNN;
	double impactParameter;
	double fractionOfBinaryCollisions;

	// longitudinal energy density profile parameters
	double rapidityVariance; // \sigma^{2}_{\eta}
	double rapidityMean; // flat region around \ets_s = 0
    
    double bRapidityVariance1;
    double bRapidityVariance2;
    double bRapidityMean;
    double bNorm;
    
    double energyCutOff;
    double baryonCutOff;

    double initialBaryonDiffusionEta; // initial n^eta (used by the Bjorken test), default 0

    // 3D Glauber initial condition from thickness functions T_A, T_B (type 17; MUSIC Initial_profile 11)
    char thicknessFileA[512];       // T_A(x, y) [fm^-2], resolved relative to the config directory
    char thicknessFileB[512];       // T_B(x, y) [fm^-2]
    int thicknessGridPoints;        // points per direction of the T_A, T_B grid
    double thicknessGridSpacing;    // [fm]
    double collisionEnergy;         // sqrt(s_NN) [GeV], sets the beam rapidity
    double etaPlateau;              // full width of the entropy plateau in eta_s
    double etaFallOff;              // Gaussian fall-off of the entropy profile
    double entropyFactor;           // s = entropyFactor * (T_A f_A + T_B f_B)
    double energyNorm;              // overall factor on the energy density
    double baryonNorm;              // overall factor on the baryon density
    double etaBaryonPeak;           // eta_s of the baryon peaks (+-)
    double etaBaryonWidthOuter;     // Gaussian width beyond the peak
    double etaBaryonWidthInner;     // Gaussian width towards mid-rapidity
    int initializeWithEntropy;      // 1: the profile is s, e from the EOS; 0: the profile is e (GeV/fm^3)
    double baryonCutoffEnergyDensity; // [GeV/fm^3] cells with lower e are vacuum: n = 0
};

void loadInitialConditionParameters(config_t *cfg, const char* configDirectory, void * params);

#endif /* INITIALCONDITIONPARAMETERS_H_ */
