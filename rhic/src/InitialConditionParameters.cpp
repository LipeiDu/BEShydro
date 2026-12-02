#include <stdlib.h>
//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include "../include/InitialConditionParameters.h"
#include "../include/Properties.h"

int initialConditionType;
int numberOfNucleonsPerNuclei;
int sourceType;
int numberOfSourceFiles;

double initialBaryonDensity;
double initialEnergyDensity;
double energyCutOff;
double baryonCutOff;
double initialBaryonDiffusionEta;

double scatteringCrossSectionNN;
double impactParameter;
double fractionOfBinaryCollisions;

// longitudinal energy density profile parameters
double rapidityVariance; // \sigma^{2}_{\eta}
double rapidityMean; // flat region around \ets_s = 0

// longitudinal baryon density profile parameters
double bRapidityVariance1;
double bRapidityVariance2;
double bRapidityMean;
double bNorm;

void loadInitialConditionParameters(config_t *cfg, const char* configDirectory, void * params) {

	char fname[255];
	snprintf(fname, sizeof(fname), "%s/%s", configDirectory, "ic.properties");
	if (!config_read_file(cfg, fname)) {
		if (config_error_type(cfg) == CONFIG_ERR_PARSE) {
			fprintf(stderr, "Error in %s line %d: %s\n", fname, config_error_line(cfg), config_error_text(cfg));
			exit(-1);
		}
		fprintf(stderr, "No configuration file  %s found for initial condition parameters - %s.\n", fname, config_error_text(cfg));
		fprintf(stderr, "Using default initial condition configuration parameters.\n");
	}

	getIntegerProperty(cfg, "initialConditionType", &initialConditionType, 2);

	struct InitialConditionParameters * ic = (struct InitialConditionParameters *) params;
	const char *fileA = "", *fileB = "";
	config_lookup_string(cfg, "thicknessFileA", &fileA);
	config_lookup_string(cfg, "thicknessFileB", &fileB);
	snprintf(ic->thicknessFileA, sizeof(ic->thicknessFileA), "%s%s%s", fileA[0] == '/' ? "" : configDirectory, fileA[0] == '/' ? "" : "/", fileA);
	snprintf(ic->thicknessFileB, sizeof(ic->thicknessFileB), "%s%s%s", fileB[0] == '/' ? "" : configDirectory, fileB[0] == '/' ? "" : "/", fileB);
	getIntegerProperty(cfg, "thicknessGridPoints", &ic->thicknessGridPoints, 261);
	getDoubleProperty(cfg, "thicknessGridSpacing", &ic->thicknessGridSpacing, 0.1);
	getDoubleProperty(cfg, "collisionEnergy", &ic->collisionEnergy, 19.6);
	getDoubleProperty(cfg, "etaPlateau", &ic->etaPlateau, 3.0);
	getDoubleProperty(cfg, "etaFallOff", &ic->etaFallOff, 0.25);
	getDoubleProperty(cfg, "entropyFactor", &ic->entropyFactor, 5.56);
	getDoubleProperty(cfg, "energyNorm", &ic->energyNorm, 1.0);
	getDoubleProperty(cfg, "baryonNorm", &ic->baryonNorm, 1.0);
	getDoubleProperty(cfg, "etaBaryonPeak", &ic->etaBaryonPeak, 1.7);
	getDoubleProperty(cfg, "etaBaryonWidthOuter", &ic->etaBaryonWidthOuter, 0.07);
	getDoubleProperty(cfg, "etaBaryonWidthInner", &ic->etaBaryonWidthInner, 0.93);
	getIntegerProperty(cfg, "initializeWithEntropy", &ic->initializeWithEntropy, 1);
	getDoubleProperty(cfg, "baryonCutoffEnergyDensity", &ic->baryonCutoffEnergyDensity, 1.e-4);
	getIntegerProperty(cfg, "numberOfNucleonsPerNuclei", &numberOfNucleonsPerNuclei, 208);

    getIntegerProperty(cfg, "numberOfSourceFiles", &numberOfSourceFiles, 30);
    getIntegerProperty(cfg, "sourceType", &sourceType, 0);
    getDoubleProperty(cfg, "initialBaryonDensity", &initialBaryonDensity, 0.0);
    getDoubleProperty(cfg, "bRapidityVariance1", &bRapidityVariance1, 0.2);
    getDoubleProperty(cfg, "bRapidityVariance2", &bRapidityVariance2, 2.0);
    getDoubleProperty(cfg, "bRapidityMean", &bRapidityMean, 2.0);
    getDoubleProperty(cfg, "bNorm", &bNorm, 1.0);

	getDoubleProperty(cfg, "initialEnergyDensity", &initialEnergyDensity, 1.0);
	getDoubleProperty(cfg, "scatteringCrossSectionNN", &scatteringCrossSectionNN, 62);
	getDoubleProperty(cfg, "impactParameter", &impactParameter, 7);
	getDoubleProperty(cfg, "fractionOfBinaryCollisions", &fractionOfBinaryCollisions, 0.5);
	getDoubleProperty(cfg, "rapidityVariance", &rapidityVariance, 0.5);
	getDoubleProperty(cfg, "rapidityMean", &rapidityMean, 0.5);
    
    getDoubleProperty(cfg, "energyCutOff", &energyCutOff, 0.2);
	getDoubleProperty(cfg, "baryonCutOff", &baryonCutOff, 0.1);
	getDoubleProperty(cfg, "initialBaryonDiffusionEta", &initialBaryonDiffusionEta, 0.0);

	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) params;
	initCond->initialConditionType = initialConditionType;
	initCond->numberOfNucleonsPerNuclei = numberOfNucleonsPerNuclei;
    initCond->numberOfSourceFiles = numberOfSourceFiles;
    initCond->sourceType = sourceType;
    initCond->initialBaryonDensity = initialBaryonDensity;
	initCond->initialEnergyDensity = initialEnergyDensity;
	initCond->scatteringCrossSectionNN = scatteringCrossSectionNN;
	initCond->impactParameter = impactParameter;
	initCond->fractionOfBinaryCollisions = fractionOfBinaryCollisions;
	initCond->rapidityVariance = rapidityVariance;
	initCond->rapidityMean = rapidityMean;
    initCond->bRapidityVariance1 = bRapidityVariance1;
    initCond->bRapidityVariance2 = bRapidityVariance2;
    initCond->bRapidityMean = bRapidityMean;
    initCond->bNorm = bNorm;
    initCond->energyCutOff = energyCutOff;
    initCond->baryonCutOff = baryonCutOff;
    initCond->initialBaryonDiffusionEta = initialBaryonDiffusionEta;
}
