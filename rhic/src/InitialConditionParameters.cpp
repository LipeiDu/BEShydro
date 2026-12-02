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
