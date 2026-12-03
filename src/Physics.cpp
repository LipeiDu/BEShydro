//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/Physics.h"
#include "../include/Properties.h"

PhysicsOptions physics;

static const char *eosNames[] = {"neos", "conformal-baryon", "wb", "conformal", "boltzmann", "neos-bqs"};
static const int numEOS = 6;

const char * equationOfStateName(int eos)
{
	return eosNames[eos];
}

static bool eosHasBaryon(int eos)
{
	return eos == EOS_NEOS || eos == EOS_NEOS_BQS || eos == EOS_CONFORMAL_BARYON || eos == EOS_BOLTZMANN;
}

static void addOutputVariable(const char *name)
{
	if (physics.numOutputVariables >= 32) {
		fprintf(stderr, "Too many output variables (max 32).\n");
		exit(-1);
	}
	snprintf(physics.outputVariables[physics.numOutputVariables++], 16, "%s", name);
}

static void setDefaultOutputVariables()
{
	const char *always[] = {"e", "p", "seq", "un", "ut"};
	for (int i = 0; i < 5; ++i) addOutputVariable(always[i]);
	if (physics.shear) { addOutputVariable("pitn"); addOutputVariable("pinn"); }
	if (physics.bulk) addOutputVariable("Pi");
	addOutputVariable("T");
	if (physics.baryon) { addOutputVariable("rhob"); addOutputVariable("alphaB"); addOutputVariable("Nbt"); }
	if (physics.baryonDiffusion) { addOutputVariable("nbtau"); addOutputVariable("nbn"); addOutputVariable("muBT"); }
}

static bool readBool(config_t *cfg, const char *name, bool defaultValue)
{
	int value;
	getIntegerProperty(cfg, name, &value, defaultValue ? 1 : 0);
	return value != 0;
}

void loadPhysicsOptions(config_t *cfg, const char *configDirectory)
{
	char fname[255];
	snprintf(fname, sizeof(fname), "%s/%s", configDirectory, "hydro.properties");
	if (!config_read_file(cfg, fname)) {
		if (config_error_type(cfg) == CONFIG_ERR_PARSE) {
			fprintf(stderr, "Error in %s line %d: %s\n", fname, config_error_line(cfg), config_error_text(cfg));
			exit(-1);
		}
		fprintf(stderr, "No configuration file %s found for physics options - %s.\n", fname, config_error_text(cfg));
		fprintf(stderr, "Using default physics options.\n");
	}

	physics.shear           = readBool(cfg, "shear", true);
	physics.bulk            = readBool(cfg, "bulk", true);
	physics.baryon          = readBool(cfg, "baryon", true);
	physics.baryonDiffusion = readBool(cfg, "baryonDiffusion", true);

	const char *eosName = "neos";
	config_lookup_string(cfg, "equationOfState", &eosName);
	physics.eos = -1;
	for (int i = 0; i < numEOS; ++i)
		if (strcmp(eosName, eosNames[i]) == 0) physics.eos = i;
	if (physics.eos < 0) {
		fprintf(stderr, "Unknown equationOfState \"%s\" (expected neos, neos-bqs, conformal-baryon, wb, conformal or boltzmann).\n", eosName);
		exit(-1);
	}

	if (physics.baryonDiffusion && !physics.baryon) {
		fprintf(stderr, "baryonDiffusion = 1 requires baryon = 1.\n");
		exit(-1);
	}
	if (physics.baryon && !eosHasBaryon(physics.eos))
		printf("Note: EOS %s has no baryon density; N^mu (and n^mu) are evolved without feeding back on the pressure (mu_B = 0).\n", eosName);

	physics.dissipative = physics.shear || physics.bulk || physics.baryonDiffusion;
	physics.dynamicalSources = false;

	const char *coordinates = "milne";
	config_lookup_string(cfg, "coordinates", &coordinates);
	if (strcmp(coordinates, "milne") == 0) physics.cartesian = false;
	else if (strcmp(coordinates, "cartesian") == 0) physics.cartesian = true;
	else {
		fprintf(stderr, "Unknown coordinates \"%s\" (expected milne or cartesian).\n", coordinates);
		exit(-1);
	}
	if (physics.cartesian && physics.dissipative) {
		fprintf(stderr, "coordinates = \"cartesian\" is only supported for ideal fluids (shear = bulk = baryonDiffusion = 0).\n");
		exit(-1);
	}

	getDoubleProperty(cfg, "fluxLimiterTheta", &physics.fluxLimiterTheta, 1.8);
	physics.regulation = readBool(cfg, "regulation", true);

	getDoubleProperty(cfg, "delta_pipi", &physics.delta_pipi, 0.0);
	getDoubleProperty(cfg, "tau_pipi", &physics.tau_pipi, 0.0);
	getDoubleProperty(cfg, "delta_PiPi", &physics.delta_PiPi, 0.666667);
	getDoubleProperty(cfg, "lambda_piPi", &physics.lambda_piPi, 1.2);
	getDoubleProperty(cfg, "tau_piw", &physics.tau_piw, 0.0);
	getDoubleProperty(cfg, "phi7", &physics.phi7, 0.0);
	getDoubleProperty(cfg, "delta_nn", &physics.delta_nn, 1.0);
	getDoubleProperty(cfg, "lambda_nn", &physics.lambda_nn, 0.0);
	getDoubleProperty(cfg, "tau_nw", &physics.tau_nw, 0.0);
	getIntegerProperty(cfg, "baryonRelaxationTimeType", &physics.baryonRelaxationTimeType, 0);

	getDoubleProperty(cfg, "diluteEnergyDensityGeV", &physics.diluteEnergyDensityGeV, 0.05);
	getDoubleProperty(cfg, "diluteMaxLorentzFactor", &physics.diluteMaxLorentzFactor, 10.0);
	getIntegerProperty(cfg, "outputEveryNSteps", &physics.outputEveryNSteps, 100);
	getIntegerProperty(cfg, "freezeoutEveryNSteps", &physics.freezeoutEveryNSteps, 10);
	getIntegerProperty(cfg, "freezeoutCellStepX", &physics.freezeoutCellStepX, 1);
	getIntegerProperty(cfg, "freezeoutCellStepEta", &physics.freezeoutCellStepEta, 1);
	if (physics.outputEveryNSteps < 1 || physics.freezeoutEveryNSteps < 1
	    || physics.freezeoutCellStepX < 1 || physics.freezeoutCellStepEta < 1) {
		fprintf(stderr, "outputEveryNSteps, freezeoutEveryNSteps, freezeoutCellStepX and freezeoutCellStepEta must be >= 1.\n");
		exit(-1);
	}

	physics.numOutputVariables = 0;
	config_setting_t *list = config_lookup(cfg, "outputVariables");
	if (list != NULL) {
		for (int i = 0; i < config_setting_length(list); ++i) {
			const char *name = config_setting_get_string_elem(list, i);
			if (name) addOutputVariable(name);
		}
	} else {
		setDefaultOutputVariables();
	}

	printf("Physics: shear=%d bulk=%d baryon=%d baryonDiffusion=%d, EOS=%s, coordinates=%s\n",
	       physics.shear, physics.bulk, physics.baryon, physics.baryonDiffusion, equationOfStateName(physics.eos),
	       physics.cartesian ? "cartesian" : "milne");
}
