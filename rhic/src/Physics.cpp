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

static const char *eosNames[] = {"neos", "conformal-baryon", "wb", "conformal"};

const char * equationOfStateName(int eos)
{
	return eosNames[eos];
}

static bool eosHasBaryon(int eos)
{
	return eos == EOS_NEOS || eos == EOS_CONFORMAL_BARYON;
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
	for (int i = 0; i < 4; ++i)
		if (strcmp(eosName, eosNames[i]) == 0) physics.eos = i;
	if (physics.eos < 0) {
		fprintf(stderr, "Unknown equationOfState \"%s\" (expected neos, conformal-baryon, wb or conformal).\n", eosName);
		exit(-1);
	}

	if (physics.baryonDiffusion && !physics.baryon) {
		fprintf(stderr, "baryonDiffusion = 1 requires baryon = 1.\n");
		exit(-1);
	}
	if (physics.baryon && !eosHasBaryon(physics.eos)) {
		fprintf(stderr, "baryon = 1 requires an equation of state with baryon density (neos or conformal-baryon), got %s.\n", eosName);
		exit(-1);
	}

	physics.dissipative = physics.shear || physics.bulk || physics.baryonDiffusion;
	physics.dynamicalSources = false;

	getIntegerProperty(cfg, "outputEveryNSteps", &physics.outputEveryNSteps, 100);
	getIntegerProperty(cfg, "freezeoutEveryNSteps", &physics.freezeoutEveryNSteps, 10);
	if (physics.outputEveryNSteps < 1 || physics.freezeoutEveryNSteps < 1) {
		fprintf(stderr, "outputEveryNSteps and freezeoutEveryNSteps must be >= 1.\n");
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

	printf("Physics: shear=%d bulk=%d baryon=%d baryonDiffusion=%d, EOS=%s\n",
	       physics.shear, physics.bulk, physics.baryon, physics.baryonDiffusion, equationOfStateName(physics.eos));
}
