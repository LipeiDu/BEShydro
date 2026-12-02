#include <stdlib.h>
//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include "../include/LatticeParameters.h"
#include "../include/Properties.h"

int numLatticePointsX;
int numLatticePointsY;
int numLatticePointsRapidity;
int numProperTimePoints;

double latticeSpacingX;
double latticeSpacingY;
double latticeSpacingRapidity;
double latticeSpacingProperTime;

void loadLatticeParameters(config_t *cfg, const char* configDirectory, void * params) {
	// Read the file
	char fname[255];
	snprintf(fname, sizeof(fname), "%s/%s", configDirectory, "lattice.properties");
	if (!config_read_file(cfg, fname)) {
		if (config_error_type(cfg) == CONFIG_ERR_PARSE) {
			fprintf(stderr, "Error in %s line %d: %s\n", fname, config_error_line(cfg), config_error_text(cfg));
			exit(-1);
		}
		fprintf(stderr, "No configuration file  %s found for lattice parameters - %s.\n", fname, config_error_text(cfg));
		fprintf(stderr, "Using default lattice configuration parameters.\n");
	}

	getIntegerProperty(cfg, "numLatticePointsX", &numLatticePointsX, 128);
	getIntegerProperty(cfg, "numLatticePointsY", &numLatticePointsY, 128);
	getIntegerProperty(cfg, "numLatticePointsRapidity", &numLatticePointsRapidity, 64);
	getIntegerProperty(cfg, "numProperTimePoints", &numProperTimePoints, 10);

	getDoubleProperty(cfg, "latticeSpacingX", &latticeSpacingX, 0.08);
	getDoubleProperty(cfg, "latticeSpacingY", &latticeSpacingY, 0.08);
	getDoubleProperty(cfg, "latticeSpacingRapidity", &latticeSpacingRapidity, 0.3);
	getDoubleProperty(cfg, "latticeSpacingProperTime", &latticeSpacingProperTime, 0.01);

	struct LatticeParameters * lattice = (struct LatticeParameters *) params;
	lattice->numLatticePointsX = numLatticePointsX;
	lattice->numLatticePointsY = numLatticePointsY;
	lattice->numLatticePointsRapidity = numLatticePointsRapidity;
	lattice->numComputationalLatticePointsX = numLatticePointsX+N_GHOST_CELLS;
	lattice->numComputationalLatticePointsY = numLatticePointsY+N_GHOST_CELLS;
	lattice->numComputationalLatticePointsRapidity = numLatticePointsRapidity+N_GHOST_CELLS;
	lattice->numProperTimePoints = numProperTimePoints;
	lattice->latticeSpacingX = latticeSpacingX;
	lattice->latticeSpacingY = latticeSpacingY;
	lattice->latticeSpacingRapidity = latticeSpacingRapidity;
	lattice->latticeSpacingProperTime = latticeSpacingProperTime;
}

