//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <stdlib.h>
#include <stdio.h> // for printf
#include <sys/time.h> // for timing
#include <unistd.h> // for current working directory
#include <sys/stat.h> // for mkdir
#include <errno.h>
#include <libconfig.h>

#include "../include/BEShydroLOGO.h"
#include "../include/CommandLineArguments.h"
#include "../include/LatticeParameters.h"
#include "../include/InitialConditionParameters.h"
#include "../include/HydroParameters.h"
#include "../include/HydroPlugin.h"
#include "../include/Physics.h"

#ifdef _OPENMP
#include <omp.h>
#endif

void runHydro(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory, const char *outputDir) {
	run(latticeParams, initCondParams, hydroParams, rootDirectory, outputDir);
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IOLBF, 0);   // progress lines appear in redirected logs as they are written
    
#ifdef _OPENMP
    int tid = omp_get_max_threads();
    printf("Get %d threads...\n", tid);

    //clock
    double sec = 0.0;
    sec = omp_get_wtime();
#endif

	struct CommandLineArguments cli;
	struct LatticeParameters latticeParams;
	struct InitialConditionParameters initCondParams;
	struct HydroParameters hydroParams;

	if (loadCommandLineArguments(argc, argv, &cli) != 0)
		return 1;

	// create the output directory if needed
	if (mkdir(cli.outputDirectory, 0755) != 0 && errno != EEXIST) {
		fprintf(stderr, "Cannot create output directory %s\n", cli.outputDirectory);
		return 1;
	}

	char *rootDirectory = getcwd(NULL, 0);
    
    // show logo and copyright information
    displayLogo();
    displayCopyright();

	// Print argument values
	printf("configDirectory = %s\n", cli.configDirectory);
	printf("outputDirectory = %s\n", cli.outputDirectory);
    
	if (cli.runHydro)
		printf("runHydro = True\n");
	else
		printf("runHydro = False\n");
    
	if (cli.runTest)
		printf("runTest = True\n");
	else
		printf("runTest = False\n");

	//=========================================
	// Set parameters from configuration files
	//=========================================
	config_t latticeConfig, initCondConfig, hydroConfig;

	// Set lattice parameters from configuration file
	config_init(&latticeConfig);
	loadLatticeParameters(&latticeConfig, cli.configDirectory, &latticeParams);
	config_destroy(&latticeConfig);
    
	// Set initial condition parameters from configuration file
	config_init(&initCondConfig);
	loadInitialConditionParameters(&initCondConfig, cli.configDirectory, &initCondParams);
	config_destroy(&initCondConfig);
    
	// Set hydrodynamic parameters from configuration file
	config_init(&hydroConfig);
	loadHydroParameters(&hydroConfig, cli.configDirectory, &hydroParams);
	config_destroy (&hydroConfig);

	// Set physics options (which currents are evolved, EOS, output) from hydro.properties
	config_t physicsConfig;
	config_init(&physicsConfig);
	loadPhysicsOptions(&physicsConfig, cli.configDirectory);
	config_destroy(&physicsConfig);
	physics.dynamicalSources = (initCondParams.initialConditionType == 13);
	if (physics.cartesian && latticeParams.numLatticePointsRapidity > 1) {
		fprintf(stderr, "coordinates = \"cartesian\" requires numLatticePointsRapidity = 1.\n");
		return 1;
	}

    //=========================================
	// Run hydro
	//=========================================
	if (cli.runHydro) {
		runHydro(&latticeParams, &initCondParams, &hydroParams, rootDirectory, cli.outputDirectory);
		printf("Done hydro.\n");
	}
    
#ifdef _OPENMP
    sec = omp_get_wtime() - sec;

    printf("Hydro took %f seconds\n", sec);
#endif

	free(rootDirectory);
	return 0;
}
