//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <getopt.h>
#include <stdio.h>

#include "../include/CommandLineArguments.h"

static void printUsage(const char *prog)
{
	printf("Usage: %s --config <dir> --output <dir> [--hydro] [--test]\n"
	       "  -c, --config DIR   directory containing lattice/ic/hydro .properties files\n"
	       "  -o, --output DIR   directory to write results into\n"
	       "  -h, --hydro        run the hydrodynamic simulation\n"
	       "  -t, --test         run software tests\n"
	       "      --help         show this message\n", prog);
}

int loadCommandLineArguments(int argc, char **argv, CommandLineArguments *cli)
{
	cli->runTest = false;
	cli->runHydro = false;
	cli->configDirectory = NULL;
	cli->outputDirectory = NULL;

	static const struct option longOptions[] = {
		{"config", required_argument, NULL, 'c'},
		{"output", required_argument, NULL, 'o'},
		{"hydro",  no_argument,       NULL, 'h'},
		{"test",   no_argument,       NULL, 't'},
		{"help",   no_argument,       NULL, '?'},
		{NULL, 0, NULL, 0}
	};

	int opt;
	while ((opt = getopt_long(argc, argv, "c:o:ht", longOptions, NULL)) != -1) {
		switch (opt) {
		case 'c': cli->configDirectory = optarg; break;
		case 'o': cli->outputDirectory = optarg; break;
		case 'h': cli->runHydro = true; break;
		case 't': cli->runTest = true; break;
		default:
			printUsage(argv[0]);
			return 1;
		}
	}

	if (cli->configDirectory == NULL || cli->outputDirectory == NULL) {
		printUsage(argv[0]);
		return 1;
	}
	return 0;
}
