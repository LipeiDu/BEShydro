//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef COMMANDLINEARGUMENTS_H_
#define COMMANDLINEARGUMENTS_H_

struct CommandLineArguments
{
  bool runTest;
  bool runHydro;
  const char *configDirectory; // -c / --config
  const char *outputDirectory; // -o / --output
};

// Parses argv into cli. Returns 0 on success; prints usage and returns non-zero otherwise.
int loadCommandLineArguments(int argc, char **argv, CommandLineArguments *cli);

#endif /* COMMANDLINEARGUMENTS_H_ */
