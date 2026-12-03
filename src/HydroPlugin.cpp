//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <chrono>
#include <iostream>
#include <vector>

//for cornelius and writing freezeout file
#include <fstream>
#include "../include/Physics.h"
#include "freezeout/Memory.cpp"
#include "freezeout/FreezeOut.cpp"

#include "../include/HydroPlugin.h"
#include "../include/DynamicalVariables.h"
#include "../include/LatticeParameters.h"
#include "../include/InitialConditionParameters.h"
#include "../include/HydroParameters.h"
#include "../include/FileIO.h"
#include "../include/InitialConditions.h"
#include "../include/FullyDiscreteKurganovTadmorScheme.h"
#include "../include/SemiDiscreteKurganovTadmorScheme.h"
#include "../include/PrimaryVariables.h"
#include "../include/RegulationScheme.h"
#include "../include/EquationOfState.h"
#include "../include/TransportCoefficients.h"

#include "../include/DynamicalSources.h"


/**************************************************************************************************************************************************/
// write the quantities listed in physics.outputVariables
/**************************************************************************************************************************************************/
static const PRECISION * outputArray(const char *name)
{
  struct { const char *name; const PRECISION *data; } table[] = {
    {"e", e}, {"p", p}, {"seq", seq}, {"T", T}, {"rhob", rhob}, {"alphaB", alphaB},
    {"ut", u->ut}, {"ux", u->ux}, {"uy", u->uy}, {"un", u->un},
    {"ttt", q->ttt}, {"ttx", q->ttx}, {"tty", q->tty}, {"ttn", q->ttn},
    {"pitt", q->pitt}, {"pitx", q->pitx}, {"pity", q->pity}, {"pitn", q->pitn}, {"pixx", q->pixx},
    {"pixy", q->pixy}, {"pixn", q->pixn}, {"piyy", q->piyy}, {"piyn", q->piyn}, {"pinn", q->pinn},
    {"Pi", q->Pi}, {"Nbt", q->Nbt},
    {"nbtau", q->nbt}, {"nbx", q->nbx}, {"nby", q->nby}, {"nbn", q->nbn},
  };
  for (unsigned int i = 0; i < sizeof(table)/sizeof(table[0]); ++i)
    if (strcmp(name, table[i].name) == 0) return table[i].data;
  return NULL;
}

void outputDynamicalQuantities(double t, const char *outputDir, void * latticeParams)
{
  for (int i = 0; i < physics.numOutputVariables; ++i) {
    const char *name = physics.outputVariables[i];
    if (strcmp(name, "muBT") == 0) {
      outputPhaseDiagram(alphaB, T, t, outputDir, "muBT", latticeParams);
      continue;
    }
    const PRECISION *data = outputArray(name);
    if (data == NULL) {
      fprintf(stderr, "Unknown output variable \"%s\"; skipping.\n", name);
      continue;
    }
    output(data, t, outputDir, name, latticeParams);
  }
}

/**************************************************************************************************************************************************/
// the main structure of the hydrodynamic code
/**************************************************************************************************************************************************/
// Summary of the safety nets of the primary-variable recovery and the KT flux, split by the energy
// density of the cell. They are expected to fire only in dilute cells; a warning is printed if they
// fire in cells above the freeze-out energy density.
static void printSafetyNetSummary(double freezeoutEnergyDensityGeV) {
  const long *r = revertedCells, *f = fluxFirstOrderFallbacks;
  if (vacuumCells > 0)
    printf("Primary variables: %ld cell updates set to vacuum.\n", vacuumCells);
  const long *nf = nonFiniteCurrentCells;
  if (r[0] + r[1] + r[2] + f[0] + f[1] + f[2] + nf[0] + nf[1] + nf[2] + cappedCells == 0) return;
  printf("Safety nets, by cell energy density [GeV/fm^3]:   e < %g | %g <= e < eF = %g | e >= eF\n",
         physics.diluteEnergyDensityGeV, physics.diluteEnergyDensityGeV, freezeoutEnergyDensityGeV);
  printf("  no solution, previous values kept (cell updates): %ld | %ld | %ld\n", r[0], r[1], r[2]);
  printf("  first-order Kurganov-Tadmor flux (interfaces):    %ld | %ld | %ld\n", f[0], f[1], f[2]);
  if (nf[0] + nf[1] + nf[2] > 0)
    printf("  non-finite currents set to zero (cell updates):   %ld | %ld | %ld\n", nf[0], nf[1], nf[2]);
  if (cappedCells > 0)
    printf("  u^tau capped at %g (dilute cell updates):          %ld\n", physics.diluteMaxLorentzFactor, cappedCells);
  if (r[2] + f[2] + nf[2] > 0)
    printf("WARNING: safety nets fired in cells above the freeze-out energy density; the surface may be affected.\n");
}

void run(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory, const char *outputDir)
{
    
  //************************************************************************************\
  //* System configuration
  //************************************************************************************/
    
  struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
  struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
  struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;

  int nt = lattice->numProperTimePoints;
  int nx = lattice->numLatticePointsX;
  int ny = lattice->numLatticePointsY;
  int nz = lattice->numLatticePointsRapidity;

  int ncx = lattice->numComputationalLatticePointsX;
  int ncy = lattice->numComputationalLatticePointsY;
  int ncz = lattice->numComputationalLatticePointsRapidity;
  int nElements = ncx * ncy * ncz;

  double t0 = hydro->initialProperTimePoint;
  double dt = lattice->latticeSpacingProperTime;
  double dx = lattice->latticeSpacingX;
  double dy = lattice->latticeSpacingY;
  double dz = lattice->latticeSpacingRapidity;
  double e0 = initCond->initialEnergyDensity;
    
    
  int initialConditionType = initCond->initialConditionType;
  int numberOfSourceFiles = initCond->numberOfSourceFiles;

  double freezeoutEnergyDensityGeV = hydro->freezeoutEnergyDensityGeV;
  const double hbarc = 0.197326938;
  const double freezeoutEnergyDensity = freezeoutEnergyDensityGeV/hbarc;
    
  printf("Grid size = %d x %d x %d\n", nx, ny, nz);
  printf("spatial resolution = (%.3f, %.3f, %.3f)\n", lattice->latticeSpacingX, lattice->latticeSpacingY, lattice->latticeSpacingRapidity);
  printf("freezeout energy density eF = %.3f [fm^-4]\n", freezeoutEnergyDensity);
  freezeoutEnergyDensityDiagnostics = freezeoutEnergyDensity;

  //************************************************************************************\
  //* Allocation and reading in tables
  //************************************************************************************/
    
  // allocate memory
  allocateHostMemory(nElements);
  // Read in the table of Equation of State with baryon
  loadEquationOfState();
  // baryon diffusion coefficient table (holographic model, kappaType = 1 only)
  getBaryonDiffusionCoefficientTable(hydro->kappaType);

  //************************************************************************************\
  //* freeze-out surface finder
  //************************************************************************************/

  string fzdir = outputDir;
  fzdir += "/surface.dat";
  FreezeOutFinder freezeout(nx, ny, nz, dx, dy, dz, dt, physics.freezeoutCellStepX,
                            physics.freezeoutCellStepEta, freezeoutEnergyDensity, fzdir.c_str());
  printf("freeze-out hypercubes: %d time steps x %d x %d x %d cells\n", physics.freezeoutEveryNSteps,
         physics.freezeoutCellStepX, physics.freezeoutCellStepX, physics.freezeoutCellStepEta);

  //************************************************************************************\
  //* Fluid dynamics initialization
  //************************************************************************************/
    
  double t = t0;
  // Generate initial conditions
  setInitialConditions(latticeParams, initCondParams, hydroParams, rootDirectory);
  // currents that are not evolved start (and stay) at zero
  zeroDisabledCurrents(nElements);
  // Calculate conserved quantities
  setConservedVariables(t, latticeParams);
  // Impose boundary conditions with ghost cells
  setGhostCells(q,e,p,u,latticeParams,rhob,alphaB,T,seq);

  //************************************************************************************\
  //* Evolve the system in time
  //************************************************************************************/
    
  int ictr = (nx % 2 == 0) ? ncx/2 : (ncx-1)/2;
  int jctr = (ny % 2 == 0) ? ncy/2 : (ncy-1)/2;
  int kctr = (nz % 2 == 0) ? ncz/2 : (ncz-1)/2;
  int sctr = columnMajorLinearIndex(ictr, jctr, kctr, ncx, ncy);

  std::chrono::steady_clock::time_point t1, t2;
  bool cooled = false;

  double totalTime = 0;
  int nsteps = 0;

  
    
  //************************************************************************************\
  //* loop over time steps
  //************************************************************************************/
    
  cout << "=============================================================="   << endl;
    
  for (int n = 1; n <= nt+1; ++n)
  {
    
      
    // copy variables back to host and write to disk
    if ((n-1) % physics.outputEveryNSteps == 0)
    {
      printf("n = %d:%d (t = %.3f),\t (e, p) = (%.3f, %.3f) [fm^-4],\t (rhob = %.3f ),\t (T = %.3f [GeV]),\n",
      n - 1, nt, t, e[sctr], p[sctr], rhob[sctr], effectiveTemperature(e[sctr], rhob[sctr]) * hbarc);
      outputDynamicalQuantities(t, outputDir, latticeParams);
    }

    //************************************************************************************\
    // Freeze-out finder (Derek)
    // the freezeout surface file is written in the format which can
    // be read by iS3D : https://github.com/derekeverett/iS3D
    //************************************************************************************/
    // every freezeoutEveryNSteps steps: store the state and search back to the previous one;
    // stop once a stored slice has no cell above the freeze-out energy density
    if ((n-1) % physics.freezeoutEveryNSteps == 0)
    {
      freezeout.step(t);
      if (checkForCellsAboveTc(nx, ny, nz, freezeoutEnergyDensity, e) == 0 && n > 1 && n > numberOfSourceFiles)
      {
        printf("\nAll cells have dropped below freezeout energy density\n");
        cooled = true;
        break;
      }
    }

    //************************************************************************************\
    //* Evolution by Runge-Kutta
    //************************************************************************************/

    t1 = std::chrono::steady_clock::now();

    //=======================================================
    //*  dynamical sources
    //=======================================================
      
    // Read in source terms from particles
    if(physics.dynamicalSources){
          if(n <= numberOfSourceFiles) readInSource(n, latticeParams, initCondParams, hydroParams, rootDirectory);
          else if(n == numberOfSourceFiles + 1) zeroSource(latticeParams, initCondParams);
    }
      
    //=======================================================
    //*  RK-KT algorithm
    //=======================================================

    rungeKutta2(t, dt, q, Q, latticeParams, hydroParams);
    setCurrentConservedVariables();
      
    //=======================================================
    //*  Info
    //=======================================================
      
    t2 = std::chrono::steady_clock::now();
    double delta_time = std::chrono::duration<double, std::milli>(t2 - t1).count(); // wall time [ms]
    if ((n-1) % physics.outputEveryNSteps == 0) printf("(Elapsed time: %.3f ms)\n",delta_time);
    totalTime+=delta_time;
    ++nsteps;

    t = t0 + n * dt;
  }
    
  if (!cooled)
  {
    freezeout.step(t);   // close the surface at the last time step
    printf("\nStep limit reached before all cells dropped below the freezeout energy density\n");
  }
  printf("Average time/step: %.3f ms\n",totalTime/((double)nsteps));
  printf("Freeze-out surface: %ld elements\n", freezeout.elements);
  printSafetyNetSummary(freezeoutEnergyDensityGeV);
    
  //************************************************************************************\
  //* Deallocate memory
  //************************************************************************************/
    
    
  freeHostMemory();
  
  printf("freeHostMemory!\n");
    
}
