//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef FREEZEOUT_H
#define FREEZEOUT_H

#include <fstream>
#include <vector>

#include "DynamicalVariables.h"

// Finds the constant-energy-density surface between two stored time slices of a coarse grid
// (every stepX-th cell in x and y, every stepEta-th cell in eta_s) and appends it to a file.
class FreezeOutFinder {
public:
    FreezeOutFinder(int nx, int ny, int nz, double dx, double dy, double dz, double dtau,
                    int stepX, int stepEta, double eFreeze, const char *fileName);
    ~FreezeOutFinder();

    // store the current hydro state (time tau) and search the hypercubes back to the previous one
    void step(double tau);

    long elements;      // surface elements written so far
    int dim;            // 4: (3+1)D, 3: (2+1)D, 0: finder disabled

private:
    void store(std::vector<double> &slice);
    void find(double tauCurr);

    int nx, ny, nz, sx, sz, nxc, nyc, nzc;
    double dx, dy, dz, dtau, eF, tauPrev;
    bool havePrev;
    std::vector<double> prev, curr;
    std::ofstream file;
};

long checkForCellsAboveTc(int nx, int ny, int nz, double freezeoutEnergyDensity, PRECISION *e);

#endif
