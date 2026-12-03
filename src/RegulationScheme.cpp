//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#include "../include/DynamicalVariables.h"
#include "../include/PrimaryVariables.h"

/**************************************************************************************************************************************************/
// regulation of dissipative currents
/**************************************************************************************************************************************************/

// regulation method 1
const PRECISION xi0 = 0.1;
const PRECISION rhomax = 1.0;

// regulation method 2
const PRECISION chi0 = 10.0;
const PRECISION epsilon0 = 0.15;//0.1;
const PRECISION reg_width = 0.01;
const PRECISION rmax_pi = 1.0;
const PRECISION rmax_Pi = 1.0;
const PRECISION rmax_n = 1.0;

long nonFiniteCurrentCells[DENSITY_CLASSES] = {0, 0, 0};

//#define Regulation_OLD

void regulateDissipativeCurrents(PRECISION t, const CONSERVED_VARIABLES * const __restrict__ currrentVars, const PRECISION * const __restrict__ e, const PRECISION * const __restrict__ p, const PRECISION * const __restrict__ rhob, const FLUID_VELOCITY * const __restrict__ u, int ncx, int ncy, int ncz) {

    long nonFiniteDilute = 0, nonFiniteIntermediate = 0, nonFiniteDense = 0;
#pragma omp parallel for collapse(3) schedule(dynamic, 64) reduction(+:nonFiniteDilute,nonFiniteIntermediate,nonFiniteDense)
    
    for(int k = 2; k < ncz-2; ++k) {
        for(int j = 2; j < ncy-2; ++j) {
            for(int i = 2; i < ncx-2; ++i) {
                int s = columnMajorLinearIndex(i, j, k, ncx, ncy);
                PRECISION pitt = currrentVars->pitt[s];
                PRECISION pitx = currrentVars->pitx[s];
                PRECISION pity = currrentVars->pity[s];
                PRECISION pitn = currrentVars->pitn[s];
                PRECISION pixx = currrentVars->pixx[s];
                PRECISION pixy = currrentVars->pixy[s];
                PRECISION pixn = currrentVars->pixn[s];
                PRECISION piyy = currrentVars->piyy[s];
                PRECISION piyn = currrentVars->piyn[s];
                PRECISION pinn = currrentVars->pinn[s];
                PRECISION Pi = currrentVars->Pi[s];
                PRECISION nbt = currrentVars->nbt[s];
                PRECISION nbx = currrentVars->nbx[s];
                PRECISION nby = currrentVars->nby[s];
                PRECISION nbn = currrentVars->nbn[s];
                
                PRECISION ut = u->ut[s];
                PRECISION ux = u->ux[s];
                PRECISION uy = u->uy[s];
                PRECISION un = u->un[s];
                
                PRECISION t2 = t*t;
                PRECISION normShear = sqrtf(e[s]*e[s]+3*p[s]*p[s]);
                PRECISION normBulk = normShear;
                PRECISION normBaryon = fabs(rhob[s]);
                
                PRECISION pipi = pitt*pitt-2*pitx*pitx-2*pity*pity+pixx*pixx+2*pixy*pixy+piyy*piyy-2*pitn*pitn*t2+2*pixn*pixn*t2+2*piyn*piyn*t2+pinn*pinn*t2*t2;
                PRECISION spipi = sqrt(fabs(pipi));
                
                PRECISION nbnb = nbt*nbt - nbx*nbx - nby*nby - nbn*nbn*t2;
                PRECISION snbnb = sqrt(fabs(nbnb));

                PRECISION facpi = 1.0;
                PRECISION facPi = 1.0;
                PRECISION facn  = 1.0;
                
                const double hbarc = 0.197326938;
                
                //===================================================
                // regulation factors
                //===================================================
                PRECISION factorShear = chi0 * (1./(exp(-(e[s]*hbarc - epsilon0)/reg_width) + 1.) - 1./(exp(epsilon0/reg_width) + 1.));
                PRECISION factorBulk = factorShear;
                PRECISION factorBaryon = factorShear;
                
                PRECISION r_pi = 1/factorShear * spipi/normShear;
                PRECISION r_Pi = 1/factorBulk * 1.732*fabs(Pi)/normBulk;
                PRECISION r_n = 1/factorBaryon * snbnb/normBaryon;
                
                if(r_pi>rmax_pi) facpi = rmax_pi/r_pi;
                if(r_Pi>rmax_Pi) facPi = rmax_Pi/r_Pi;
                if(r_n>rmax_n) facn = rmax_n/r_n;

                // non-finite currents (or regulation factors) cannot be regulated: they are set to zero and
                // counted, see the safety-net summary at the end of the run
                bool bad = false;
                if (!isfinite(spipi) || !isfinite(facpi)) { facpi = 0; bad = true; }
                if (!isfinite(Pi) || !isfinite(facPi))    { facPi = 0; bad = true; }
                if (!isfinite(snbnb) || !isfinite(facn))  { facn = 0; bad = true; }
                if (bad) {
                    switch (energyDensityClass(e[s])) {
                        case DENSITY_DILUTE:       ++nonFiniteDilute; break;
                        case DENSITY_INTERMEDIATE: ++nonFiniteIntermediate; break;
                        default:                   ++nonFiniteDense;
                    }
                }
                
                //===================================================
                // regulating dissipative components
                //===================================================
                
                currrentVars->pitt[s] = facpi == 0 ? 0 : currrentVars->pitt[s] * facpi;
                currrentVars->pitx[s] = facpi == 0 ? 0 : currrentVars->pitx[s] * facpi;
                currrentVars->pity[s] = facpi == 0 ? 0 : currrentVars->pity[s] * facpi;
                currrentVars->pitn[s] = facpi == 0 ? 0 : currrentVars->pitn[s] * facpi;
                currrentVars->pixx[s] = facpi == 0 ? 0 : currrentVars->pixx[s] * facpi;
                currrentVars->pixy[s] = facpi == 0 ? 0 : currrentVars->pixy[s] * facpi;
                currrentVars->pixn[s] = facpi == 0 ? 0 : currrentVars->pixn[s] * facpi;
                currrentVars->piyy[s] = facpi == 0 ? 0 : currrentVars->piyy[s] * facpi;
                currrentVars->piyn[s] = facpi == 0 ? 0 : currrentVars->piyn[s] * facpi;
                currrentVars->pinn[s] = facpi == 0 ? 0 : currrentVars->pinn[s] * facpi;
                currrentVars->Pi[s] = facPi == 0 ? 0 : currrentVars->Pi[s] * facPi;
                currrentVars->nbt[s] = facn == 0 ? 0 : currrentVars->nbt[s] * facn;
                currrentVars->nbx[s] = facn == 0 ? 0 : currrentVars->nbx[s] * facn;
                currrentVars->nby[s] = facn == 0 ? 0 : currrentVars->nby[s] * facn;
                currrentVars->nbn[s] = facn == 0 ? 0 : currrentVars->nbn[s] * facn;
            }
        }
    }
    nonFiniteCurrentCells[DENSITY_DILUTE] += nonFiniteDilute;
    nonFiniteCurrentCells[DENSITY_INTERMEDIATE] += nonFiniteIntermediate;
    nonFiniteCurrentCells[DENSITY_DENSE] += nonFiniteDense;
}
