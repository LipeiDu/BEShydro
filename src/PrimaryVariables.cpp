//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <math.h>
#include <stdlib.h>
#include <stdio.h>


#include "../include/PrimaryVariables.h"
#include "../include/DynamicalVariables.h"
#include "../include/LatticeParameters.h"
#include "../include/FullyDiscreteKurganovTadmorScheme.h"
#include "../include/EquationOfState.h"
#include "../include/Physics.h"

#define MAX_ITERS 100
#define VACUUM_ENERGY_DENSITY 1e-10
#define HBARC_GEV_FM 0.197326938   // [fm^-4], as abs_err in MUSIC

long vacuumCells = 0;                                 // cells set to vacuum
long revertedCells[DENSITY_CLASSES] = {0, 0, 0};      // cells without solution, kept at their previous values
long cappedCells = 0;                                 // dilute cells whose u^tau was capped
double freezeoutEnergyDensityDiagnostics = 0;

int energyDensityClass(PRECISION e) {
    if (e < physics.diluteEnergyDensityGeV / HBARC_GEV_FM) return DENSITY_DILUTE;
    if (e < freezeoutEnergyDensityDiagnostics) return DENSITY_INTERMEDIATE;
    return DENSITY_DENSE;
}

/**************************************************************************************************************************************************/
// calculate v, u^tau or energy density, Newton method
/**************************************************************************************************************************************************/

// designed for the case without baryon evolution
PRECISION energyDensityFromConservedVariables2(PRECISION ePrev, PRECISION M0, PRECISION M, PRECISION Pi, PRECISION rhobPrev) {
    if (physics.eos == EOS_CONFORMAL || physics.eos == EOS_CONFORMAL_BARYON)
        return fabs(sqrtf(4 * M0 * M0 - 3 * M) - M0);

    PRECISION e0 = ePrev;    //initial guess for energy density
    PRECISION rhob0 = rhobPrev;
    for(int j = 0; j < MAX_ITERS; ++j) {
        PRECISION p = equilibriumPressure(e0, rhobPrev);
        PRECISION cs2 = dPdE(e0, rhobPrev);
        
        PRECISION A = 1 / (M0 + p + Pi);
        PRECISION A2 = A * A;
        PRECISION B = M * M;
        
        PRECISION f = e0 - M0 + B * A;
        PRECISION fp = 1 - B * A2 * cs2;
        
        PRECISION e = e0 - f/fp;
        if(fabs(e - e0) <=  0.001 * fabs(e)) return e;
        e0 = e;
    }
    return NAN; // not converged
}

// designed for the case with baryon evolution: |v| from f(v) = v - Ms/(M0 + p(e, n) + Pi) = 0 with
// e = M0 - v Ms, n = N0 sqrt(1 - v^2). The root is bracketed by [0, Ms/M0] when p + Pi >= 0: Newton
// steps that leave the bracket are replaced by bisection, so the solver always converges. Returns NAN
// if no bracket exists (p + Pi < 0 at the upper end) and plain Newton does not converge.
PRECISION velocityFromConservedVariables(PRECISION M0, PRECISION Ms, PRECISION Pi, PRECISION N0, PRECISION vPrev) {

    if (Ms <= 0) return 0;

    auto fAndDerivative = [&](PRECISION v, PRECISION &fp) {
        PRECISION g    = sqrt(1 - v*v);
        PRECISION e0   = M0 - v*Ms;
        PRECISION n0   = N0*g;
        PRECISION A    = M0 + equilibriumPressure(e0, n0) + Pi;
        fp = 1 - Ms/(A*A) * (Ms*dPdE(e0, n0) + N0*dPdRhob(e0, n0)*v/g);
        return v - Ms/A;
    };

    PRECISION lo = 0, hi = Ms/M0, fp;
    bool bracketed = (fAndDerivative(hi, fp) >= 0);

    PRECISION v0 = vPrev;
    if (!(v0 >= lo && v0 <= hi)) v0 = 0.5*(lo + hi);

    for (int j = 0; j < MAX_ITERS; ++j) {
        PRECISION f = fAndDerivative(v0, fp);
        if (bracketed) {
            if (f < 0) lo = v0; else hi = v0;
        }
        PRECISION v = v0 - f/fp;
        if (bracketed && !(v > lo && v < hi)) v = 0.5*(lo + hi);   // also catches NaN
        if (fabs(v - v0) <= 0.001*fabs(v) || (bracketed && hi - lo <= 1e-12*hi)) return v;
        v0 = v;
        if (!bracketed && !(v0 >= 0 && v0 < 1)) return NAN;
    }
    return bracketed ? 0.5*(lo + hi) : NAN;
}

// designed for the case with baryon evolution
PRECISION utauFromConservedVariables(PRECISION M0, PRECISION Ms, PRECISION Pi, PRECISION N0, PRECISION utPrev) {

    PRECISION u0 = utPrev;
    PRECISION e0 = M0 - Ms * sqrt(1 - 1 / (u0 * u0));
    PRECISION rhob0 = N0 / u0;
    PRECISION alpha = 1;
    
    for(int j = 0; j < MAX_ITERS; ++j) {
        PRECISION p    = equilibriumPressure(e0, rhob0);
        PRECISION dp_de  = dPdE(e0, rhob0);
        PRECISION dp_drhob = dPdRhob(e0, rhob0);
        
        PRECISION u02 = u0 * u0;
        PRECISION v0 = sqrt(1 - 1 / u02);
        PRECISION de_du0 = - Ms / (u02 * u0 * v0 + 1.e-10);
        PRECISION drhob_du0 = - N0 / (u02 + 1.e-10);
        PRECISION dp_du0 = dp_drhob * drhob_du0 + dp_de * de_du0;
        
        PRECISION epsum = e0 + p + Pi;
        PRECISION mpsum = M0 + p + Pi;
        
        PRECISION f = u0 - sqrt(mpsum / epsum);
        PRECISION fp  = 1 - 0.5 * dp_du0 * (1 - mpsum / epsum) / sqrt(mpsum * epsum);
        
        PRECISION u = u0 - alpha*f/fp;
        if (!(u >= 1)) u = 0.5*(u0 + 1);   // stay in the physical range u^tau >= 1 (also catches NaN)
        
        if(fabs(u - u0) <=  0.001 * fabs(u)) return u;
        
        u0 = u;
        e0 = M0 - Ms * sqrt(1 - 1 / (u0 * u0));
        rhob0 = N0 / u0;
        
        if(j == floor(0.4 * MAX_ITERS)) alpha = 0.9;//In case the root solver oscillates back and forth forever
    }
    
    return NAN; // not converged
}

/**************************************************************************************************************************************************/
// calculate primary variables u^\mu, e, rhob and pressure etc., from T^\tau^mu N^\tau and dissipative components
/**************************************************************************************************************************************************/

int getInferredVariables(PRECISION t, const PRECISION * const __restrict__ q, PRECISION ePrev, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, PRECISION utPrev, PRECISION * const __restrict__ ut, PRECISION * const __restrict__ ux, PRECISION * const __restrict__ uy, PRECISION * const __restrict__ un, PRECISION rhobPrev, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ T, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ seq) {
    
	PRECISION ttt = q[0];
	PRECISION ttx = q[1];
	PRECISION tty = q[2];
	PRECISION ttn = q[3];
	PRECISION pitt = q[4];
	PRECISION pitx = q[5];
	PRECISION pity = q[6];
	PRECISION pitn = q[7];
	PRECISION Pi = q[NUMBER_CONSERVED_VARIABLES_NO_BULK];
    PRECISION Nbt = q[NUMBER_CONSERVED_VARIABLES];
    PRECISION nbt = q[NUMBER_CONSERVED_VARIABLES+1];
    PRECISION nbx = q[NUMBER_CONSERVED_VARIABLES+2];
    PRECISION nby = q[NUMBER_CONSERVED_VARIABLES+3];
    PRECISION nbn = q[NUMBER_CONSERVED_VARIABLES+4];
    
	PRECISION M0 = ttt - pitt;
	PRECISION M1 = ttx - pitx;
	PRECISION M2 = tty - pity;
	PRECISION M3 = ttn - pitn;
    PRECISION N0 = Nbt - nbt;
	PRECISION M  = M1 * M1 + M2 * M2 + t * t * M3 * M3;
    PRECISION Ms = sqrt(M);

    // vacuum (as MUSIC): e = VACUUM_ENERGY_DENSITY, n = 0, fluid at rest
    if (M0 < VACUUM_ENERGY_DENSITY) {
        *e = VACUUM_ENERGY_DENSITY; *rhob = 0;
        *ut = 1; *ux = 0; *uy = 0; *un = 0;
        *p = equilibriumPressure(*e, *rhob);
        *T = effectiveTemperature(*e, *rhob);
        *alphaB = physics.baryon ? chemicalPotentialOverT(*e, *rhob) : 0.0;
        *seq = equilibriumEntropy(*e, *rhob, *p, *T, *alphaB);
        return 0;
    }

    // no solution with |v| < 1 exists if the momentum exceeds the energy
    if (!(Ms < M0)) return 2;

    //**************************************************************************
    // SECTION I: baryon evolution is off
    //**************************************************************************
    
    if (!physics.baryon) {
    
    *e = energyDensityFromConservedVariables2(ePrev, M0, M, Pi, rhobPrev);
    if (isnan(*e) || isinf(*e)) return 1;
    
    *p = equilibriumPressure(*e, rhobPrev);

	PRECISION P = *p + Pi;
	PRECISION E = 1/(*e + P);
    
	*ut = sqrtf((M0 + P) * E);
	PRECISION E2 = E/(*ut);
	*ux = M1 * E2;
	*uy = M2 * E2;
	*un = M3 * E2;

    //baryon density is not evolving by default
    *rhob = rhobPrev;
    
    *T = effectiveTemperature(*e, *rhob);
    
    *seq = equilibriumEntropy(*e, 0.0, *p, *T, 0.0);
    
        return 0;
    }

    //**************************************************************************
    // SECTION II: baryon evolution is on
    //**************************************************************************


    
    PRECISION v0 = 0;
    PRECISION u0 = 0;

    PRECISION vPrev = sqrt(1-1/(utPrev*utPrev));
    
    v0 = velocityFromConservedVariables(M0, Ms, Pi, N0, vPrev);
    
    
    if(v0<0.563624&&v0>=0)
    {
        *e    = M0 - v0 * Ms;
        *rhob = N0 * sqrt(1 - v0*v0);

        *p = equilibriumPressure(*e, *rhob);
    
        PRECISION P  = *p + Pi;
        PRECISION v1 = M1/(M0 + P);
        PRECISION v2 = M2/(M0 + P);
        PRECISION v3 = M3/(M0 + P);
        u0  = 1/sqrt(1 - v0*v0);
        *ut = u0;
        *ux = u0 * v1;
        *uy = u0 * v2;
        *un = u0 * v3;
    }
    else
    {

        // large velocities: u^tau is better conditioned; the bracketed v is the fallback
        u0 = utauFromConservedVariables(M0, Ms, Pi, N0, utPrev);
        if (!(u0 >= 1) && v0 >= 0 && v0 < 1) u0 = 1/sqrt(1 - v0*v0);
        
        
        *e    = M0 - Ms * sqrt(1 - 1/(u0*u0));
        *rhob = N0/u0;
        
        *p = equilibriumPressure(*e, *rhob);
        
        PRECISION P  = *p + Pi;
        *ut = u0;
        *ux = u0 * M1/(M0 + P);
        *uy = u0 * M2/(M0 + P);
        *un = u0 * M3/(M0 + P);
    }
    
    if (isnan(*e)||isinf(*e)) return 1;
    
    
    *T = effectiveTemperature(*e, *rhob);
    *alphaB = chemicalPotentialOverT(*e, *rhob);
    if (isnan(*alphaB)) *alphaB = 0.0;

    // a non-finite pressure, temperature or flow velocity is a failed recovery as well
    if (!isfinite(*p) || !isfinite(*T) || !isfinite(*ut) || !isfinite(*ux) || !isfinite(*uy) || !isfinite(*un)) return 1;

    *seq = equilibriumEntropy(*e, *rhob, *p, *T, *alphaB);
    
    return 0;
}


// smooth switch from 0 at E = 0 to 1 for E >> cutoff (width cutoff/5), E and cutoff in GeV/fm^3
static inline PRECISION dilutenessFactor(PRECISION E, PRECISION cutoff) {
    if (cutoff <= 0) return 1;
    PRECISION w  = 0.2 * cutoff;
    PRECISION f0 = 1/(exp(cutoff/w) + 1);
    PRECISION f  = (1/(exp(-(E - cutoff)/w) + 1) - f0) / (1 - f0);
    return fmin(1.0, fmax(0.0, f));
}

/**************************************************************************************************************************************************/
// kernel for setting primary variables
/**************************************************************************************************************************************************/

void setInferredVariablesKernel(CONSERVED_VARIABLES * const __restrict__ q, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, const FLUID_VELOCITY * const __restrict__ uPrev, FLUID_VELOCITY * const __restrict__ u, PRECISION t, void * latticeParams, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ T, PRECISION * const __restrict__ seq) {
    
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    
    int ncx,ncy,ncz;
    ncx = lattice->numComputationalLatticePointsX;
    ncy = lattice->numComputationalLatticePointsY;
    ncz = lattice->numComputationalLatticePointsRapidity;
    
    long vacuum = 0, revertedDilute = 0, revertedIntermediate = 0, revertedDense = 0, capped = 0;
    const PRECISION utMax = physics.diluteMaxLorentzFactor;
    const PRECISION eDilute = physics.diluteEnergyDensityGeV / HBARC_GEV_FM;
#pragma omp parallel for collapse(3) schedule(dynamic, 64) reduction(+:vacuum,revertedDilute,revertedIntermediate,revertedDense,capped)
    for(int k = 2; k < ncz-2; ++k) {
        for(int j = 2; j < ncy-2; ++j) {
            for(int i = 2; i < ncx-2; ++i) {
                
                int s = columnMajorLinearIndex(i, j, k, ncx, ncy);
                
                //**************************************************************************
                // updated Tmunu, Nbmu, shear and bulk pressure
                //**************************************************************************
                
                PRECISION q_s[NUMBER_ALL_EVOLVING_VARIABLES];
                
                q_s[0] = q->ttt[s];
                q_s[1] = q->ttx[s];
                q_s[2] = q->tty[s];
                q_s[3] = q->ttn[s];
                q_s[4] = q->pitt[s];
                q_s[5] = q->pitx[s];
                q_s[6] = q->pity[s];
                q_s[7] = q->pitn[s];
                q_s[8] = q->pixx[s];
                q_s[9] = q->pixy[s];
                q_s[10] = q->pixn[s];
                q_s[11] = q->piyy[s];
                q_s[12] = q->piyn[s];
                q_s[13] = q->pinn[s];
                q_s[NUMBER_CONSERVED_VARIABLES_NO_BULK] = q->Pi[s];
                q_s[NUMBER_CONSERVED_VARIABLES] = q->Nbt[s];
                q_s[NUMBER_CONSERVED_VARIABLES+1] = q->nbt[s];
                q_s[NUMBER_CONSERVED_VARIABLES+2] = q->nbx[s];
                q_s[NUMBER_CONSERVED_VARIABLES+3] = q->nby[s];
                q_s[NUMBER_CONSERVED_VARIABLES+4] = q->nbn[s];
            
                // switch the baryon diffusion current off in dilute cells before the primary variables are
                // inferred: n = (N^tau - n^tau)/u^tau would otherwise take an unregulated n^tau, giving large
                // mu_B/T, whose gradients drive n^mu further (an instability at the dilute edge)
                if (physics.baryonDiffusion) {
                    PRECISION f = dilutenessFactor((q_s[0] - q_s[4]) * HBARC_GEV_FM, physics.diluteEnergyDensityGeV);
                    if (f < 1) {
                        for (int m = 1; m <= 4; ++m) q_s[NUMBER_CONSERVED_VARIABLES+m] *= f;
                        q->nbt[s] *= f; q->nbx[s] *= f; q->nby[s] *= f; q->nbn[s] *= f;
                    }
                }

                // old flow velocity
                PRECISION ut_s = uPrev->ut[s];
                
                //**************************************************************************
                // _e, _rhob, _p, _alphaB etc. will have updated values.
                //**************************************************************************
                
                PRECISION _e,_rhob,_p,_T,_alphaB,_ut,_ux,_uy,_un,_seq;
                
                // as MUSIC (Reconst): a cell with T^{tau tau} below VACUUM_ENERGY_DENSITY is vacuum
                // (e = VACUUM_ENERGY_DENSITY, n = 0, fluid at rest); a cell without physical solution
                // keeps e, n and u^mu of the previous stage
                if (q_s[0] - q_s[4] < VACUUM_ENERGY_DENSITY) ++vacuum;
                if (getInferredVariables(t,q_s,e[s],&_e,&_p,ut_s,&_ut,&_ux,&_uy,&_un,rhob[s],&_rhob,&_T,&_alphaB,&_seq) != 0) {
                    switch (energyDensityClass(e[s])) {
                        case DENSITY_DILUTE:       ++revertedDilute; break;
                        case DENSITY_INTERMEDIATE: ++revertedIntermediate; break;
                        default:                   ++revertedDense;
                    }
                    _e = e[s];
                    _rhob = fmax(0.0, rhob[s]);
                    _ut = uPrev->ut[s]; _ux = uPrev->ux[s]; _uy = uPrev->uy[s]; _un = uPrev->un[s];
                    _p = equilibriumPressure(_e, _rhob);
                    _T = effectiveTemperature(_e, _rhob);
                    _alphaB = physics.baryon ? chemicalPotentialOverT(_e, _rhob) : 0.0;
                    _seq = equilibriumEntropy(_e, _rhob, _p, _T, _alphaB);
                }
                
                // dilute cells: cap u^tau (their energy in the lab frame grows like e u_tau^2 and the
                // scheme is not reliable for ultra-relativistic, nearly empty cells); T^{tau mu} and N^tau
                // are recomputed so that the conserved variables stay consistent with (e, n, u)
                if (utMax > 1 && _e < eDilute && _ut > utMax) {
                    ++capped;
                    PRECISION k = sqrt((utMax*utMax - 1)/(_ut*_ut - 1));
                    _ux *= k; _uy *= k; _un *= k; _ut = utMax;
                    PRECISION P = _p + q->Pi[s];
                    q->ttt[s] = Ttt(_e, P, _ut, q->pitt[s]);
                    q->ttx[s] = Ttx(_e, P, _ut, _ux, q->pitx[s]);
                    q->tty[s] = Tty(_e, P, _ut, _uy, q->pity[s]);
                    q->ttn[s] = Ttn(_e, P, _ut, _un, q->pitn[s]);
                    if (physics.baryon) q->Nbt[s] = Nbt(_rhob, _ut, q->nbt[s]);
                }

                //**************************************************************************
                // pass the updated value to external arries
                //**************************************************************************
                e[s] = _e;
                rhob[s]  = _rhob;
                T[s] = _T;
                seq[s] = _seq;
                
                p[s] = _p;

                u->ut[s] = _ut;
                u->ux[s] = _ux;
                u->uy[s] = _uy;
                u->un[s] = _un;

                if (physics.baryon) alphaB[s] = _alphaB;
            }
        }
    }
    vacuumCells += vacuum;
    revertedCells[DENSITY_DILUTE] += revertedDilute;
    revertedCells[DENSITY_INTERMEDIATE] += revertedIntermediate;
    revertedCells[DENSITY_DENSE] += revertedDense;
    cappedCells += capped;
}


/**************************************************************************************************************************************************/
// Components of T^{\mu\nu} and Nb^{\mu} in (\tau,x,y,\eta_s)-coordinates
/**************************************************************************************************************************************************/

PRECISION Ttt(PRECISION e, PRECISION p, PRECISION ut, PRECISION pitt) {
	return (e+p)*ut*ut-p+pitt;
}

PRECISION Ttx(PRECISION e, PRECISION p, PRECISION ut, PRECISION ux, PRECISION pitx) {
	return (e+p)*ut*ux+pitx;
}
 
PRECISION Tty(PRECISION e, PRECISION p, PRECISION ut, PRECISION uy, PRECISION pity) {
	return (e+p)*ut*uy+pity;
}

PRECISION Ttn(PRECISION e, PRECISION p, PRECISION ut, PRECISION un, PRECISION pitn) {
	return (e+p)*ut*un+pitn;
}
 
 
PRECISION Tnn(PRECISION e, PRECISION p, PRECISION un, PRECISION pinn, PRECISION t) {
	return (e+p)*un*un+p/t/t+pinn;
}

PRECISION Nbt(PRECISION rhob, PRECISION ut, PRECISION nbt){
    return rhob*ut+nbt;
}

