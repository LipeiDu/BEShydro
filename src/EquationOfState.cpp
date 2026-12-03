//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "../include/DynamicalVariables.h"
#include "../include/EquationOfState.h"
#include "../include/Physics.h"

#define HBARC 0.197326938

// number of entries in the tabulated (e, rhob) equations of state
#define EOS_TABLE_SIZE 188580

/**************************************************************************************************************************************************/
// Equation of State tables, X(e, rhob)
// (1) conformal, see e.g. 1204.6710                  -> eos/EOS3
// (2) NEOS-B, PRC 98 (2018) 034916                    -> eos/neosb
/**************************************************************************************************************************************************/

// conformal EoS with baryon: three-column tables (e, rhob, value); p = e/3 needs no table
static void readConformalTable(const char *fname, PRECISION *values)
{
    FILE *fp = fopen(fname, "r");
    if (fp == NULL) {
        printf("The EOS file %s was not opened...\n", fname);
        exit(-1);
    }
    double energy, baryon;
    for (int i = 0; i < EOS_TABLE_SIZE; ++i) {
        if (fscanf(fp, "%lf %lf %lf", &energy, &baryon, &values[i]) != 3) {
            printf("The EOS file %s is too short...\n", fname);
            exit(-1);
        }
    }
    fclose(fp);
}

static void readConformalBaryonTables()
{
    printf("The conformal EOS with baryon density is used...\n");
    readConformalTable("eos/EOS3/conformal_eos_t.dat", EOState->Temperature);
    readConformalTable("eos/EOS3/conformal_eos_mbovert.dat", EOState->alphab);
    printf("Equation of State table is read in.\n");
}

// NEOS: seven tables with five values per line.
//   NEOS-B   (eos/neosb/neos<j>_{t,p,mub}.dat):        mu_Q = mu_S = 0
//   NEOS-BQS (eos/neosbqs/neos<j>qs_{t,p,mub,muq}.dat): n_S = 0, n_Q = 0.4 n_B (MUSIC EOS_to_use = 14)
static FILE * openTable(const char *dir, int j, const char *tag, const char *quantity)
{
    char fname[255];
    snprintf(fname, sizeof(fname), "%s/neos%d%s_%s.dat", dir, j, tag, quantity);
    FILE *fp = fopen(fname, "r");
    if (fp == NULL) {
        printf("The NEOS file %s was not opened...\n", fname);
        exit(-1);
    }
    return fp;
}

static void readNEOSTables(const char *dir, const char *tag, bool withMuQ)
{
    printf("The NEOS (%s) is used...\n", dir);

    int ne, nb;
    int idx = 0;
    double drhob;

    for(int j = 1; j <= 7; ++j){
        FILE *eosfilet  = openTable(dir, j, tag, "t");
        FILE *eosfilep  = openTable(dir, j, tag, "p");
        FILE *eosfilemb = openTable(dir, j, tag, "mub");
        FILE *eosfilemq = withMuQ ? openTable(dir, j, tag, "muq") : NULL;

        fscanf(eosfilet,"%*[^\n]%*c");
        fscanf(eosfilet,"%lf%*s%d%d%*c", &drhob, & nb, & ne);

        fscanf(eosfilep,"%*[^\n]%*c%*[^\n]%*c");
        fscanf(eosfilemb,"%*[^\n]%*c%*[^\n]%*c");
        if (eosfilemq) fscanf(eosfilemq,"%*[^\n]%*c%*[^\n]%*c");

        int ngrid = (nb + 1) * (ne + 1);
        int nline = ngrid/5; // 5 columns per line

        for(int i = 0; i < nline; ++i)
        {
            fscanf(eosfilet,"%le %le %le %le %le\n", & EOState->Temperature[idx], & EOState->Temperature[idx+1], & EOState->Temperature[idx+2],
                   & EOState->Temperature[idx+3], & EOState->Temperature[idx+4]);

            fscanf(eosfilep,"%le %le %le %le %le\n", & EOState->Pressure[idx], & EOState->Pressure[idx+1], & EOState->Pressure[idx+2],
                   & EOState->Pressure[idx+3], & EOState->Pressure[idx+4]);

            fscanf(eosfilemb,"%le %le %le %le %le\n", & EOState->alphab[idx], & EOState->alphab[idx+1], & EOState->alphab[idx+2],
                   & EOState->alphab[idx+3], & EOState->alphab[idx+4]);

            if (eosfilemq)
                fscanf(eosfilemq,"%le %le %le %le %le\n", & EOState->alphaQ[idx], & EOState->alphaQ[idx+1], & EOState->alphaQ[idx+2],
                       & EOState->alphaQ[idx+3], & EOState->alphaQ[idx+4]);

            // store mu/T
            // (the corner e = n = 0 of the first table has T = 0; mu/T is set to 0 there)
            for (int m = 0; m < 5; ++m) {
                double Tm = EOState->Temperature[idx+m];
                EOState->alphab[idx+m] = Tm > 0 ? EOState->alphab[idx+m]/Tm : 0.0;
                if (eosfilemq) EOState->alphaQ[idx+m] = Tm > 0 ? EOState->alphaQ[idx+m]/Tm : 0.0;
            }

            idx = idx + 5;
        }

        fclose(eosfilet);
        fclose(eosfilep);
        fclose(eosfilemb);
        if (eosfilemq) fclose(eosfilemq);
    }

    printf("NEOS table is read in.\n");
}

void loadEquationOfState()
{
    switch (physics.eos) {
        case EOS_NEOS:             readNEOSTables("eos/neosb", "", false); break;
        case EOS_NEOS_BQS:         readNEOSTables("eos/neosbqs", "qs", true); break;
        case EOS_CONFORMAL_BARYON: readConformalBaryonTables(); break;
        case EOS_WB:               printf("The Wuppertal-Budapest EOS (no baryon density) is used...\n"); break;
        case EOS_CONFORMAL:        printf("The conformal EOS p = e/3 (no baryon density) is used...\n"); break;
        case EOS_BOLTZMANN:        printf("The massless Boltzmann gas EOS with baryon density is used...\n"); break;
    }
}

/**************************************************************************************************************************************************/
// Functions for bilinear interpolation
/**************************************************************************************************************************************************/

// column major index for 2d array
int columnIndex(int i, int j, int nrhob){
    return j + nrhob * i;
}

// Bilinear interplotion function
inline PRECISION biLinearInterpolation(PRECISION x, PRECISION y, PRECISION q11, PRECISION q12, PRECISION q21, PRECISION q22, PRECISION x1, PRECISION x2, PRECISION y1, PRECISION y2){
    PRECISION x2x1, y2y1, x2x, y2y, yy1, xx1;
    x2x1 = x2 - x1;
    y2y1 = y2 - y1;
    x2x  = x2 - x;
    y2y  = y2 - y;
    yy1  = y - y1;
    xx1  = x - x1;
    return 1.0 / (x2x1 * y2y1) * (q11 * x2x * y2y + q21 * xx1 * y2y + q12 * x2x * yy1 + q22 * xx1 * yy1);
}

// If (e, rhob) lies in the nontivial zone, this function can do 2D interpolation to give the inferred value for (e, rhob)
PRECISION InferredPrimaryVariable(PRECISION e, PRECISION rhob, PRECISION e_start, PRECISION d_e, int nrhob, PRECISION d_rhob, int index_start, const PRECISION * const __restrict__ EOS_Variable){
    
    int m, n;
    int s11, s12, s21, s22;
    PRECISION e1, e2, rhob1, rhob2;
    PRECISION Q11, Q12, Q21, Q22;
    
    if (!(e >= e_start) || !(rhob >= 0)) return NAN;   // also catches NaN: never index outside the table

    m = floor((e-e_start)/d_e);
    n = floor(rhob/d_rhob);
    
    e1 = e_start + d_e * m;
    e2 = e_start + d_e * (m+1);
    
    rhob1 = d_rhob * n;
    rhob2 = d_rhob * (n+1);
    
    s11 = index_start + columnIndex(m,n,nrhob);
    s12 = index_start + columnIndex(m,n+1,nrhob);
    s21 = index_start + columnIndex(m+1,n,nrhob);
    s22 = index_start + columnIndex(m+1,n+1,nrhob);
    
    Q11 = EOS_Variable[s11];
    Q12 = EOS_Variable[s12];
    Q21 = EOS_Variable[s21];
    Q22 = EOS_Variable[s22];
    
    return biLinearInterpolation(e, rhob, Q11, Q12, Q21, Q22, e1, e2, rhob1, rhob2);
}


/**************************************************************************************************************************************************/
// Zone lookups for the (e, rhob) tables, By Lipei Jan 18, 2018
/* input units: e [1/fm^4], rhob [1/fm^3]; output: table units rescaled by hbarc*/
/**************************************************************************************************************************************************/

// (e, rhob) can lie in the triavial zone, the value will be trivially equal to the value at the edge of the nontrivial zone.
static PRECISION primaryVariablesEOS(PRECISION e, PRECISION rhob, const PRECISION * const __restrict__ EOS_Variable){
    
    PRECISION e0 = e*HBARC;
    PRECISION rhob0 = rhob;
    if (!(e0 >= 0) || !(rhob0 >= 0)) return NAN;      // negative or NaN input: no table lookup
    if (e0 > 2209.35) e0 = 2209.35;                    // beyond the table: its last row
    
    if((0<=e0) && (e0<0.0036))
    {
        if((0<=rhob0) && (rhob0<=0.00498))//zone 1
            return InferredPrimaryVariable(e0, rhob0, 0.0, 0.0003, 500, 0.00001, 0, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 0.00499, 0.0, 0.0003, 500, 0.00001, 0, EOS_Variable)/HBARC;
    }
    else if((0.0036<=e0) && (e0<0.015))
    {
        if((0<=rhob0) && (rhob0<=0.0149))//zone 2
            return InferredPrimaryVariable(e0, rhob0, 0.0036, 0.0006, 300, 0.00005, 6500, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 0.01495, 0.0036, 0.0006, 300, 0.00005, 6500, EOS_Variable)/HBARC;
    }
    else if((0.015<=e0) && (e0<0.045))
    {
        if((0<=rhob0) && (rhob0<=0.0445))//zone 3
            return InferredPrimaryVariable(e0, rhob0, 0.015, 0.001, 180, 0.00025, 12500, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 0.04475, 0.015, 0.001, 180, 0.00025, 12500, EOS_Variable)/HBARC;
    }
    else if((0.045<=e0) && (e0<0.455))
    {
        if((0<=rhob0) && (rhob0<=0.496))//zone 4
            return InferredPrimaryVariable(e0, rhob0, 0.045, 0.01, 250, 0.002, 18080, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 0.498, 0.045, 0.01, 250, 0.002, 18080, EOS_Variable)/HBARC;
    }
    else if((0.455<=e0) && (e0<20.355))
    {
        if((0<=rhob0) && (rhob0<=3.48))//zone 5
            return InferredPrimaryVariable(e0, rhob0, 0.455, 0.1, 350, 0.01, 28580, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 3.49, 0.455, 0.1, 350, 0.01, 28580, EOS_Variable)/HBARC;
    }
    else if((20.355<=e0)&(e0<219.355))
    {
        if((0<=rhob0) && (rhob0<=12.4))//zone 6
            return InferredPrimaryVariable(e0, rhob0, 20.355, 1, 250, 0.05, 98580, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 12.45, 20.355, 1, 250, 0.05, 98580, EOS_Variable)/HBARC;
    }
    else
    {
        if((0<=rhob0) && (rhob0<=39.6))//zone 7
            return InferredPrimaryVariable(e0, rhob0, 219.355, 10, 200, 0.2, 148580, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 39.8, 219.355, 10, 200, 0.2, 148580, EOS_Variable)/HBARC;
    }
}

// very similar to primaryVariablesEOS, but some numbers are different
static PRECISION primaryVariablesConformalEOS(PRECISION e, PRECISION rhob, const PRECISION * const __restrict__ EOS_Variable){
    
    PRECISION e0 = e*HBARC;
    PRECISION rhob0 = rhob;
    if (!(e0 >= 0) || !(rhob0 >= 0)) return NAN;      // negative or NaN input: no table lookup
    if (e0 > 2209.35) e0 = 2209.35;                    // beyond the table: its last row
    
    if((0<=e0) && (e0<0.0036))
    {
        if((0<=rhob0) && (rhob0<=0.0249))//zone 1
            return InferredPrimaryVariable(e0, rhob0, 0.0, 0.0003, 500, 0.00005, 0, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 0.02495, 0.0, 0.0003, 500, 0.00005, 0, EOS_Variable)/HBARC;
    }
    else if((0.0036<=e0) && (e0<0.015))
    {
        if((0<=rhob0) && (rhob0<=0.0740))//zone 2
            return InferredPrimaryVariable(e0, rhob0, 0.0036, 0.0006, 300, 0.00025, 6500, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 0.07475, 0.0036, 0.0006, 300, 0.00025, 6500, EOS_Variable)/HBARC;
    }
    else if((0.015<=e0) && (e0<0.045))
    {
        if((0<=rhob0) && (rhob0<=0.445))//zone 3
            return InferredPrimaryVariable(e0, rhob0, 0.015, 0.001, 180, 0.0025, 12500, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 0.4475, 0.015, 0.001, 180, 0.0025, 12500, EOS_Variable)/HBARC;
    }
    else if((0.045<=e0) && (e0<0.455))
    {
        if((0<=rhob0) && (rhob0<=1.488))//zone 4
            return InferredPrimaryVariable(e0, rhob0, 0.045, 0.01, 250, 0.006, 18080, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 1.494, 0.045, 0.01, 250, 0.006, 18080, EOS_Variable)/HBARC;
    }
    else if((0.455<=e0) && (e0<20.355))
    {
        if((0<=rhob0) && (rhob0<=6.96))//zone 5
            return InferredPrimaryVariable(e0, rhob0, 0.455, 0.1, 350, 0.02, 28580, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 6.98, 0.455, 0.1, 350, 0.02, 28580, EOS_Variable)/HBARC;
    }
    else if((20.355<=e0)&(e0<219.355))
    {
        if((0<=rhob0) && (rhob0<=24.8))//zone 6
            return InferredPrimaryVariable(e0, rhob0, 20.355, 1, 250, 0.1, 98580, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 24.9, 20.355, 1, 250, 0.1, 98580, EOS_Variable)/HBARC;
    }
    else
    {
        if((0<=rhob0) && (rhob0<=39.6))//zone 7
            return InferredPrimaryVariable(e0, rhob0, 219.355, 10, 200, 0.2, 148580, EOS_Variable)/HBARC;
        else
            return InferredPrimaryVariable(e0, 39.8, 219.355, 10, 200, 0.2, 148580, EOS_Variable)/HBARC;
    }
}


/**************************************************************************************************************************************************/
// Equation of State, functions X(e, rhob), dispatched on physics.eos
/**************************************************************************************************************************************************/

// electric-charge chemical potential over T (NEOS-BQS only; n_Q = 0.4 n_B, n_S = 0)
PRECISION chargeChemicalPotentialOverT(PRECISION e, PRECISION rhob){
    if (physics.eos != EOS_NEOS_BQS) return 0.0;
    return copysign(primaryVariablesEOS(e, fabs(rhob), EOState->alphaQ)*HBARC, rhob);
}

PRECISION equilibriumEntropy(PRECISION e, PRECISION rhob, PRECISION p, PRECISION T, PRECISION alphaB){
    PRECISION s = (e + p) / T - alphaB * rhob;
    if (physics.eos == EOS_NEOS_BQS) s -= 0.4 * chargeChemicalPotentialOverT(e, rhob) * rhob;
    if(s<0.0){
        s = 1.e-10;
    }
    return s;
}

// entropy density of the equation of state at (e, rhob)
PRECISION entropyDensity(PRECISION e, PRECISION rhob){
    PRECISION p = equilibriumPressure(e, rhob);
    PRECISION T = effectiveTemperature(e, rhob);
    PRECISION alphaB = chemicalPotentialOverT(e, rhob);
    return equilibriumEntropy(e, rhob, p, T, alphaB);
}

// energy density [fm^-4] with entropy density s [fm^-3] at baryon density rhob [fm^-3],
// by bisection as in MUSIC (EOS_base::get_s2e_finite_rhob)
PRECISION energyDensityFromEntropy(PRECISION s, PRECISION rhob){
    double eLower = 1e-15;
    double eUpper = 2209.355/HBARC;       // upper end of the tabulated EOS (2209 GeV/fm^3)
    if (s <= entropyDensity(eLower, rhob)) return eLower;
    if (s > entropyDensity(eUpper, rhob)) {
        fprintf(stderr, "energyDensityFromEntropy: s = %g fm^-3 is beyond the EOS table.\n", s);
        exit(-1);
    }
    for (int iter = 0; iter < 1000; ++iter) {
        double eMid = 0.5*(eLower + eUpper);
        if ((eUpper - eLower) <= 1e-8*eMid || (eUpper - eLower) <= 1e-15) return eMid;
        if (s < entropyDensity(eMid, rhob)) eUpper = eMid;
        else eLower = eMid;
    }
    fprintf(stderr, "energyDensityFromEntropy: no convergence for s = %g, rhob = %g.\n", s, rhob);
    exit(-1);
}

// hbarc to give unitless output
PRECISION chemicalPotentialOverT(PRECISION e, PRECISION rhob){
    switch (physics.eos) {
        case EOS_NEOS:
        case EOS_NEOS_BQS:         // mu_B has the sign of rhob (as in MUSIC)
            return copysign(primaryVariablesEOS(e, fabs(rhob), EOState->alphab)*HBARC, rhob);
        case EOS_CONFORMAL_BARYON: return copysign(primaryVariablesConformalEOS(e, fabs(rhob), EOState->alphab)*HBARC, rhob);
        case EOS_BOLTZMANN:        return (PRECISION) log(27*M_PI*M_PI/16) + 4*log(rhob) - 3*log(e);
        default:                   return 0.0;
    }
}

PRECISION equilibriumPressure(PRECISION e, PRECISION rhob) {
    switch (physics.eos) {
        case EOS_NEOS:
        case EOS_NEOS_BQS: return primaryVariablesEOS(e, fabs(rhob), EOState->Pressure);
        case EOS_WB:   return equilibriumPressureWB(e);
        default:       return e/3.0;
    }
}

PRECISION effectiveTemperature(PRECISION e, PRECISION rhob) {
    switch (physics.eos) {
        case EOS_NEOS:
        case EOS_NEOS_BQS:         return primaryVariablesEOS(e, fabs(rhob), EOState->Temperature);
        case EOS_CONFORMAL_BARYON: return primaryVariablesConformalEOS(e, fabs(rhob), EOState->Temperature);
        case EOS_WB:               return effectiveTemperatureWB(e);
        case EOS_BOLTZMANN:        return e/rhob/3.0;
        default:                   return powf(e/EOS_FACTOR, 0.25);
    }
}

PRECISION speedOfSoundSquared(PRECISION e, PRECISION rhob) {
    switch (physics.eos) {
        case EOS_NEOS:
        case EOS_NEOS_BQS: {
            PRECISION p = equilibriumPressure(e, rhob);
            PRECISION dp_drhob = dPdRhob(e, rhob);
            PRECISION dp_de = dPdE(e, rhob);
            return dp_de + rhob / (e + p) * dp_drhob;
        }
        case EOS_WB: return dpdeWB(e);
        default:     return 1/3.0;
    }
}

PRECISION dPdRhob(PRECISION e, PRECISION rhob){
    if (physics.eos != EOS_NEOS && physics.eos != EOS_NEOS_BQS) return 0.0;

    // here e0 unit is GeV/fm^3
    PRECISION e0 = e*HBARC;
    PRECISION delta_rhob = 0.0;
    if((0<=e0) && (e0<0.0036))
        delta_rhob = 0.00001;
    else if((0.0036<=e0) && (e0<0.015))
        delta_rhob = 0.00005;
    else if((0.015<=e0) && (e0<0.045))
        delta_rhob = 0.00025;
    else if((0.045<=e0) && (e0<0.455))
        delta_rhob = 0.002;
    else if((0.455<=e0) && (e0<20.355))
        delta_rhob = 0.01;
    else if((20.355<=e0)&(e0<219.355))
        delta_rhob = 0.05;
    else
        delta_rhob = 0.2;
    
    // here inputs and outputs units should in fm
    // p is even in rhob (charge conjugation), so dp/drhob is odd: evaluate at |rhob|, restore the sign
    PRECISION n = fabs(rhob);
    PRECISION rhobp, rhobm, pp, pm, p0;
    rhobp = (n + 0.1 * delta_rhob);
    rhobm = (n - 0.1 * delta_rhob);
    
    pp = primaryVariablesEOS(e, rhobp, EOState->Pressure);
    if(rhobm>=0){
        pm = primaryVariablesEOS(e, rhobm, EOState->Pressure);
        return copysign(1.0, rhob) * (pp-pm)/(rhobp - rhobm);
    }else{
        p0 = primaryVariablesEOS(e, n, EOState->Pressure);
        return copysign(1.0, rhob) * (pp-p0)/(rhobp - n);
    }
}

PRECISION dPdE(PRECISION e, PRECISION rhob) {
    switch (physics.eos) {
        case EOS_NEOS:
        case EOS_NEOS_BQS: break;
        case EOS_WB:   return dpdeWB(e);
        default:       return 1.0/3.0;
    }

    PRECISION e0 = e*HBARC;
    PRECISION delta_e = 0;
    if((0<=e0) && (e0<0.0036))
        delta_e = 0.0003;
    else if((0.0036<=e0) && (e0<0.015))
        delta_e = 0.0006;
    else if((0.015<=e0) && (e0<0.045))
        delta_e = 0.001;
    else if((0.045<=e0) && (e0<0.455))
        delta_e = 0.01;
    else if((0.455<=e0) && (e0<20.355))
        delta_e = 0.1;
    else if((20.355<=e0)&(e0<219.355))
        delta_e = 1;
    else
        delta_e = 10;
    
    PRECISION ep, em, pp, pm, p0;
    ep = (e0 + 0.1 * delta_e)/HBARC;
    em = (e0 - 0.1 * delta_e)/HBARC;
    
    PRECISION n = fabs(rhob);                  // p is even in rhob (charge conjugation)
    pp = primaryVariablesEOS(ep, n, EOState->Pressure);
    if(em>=0){
        pm = primaryVariablesEOS(em, n, EOState->Pressure);
        return (pp-pm)/(ep - em);
    }else{
        p0 = primaryVariablesEOS(e, n, EOState->Pressure);
        return (pp-p0)/(ep - e);
    }
}


/**************************************************************************************************************************************************/
// Equation of state from the Wuppertal-Budapest collaboration, functions X(e)
/**************************************************************************************************************************************************/

PRECISION equilibriumPressureWB(PRECISION e) {

    double e1 = (double)e;
    double e2 = e*e;
    double e3 = e2*e;
    double e4 = e3*e;
    double e5 = e4*e;
    double e6 = e5*e;
    double e7 = e6*e;
    double e8 = e7*e;
    double e9 = e8*e;
    double e10 = e9*e;
    double e11 = e10*e;
    double e12 = e11*e;
    
    double a0 = -0.25181736420168666;
    double a1 = 9737.845799644809;
    double a2 = 1.077580993288114e6;
    double a3 = 3.1729694865420084e6;
    double a4 = 1.6357487344679043e6;
    double a5 = 334334.4309240126;
    double a6 = 41913.439282708554;
    double a7 = 6340.448389300905;
    double a8 = 141.5073484468774;
    double a9 = 0.7158279081255019;
    double a10 = 0.0009417586777847889;
    double a11 = 3.1188455176941583e-7;
    double a12 = 1.9531729608963267e-11;
    PRECISION a = (PRECISION)fma(a12,e12,fma(a11,e11,fma(a10,e10,fma(a9,e9,fma(a8,e8,fma(a7,e7,fma(a6,e6,fma(a5,e5,fma(a4,e4,fma(a3,e3,fma(a2,e2,fma(a1,e1,a0))))))))))));
    
    double b0 = 45829.44617893836;
    double b1 = 4.0574329080826794e6;
    double b2 = 2.0931169138134286e7;
    double b3 = 1.3512402226067686e7;
    double b4 = 1.7851642641834426e6;
    double b5 = 278581.2989342773;
    double b6 = 26452.34905933697;
    double b7 = 499.04919730607065;
    double b8 = 2.3405487982094204;
    double b9 = 0.002962497695527404;
    double b10 = 9.601103399348206e-7;
    double b11 = 5.928138360995685e-11;
    double b12 = 3.2581066229887368e-18;
    PRECISION b = (PRECISION)fma(b12,e12,fma(b11,e11,fma(b10,e10,fma(b9,e9,fma(b8,e8,fma(b7,e7,fma(b6,e6,fma(b5,e5,fma(b4,e4,fma(b3,e3,fma(b2,e2,fma(b1,e1,b0))))))))))));
    
    return a/b;

}

PRECISION effectiveTemperatureWB(PRECISION e) {

    double e1 = (double) e;
    double e2 = e * e1;
    double e3 = e2 * e1;
    double e4 = e3 * e1;
    double e5 = e4 * e1;
    double e6 = e5 * e1;
    double e7 = e6 * e1;
    double e8 = e7 * e1;
    double e9 = e8 * e1;
    double e10 = e9 * e1;
    double e11 = e10 * e1;
    
    return (1.510073201405604e-29 + 8.014062800678687e-18 * e
            + 2.4954778310451065e-10 * e2 + 0.000063810382643387 * e3
            + 0.4873490574161924 * e4 + 207.48582344326206 * e5
            + 6686.07424325115 * e6 + 14109.766109389702 * e7
            + 1471.6180520527757 * e8 + 14.055788949565482 * e9
            + 0.015421252394182246 * e10 + 1.5780479034557783e-6 * e11)
    / (7.558667139355393e-28 + 1.3686372302041508e-16 * e
       + 2.998130743142826e-9 * e2 + 0.0005036835870305458 * e3
       + 2.316902328874072 * e4 + 578.0778724946719 * e5
       + 11179.193315394154 * e6 + 17965.67607192861 * e7
       + 1051.0730543534657 * e8 + 5.916312075925817 * e9
       + 0.003778342768228011 * e10 + 1.8472801679382593e-7 * e11);

}

PRECISION dpdeWB(PRECISION e) {

    double e1 = (double) e;
    double e2 = e * e1;
    double e3 = e2 * e1;
    double e4 = e3 * e1;
    double e5 = e4 * e1;
    double e6 = e5 * e1;
    double e7 = e6 * e1;
    double e8 = e7 * e1;
    double e9 = e8 * e1;
    double e10 = e9 * e1;
    double e11 = e10 * e1;
    double e12 = e11 * e1;
    double e13 = e12 * e1;
    
    return (5.191934309650155e-32 + 4.123605749683891e-23 * e
            + 3.1955868410879504e-16 * e2 + 1.4170364808063119e-10 * e3
            + 6.087136671592452e-6 * e4 + 0.02969737949090831 * e5
            + 15.382615282179595 * e6 + 460.6487249985994 * e7
            + 1612.4245252438795 * e8 + 275.0492627924299 * e9
            + 58.60283714484669 * e10 + 6.504847576502024 * e11
            + 0.03009027913262399 * e12 + 8.189430244031285e-6 * e13)
    / (1.4637868900982493e-30 + 6.716598285341542e-22 * e
       + 3.5477700458515908e-15 * e2 + 1.1225580509306008e-9 * e3
       + 0.00003551782901018317 * e4 + 0.13653226327408863 * e5
       + 60.85769171450653 * e6 + 1800.5461219450308 * e7
       + 15190.225535036281 * e8 + 590.2572000057821 * e9
       + 293.99144775704605 * e10 + 21.461303090563028 * e11
       + 0.09301685073435291 * e12 + 0.000024810902623582917 * e13);

}

//****************************************************************************\
//* Parameterization based on the Equation of state from the Wuppertal-Budapest collaboration
//* Tref 1.01355
//* h0 0.1396
//* h1 (-0.1800)
//* h2 0.0350
//* alpha 0.01
//* nf = 2+1+1
//* f0 5.59
//* f1 7.34
//* f2 (-5.60)
//* g1 1.42
//* g2 0.5
//****************************************************************************/
