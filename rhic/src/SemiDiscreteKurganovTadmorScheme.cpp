//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

// Semi-discrete Kurganov-Tadmor scheme: flux limiter, half-site extrapolation, flux
// functions, spectral radii, local propagation speeds and the numerical flux.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "../include/SemiDiscreteKurganovTadmorScheme.h"
#include "../include/PrimaryVariables.h"
#include "../include/Physics.h"

/**************************************************************************************************************************************************/
// Generalized minmod flux limiter
/**************************************************************************************************************************************************/

#define maxi(a, b) ((a) > (b) ? (a) : (b))
#define mini(a, b) ((a) < (b) ? (a) : (b))

inline int sign(PRECISION x) {
	if (x<0) return -1;
	else return 1;
}
 
inline PRECISION minmod(PRECISION x, PRECISION y) {
	return (sign(x)+sign(y))*fmin(fabs(x),fabs(y))/2;
}

PRECISION minmod3(PRECISION x, PRECISION y, PRECISION z) {
   return minmod(x,minmod(y,z));
}
 
PRECISION approximateDerivative(PRECISION x, PRECISION y, PRECISION z) {
    
    //Generalized minmod limiter
    const PRECISION theta = physics.fluxLimiterTheta;
    PRECISION l = theta * (y - x);
    PRECISION c = (z - x) / 2;
    PRECISION r = theta * (z - y);
    return minmod3(l, c, r);
}

/**************************************************************************************************************************************************/
// Extrapolation of q to the half sites x_{j +- 1/2}
/**************************************************************************************************************************************************/

PRECISION rightHalfCellExtrapolationForward(PRECISION qmm, PRECISION qm, PRECISION q, PRECISION qp, PRECISION qpp) {
	return qp - approximateDerivative(q, qp, qpp)/2;
}

PRECISION rightHalfCellExtrapolationBackwards(PRECISION qmm, PRECISION qm, PRECISION q, PRECISION qp, PRECISION qpp) {
	return q - approximateDerivative(qm, q, qp)/2;
}

PRECISION leftHalfCellExtrapolationForward(PRECISION qmm, PRECISION qm, PRECISION q, PRECISION qp, PRECISION qpp) {
	return q + approximateDerivative(qm, q, qp)/2;
}

PRECISION leftHalfCellExtrapolationBackwards(PRECISION qmm, PRECISION qm, PRECISION q, PRECISION qp, PRECISION qpp) {
	return qm + approximateDerivative(qmm, qm, q)/2;
}

/**************************************************************************************************************************************************/
// Flux functions F = v^i q
/**************************************************************************************************************************************************/

PRECISION Fx(PRECISION q, PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un) {
	return ux * q / ut;
}

PRECISION Fy(PRECISION q, PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un) {
	return uy * q / ut;
}

PRECISION Fz(PRECISION q, PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un) {
	return un * q / ut;
}

/**************************************************************************************************************************************************/
// Spectral radii of the flux Jacobians
/**************************************************************************************************************************************************/

PRECISION spectralRadiusX(PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un) {
	return fabs(ux/ut);
}

PRECISION spectralRadiusY(PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un) {
	return fabs(uy/ut);
}

PRECISION spectralRadiusZ(PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un) {
	return fabs(un/ut);
}

/**************************************************************************************************************************************************/
// Maximal local propagation speed at the cell boundaries
/**************************************************************************************************************************************************/

// maximal local speed at the cell boundaries x_{j\pm 1/2}
PRECISION localPropagationSpeed(PRECISION utr, PRECISION uxr, PRECISION uyr, PRECISION unr, PRECISION utl, PRECISION uxl, PRECISION uyl, PRECISION unl, PRECISION (*spectralRadius)(PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un))
{
	PRECISION rhoLeftMovingWave = spectralRadius(utl,uxl,uyl,unl);
	PRECISION rhoRightMovingWave = spectralRadius(utr,uxr,uyr,unr);
	PRECISION a = fmax(rhoLeftMovingWave, rhoRightMovingWave);
	return a;
}

/**************************************************************************************************************************************************/
// Kurganov-Tadmor numerical flux
/**************************************************************************************************************************************************/

 
void flux(const PRECISION * const __restrict__ data, PRECISION * const __restrict__ result,
		PRECISION (* const rightHalfCellExtrapolation)(PRECISION qmm, PRECISION qm, PRECISION q, PRECISION qp, PRECISION qpp),
		PRECISION (* const leftHalfCellExtrapolation)(PRECISION qmm, PRECISION qm, PRECISION q, PRECISION qp, PRECISION qpp),
		PRECISION (* const spectralRadius)(PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un),
		PRECISION (* const fluxFunction)(PRECISION q, PRECISION ut, PRECISION ux, PRECISION uy, PRECISION un),
		PRECISION t, PRECISION ePrev, PRECISION rhobPrev, PRECISION utPrev
) {
	// left and right cells
	PRECISION qR[NUMBER_ALL_EVOLVING_VARIABLES], qL[NUMBER_ALL_EVOLVING_VARIABLES];

	// left and right extrapolated values of the conserved variables
	int ptr = 0;
	PRECISION qmm, qm, q, qp, qpp;
    

	for (unsigned int n = 0; n < NUMBER_ALL_EVOLVING_VARIABLES; ++n) {
		qmm = *(data+ptr);
		qm 	= *(data+ptr+1);
		q 	= *(data+ptr+2);
		qp 	= *(data+ptr+3);
		qpp = *(data+ptr+4);
		ptr+=5;
		qR[n]	= rightHalfCellExtrapolation(qmm, qm, q, qp, qpp);
		qL[n]	= leftHalfCellExtrapolation(qmm, qm, q, qp, qpp);
	}

	// left and right extrapolated values of the primary variables
	PRECISION eR,pR,utR,uxR,uyR,unR,rhobR,TR,alphaBR,sR;
	getInferredVariables(t,qR,ePrev,&eR,&pR,utPrev,&utR,&uxR,&uyR,&unR,rhobPrev,&rhobR,&TR,&alphaBR,&sR);
	PRECISION eL,pL,utL,uxL,uyL,unL,rhobL,TL,alphaBL,sL;
	getInferredVariables(t,qL,ePrev,&eL,&pL,utPrev,&utL,&uxL,&uyL,&unL,rhobPrev,&rhobL,&TL,&alphaBL,&sL);

	PRECISION a,qR_n,qL_n,FqR,FqL,res;
	a = localPropagationSpeed(utR,uxR,uyR,unR,utL,uxL,uyL,unL,spectralRadius);
    
	for (unsigned int n = 0; n < NUMBER_ALL_EVOLVING_VARIABLES; ++n) {
		qR_n = qR[n];
		qL_n = qL[n];
		FqR = fluxFunction(qR_n, utR, uxR, uyR, unR);
		FqL = fluxFunction(qL_n, utL, uxL, uyL, unL);
		res = FqR + FqL - a * (qR_n - qL_n);
		res /= 2;
		result[n] = res; 
	}
}
