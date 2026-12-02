//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef DYNAMICALVARIABLES_H_
#define DYNAMICALVARIABLES_H_

/**************************************************************************************************************************************************/
// components: energy-momentun tensor, shear stress, bulk pressure, net baryon current, baryon diffusion current
/**************************************************************************************************************************************************/

/*********************************************************/
// Layout of the evolved variables. Every component always has a slot; which ones are
// actually evolved is chosen at run time (see Physics.h / hydro.properties). Components
// that are switched off stay identically zero.
//
//   0- 3  T^{tau mu}
//   4-13  pi^{mu nu}  (tt, tx, ty, tn, xx, xy, xn, yy, yn, nn)
//   14    Pi
//   15    N^tau
//   16-19 n^mu

#define NUMBER_CONSERVATION_LAWS 4
#define NUMBER_PROPAGATED_PIMUNU_COMPONENTS 10
#define NUMBER_PI_COMPONENTS 1
#define NUMBER_BARYON_COMPONENTS 1
#define NUMBER_PROPAGATED_VMU_COMPONENTS 4

#define NUMBER_CONSERVED_VARIABLES_NO_BULK (NUMBER_CONSERVATION_LAWS+NUMBER_PROPAGATED_PIMUNU_COMPONENTS)// index of Pi
#define NUMBER_CONSERVED_VARIABLES (NUMBER_CONSERVED_VARIABLES_NO_BULK+NUMBER_PI_COMPONENTS)// index of N^tau
#define ALL_NUMBER_CONSERVED_VARIABLES (NUMBER_CONSERVED_VARIABLES+NUMBER_BARYON_COMPONENTS+NUMBER_PROPAGATED_VMU_COMPONENTS)
#define NUMBER_ALL_EVOLVING_VARIABLES ALL_NUMBER_CONSERVED_VARIABLES

/*********************************************************/
//Precision control//

#define PRECISION double


/**************************************************************************************************************************************************/
// conserved variables: energy momentum tensor, shear and bulk pressures, net baryon current, baryon diffusion current
/**************************************************************************************************************************************************/

typedef struct
{
	PRECISION *ttt;
	PRECISION *ttx;
	PRECISION *tty;
	PRECISION *ttn;
	PRECISION *pitt;
	PRECISION *pitx;
	PRECISION *pity;
	PRECISION *pitn;
	PRECISION *pixx;
	PRECISION *pixy;
	PRECISION *pixn;
	PRECISION *piyy;
	PRECISION *piyn;
	PRECISION *pinn;
	PRECISION *Pi;
    PRECISION *Nbt;
    PRECISION *nbt;
    PRECISION *nbx;
    PRECISION *nby;
    PRECISION *nbn;
} CONSERVED_VARIABLES;


/**************************************************************************************************************************************************/
// flow velocity, Equation of State table, dynamical source terms
/**************************************************************************************************************************************************/

// flow velocity
typedef struct
{
	PRECISION *ut;
	PRECISION *ux;
	PRECISION *uy;
	PRECISION *un;
} FLUID_VELOCITY;

// equation of state
typedef struct
{
    PRECISION *Pressure;
    PRECISION *Temperature;
    PRECISION *alphab;
    PRECISION *alphaQ;   // mu_Q/T (NEOS-BQS)
} EQUATION_OF_STATE;

// baryon diffusion coefficients
typedef struct
{
    PRECISION *DB;
    PRECISION *sigmaB;
} BARYON_DIFFUSION_COEFF;

// dynamical sources
typedef struct
{
    PRECISION *sourcet;
    PRECISION *sourcex;
    PRECISION *sourcey;
    PRECISION *sourcen;
    PRECISION *sourceb;
} DYNAMICAL_SOURCES;


/**************************************************************************************************************************************************/
// instances
/**************************************************************************************************************************************************/

extern CONSERVED_VARIABLES *q,*Q,*qS;
extern FLUID_VELOCITY *u,*up,*uS;

extern PRECISION *e, *p, *seq;
extern PRECISION *rhob, *rhobp, *rhobS;
extern PRECISION *alphaB, *alphaBp, *alphaBS;
extern PRECISION *T, *Tp, *TS;

extern DYNAMICAL_SOURCES *Source;

extern EQUATION_OF_STATE *EOState;

extern BARYON_DIFFUSION_COEFF *BaryDiffCoeff;

/**************************************************************************************************************************************************/
// initialization and update energy momentum tensor, net baryon current
/**************************************************************************************************************************************************/

void setConservedVariables(double t, void * latticeParams);
void zeroDisabledCurrents(int len);
void setCurrentConservedVariables();

/**************************************************************************************************************************************************/
// update values for the "previous step
/**************************************************************************************************************************************************/

void swapFluidVelocity(FLUID_VELOCITY **arr1, FLUID_VELOCITY **arr2) ;
void swapPrimaryVariables(PRECISION **arr1, PRECISION **arr2);

/**************************************************************************************************************************************************/
// Ghost cells
/**************************************************************************************************************************************************/

void setGhostCells(CONSERVED_VARIABLES * const __restrict__ q, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, FLUID_VELOCITY * const __restrict__ u, void * latticeParams, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ T, PRECISION * const __restrict__ seq);

void setGhostCellsKernelI(CONSERVED_VARIABLES * const __restrict__ q, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, FLUID_VELOCITY * const __restrict__ u, void * latticeParams, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ T, PRECISION * const __restrict__ seq);

void setGhostCellsKernelJ(CONSERVED_VARIABLES * const __restrict__ q, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, FLUID_VELOCITY * const __restrict__ u, void * latticeParams, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ T, PRECISION * const __restrict__ seq);

void setGhostCellsKernelK(CONSERVED_VARIABLES * const __restrict__ q, PRECISION * const __restrict__ e, PRECISION * const __restrict__ p, FLUID_VELOCITY * const __restrict__ u, void * latticeParams, PRECISION * const __restrict__ rhob, PRECISION * const __restrict__ alphaB, PRECISION * const __restrict__ T, PRECISION * const __restrict__ seq);

/**************************************************************************************************************************************************/
// column index and memory
/**************************************************************************************************************************************************/

int columnMajorLinearIndex(int i, int j, int k, int nx, int ny);

void allocateHostMemory(int len);

void freeHostMemory();

#endif /* DYNAMICALVARIABLES_H_ */
