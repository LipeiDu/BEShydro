//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

// Analytic and test initial conditions: Bjorken, Gubser, Sod shock tube, implosion,
// Rayleigh-Taylor, Gaussian profiles, (1+1)D longitudinal expansion, MUSIC comparison.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "../include/InitialConditions.h"
#include "../include/DynamicalVariables.h"
#include "../include/LatticeParameters.h"
#include "../include/InitialConditionParameters.h"
#include "../include/HydroParameters.h"
#include "../include/EquationOfState.h"
#include "../include/Physics.h"

#define HBARC 0.197326938

/**************************************************************************************************************************************************/
// Initial conditions for (1+1)D longitudinal expansion
/**************************************************************************************************************************************************/
void setLongitudinalExpansionInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams){
    
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    
    int ncx = lattice->numComputationalLatticePointsX;
    int ncy = lattice->numComputationalLatticePointsY;
    int ncz = lattice->numComputationalLatticePointsRapidity;
    
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;
    
    double dx = lattice->latticeSpacingX;
    double dy = lattice->latticeSpacingY;
    double dz = lattice->latticeSpacingRapidity;
    
    double t0 = hydro->initialProperTimePoint;
    
    double T0 = (PRECISION) 0.5/HBARC;
    double nmax = (PRECISION) 10.0;
    double R0 = 0.5;
    double eta1 = 1.0;
    double eta2 = -1.0;
    double omega = 100.0;
    double fac = (PRECISION) 16.0/M_PI/M_PI;
    
    for(int i = 2; i < nx+2; ++i) {
        for(int j = 2; j < ny+2; ++j) {
            for(int k = 2; k < nz+2; ++k) {
                int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                
                double eta = ((double)k - ((double) nz/2.0 + 1.0))*dz;

                rhob[s] = fac * pow(T0,3.0) + nmax * (exp(-2.0*omega*sqrt(1.0+(eta+eta1)*(eta+eta1)/R0/R0/omega) + 2.0*omega) + exp(-2.0*omega*sqrt(1.0+(eta-eta1)*(eta-eta1)/R0/R0/omega) + 2.0*omega));
                
                e[s] = (PRECISION) 3.0 * rhob[s] * T0;
                
                p[s] = (PRECISION) e[s]/3.0;
                
                
                PRECISION ux = 0;
                PRECISION uy = 0;
                PRECISION un = 0;
                
                u->ux[s] = 0;
                u->uy[s] = 0;
                u->un[s] = 0;
                u->ut[s] = sqrt(1+ux*ux+uy*uy+t0*t0*un*un);
                q->pitt[s] = 0;
                q->pitx[s] = 0;
                q->pity[s] = 0;
                q->pitn[s] = 0;
                q->pixx[s] = 0;
                q->pixy[s] = 0;
                q->pixn[s] = 0;
                q->piyy[s] = 0;
                q->piyn[s] = 0;
                q->pinn[s] = 0;
                q->nbt[s] = 0.0;
                q->nbx[s] = 0.0;
                q->nby[s] = 0.0;
                q->nbn[s] = 0.0;
            }
        }
    }
    
    
        
    
}

/**************************************************************************************************************************************************/
// Constant initial energy density distribution
/**************************************************************************************************************************************************/
void setConstantDensityInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams) {
    
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	
	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;
    double dx = lattice->latticeSpacingX;
    double dy = lattice->latticeSpacingY;
    double dz = lattice->latticeSpacingRapidity;
    
    double t0 = hydro->initialProperTimePoint;
    
    double e0 = initCond->initialEnergyDensity;
    double rhob0 = initCond->initialBaryonDensity;

    double eL[nz];
    double rhoLa[nz], rhoLb[nz];
    
    longitudinalEnergyDensityDistribution(eL, latticeParams, initCondParams);
    longitudinalBaryonDensityDistribution(rhoLa, rhoLb, latticeParams, initCondParams);

    double eT = 5.5;
    
	for(int i = 2; i < nx+2; ++i) {
		for(int j = 2; j < ny+2; ++j) {
			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                
                e[s] = (PRECISION) e0 / t0 * (eL[k-2] * eT + 1.e-5);
                rhob[s] = (PRECISION) 1 / t0 * (0.332452 * (rhoLa[k-2] + rhoLb[k-2]) * eT + 1.e-5);// normalization factor 0.33
                p[s] = equilibriumPressure(e[s], rhob[s]);

			}
		}
	}
}

/**************************************************************************************************************************************************/
// Bjorken expansion - Constant initial energy density distribution
/**************************************************************************************************************************************************/
void setBjorkenExpansionInitialCondition(void * latticeParams, void * initCondParams) {
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    double initialEnergyDensity = initCond->initialEnergyDensity;
    double initialBaryonDensity = initCond->initialBaryonDensity;
    
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;
    double dx = lattice->latticeSpacingX;
    double dy = lattice->latticeSpacingY;
    double dz = lattice->latticeSpacingRapidity;
    
    double ed = initialEnergyDensity;
    double rhobd = initialBaryonDensity;
    
    for(int i = 2; i < nx+2; ++i) {
        for(int j = 2; j < ny+2; ++j) {
            for(int k = 2; k < nz+2; ++k) {
                int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);

                e[s] = (PRECISION) ed + 1.e-3;
                rhob[s] = (PRECISION) rhobd + 1.e-5;
                p[s] = equilibriumPressureWB(e[s]);
            }
        }
    }
}

/**************************************************************************************************************************************************/
// Initial conditions for the Gubser ideal hydro test
//		- set energy density, pressure, fluid velocity u^\mu, and \pi^\mu\ny
/**************************************************************************************************************************************************/
void setIdealGubserInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double e0 = initCond->initialEnergyDensity;
    double t0 = hydro->initialProperTimePoint;

    double x,y,ed,u1,u2,rhod;

    FILE *file;
    char fname[255];

    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/tests/data/gubser/Gubser_InitialProfile_ideal.dat");
    file = fopen(fname, "r");
    
    if (file == NULL)
    {
        printf("Couldn't open Gubser_InitialProfile_ideal.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                int status = fscanf(file,"%lf\t%lf\t%lf\t%lf\t%lf\t%lf\n", &x,&y,&ed,&rhod,&u1,&u2);
                for(int k = 2; k < nz+2; ++k) {
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    
                    e[s] = (PRECISION) ed;
                    p[s] = e[s]/3;
                    u->ux[s] = u1;
                    u->uy[s] = u2;
                    u->un[s] = 0;
                    u->ut[s] = sqrt(1 + u1*u1 + u2*u2);
                    rhob[s] = (PRECISION) rhod/30*0.0701568;
                }
            }
        }
    }
}

/**************************************************************************************************************************************************/
// Initial conditions for the Gubser viscous hydro test
//		- set energy density, pressure, fluid velocity u^\mu, and \pi^\mu\ny
/**************************************************************************************************************************************************/
void setISGubserInitialCondition(void * latticeParams, const char *rootDirectory) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double x,y,ed,u1,u2,pitt,pitx,pity,pixx,pixy,piyy,pinn,rhod,nb;

	FILE *file;
	char fname[255];
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/tests/data/gubser/Gubser_InitialProfile_IS_Baryon.dat");
	file = fopen(fname, "r");
    
    if (file == NULL)
    {
        printf("Couldn't open Gubser_InitialProfile_IS_Baryon.dat!\n");
    }
    else
    {
        double pitn=0;
        double pixn=0;
        double piyn=0;
        
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                fscanf(file,"%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\n", &x,&y,&ed,&u1,&u2,&pixx,&piyy,&pixy,&pitt,&pitx,&pity,&pinn,&rhod,&nb);
                
                for(int k = 2; k < nz+2; ++k) {
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    
                    e[s] = (PRECISION) ed;
                    p[s] = e[s]/3;
                    u->ux[s] = u1;
                    u->uy[s] = u2;
                    u->un[s] = 0;
                    u->ut[s] = sqrt(1 + u1*u1 + u2*u2);
                    q->pitt[s] = (PRECISION) pitt;
                    q->pitx[s] = (PRECISION) pitx;
                    q->pity[s] = (PRECISION) pity;
                    q->pitn[s] = (PRECISION) pitn;
                    q->pixx[s] = (PRECISION) pixx;
                    q->pixy[s] = (PRECISION) pixy;
                    q->pixn[s] = (PRECISION) pixn;
                    q->piyy[s] = (PRECISION) piyy;
                    q->piyn[s] = (PRECISION) piyn;
                    q->pinn[s] = (PRECISION) pinn;
                    rhob[s] = (PRECISION) rhod;
                    q->nbt[s] = 0;
                    q->nbx[s] = 0;
                    q->nby[s] = 0;
                    q->nbn[s] = nb;
                }
            }
        }
    }
}

/**************************************************************************************************************************************************/
// Initial conditions to compare to MUSIC
//        - set energy density, pressure, fluid velocity u^\mu, and \pi^\mu\ny
/**************************************************************************************************************************************************/
void setMusicInitialCondition(void * latticeParams, const char *rootDirectory) {
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;
    
    double dx = lattice->latticeSpacingX;
    double dy = lattice->latticeSpacingY;
    double dz = lattice->latticeSpacingRapidity;
    
    double eta,ed,rhobd;
    
    FILE *file;
    char fname[255];
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/tests/validation/music/reference/musictest.dat");
    file = fopen(fname, "r");
    
        
    if (file == NULL)
        {
            printf("Couldn't open musictest.dat!\n");
        }
        else
        {
            for(int i = 2; i < nx+2; ++i) {
                for(int j = 2; j < ny+2; ++j) {
                    for(int k = 2; k < nz+2; ++k) {
                        int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                        
                        int status = fscanf(file,"%le\t%le\t%le\n",&eta,&ed,&rhobd);
                        
                        e[s] = (PRECISION) ed/HBARC;
                        rhob[s] = (PRECISION) rhobd;
                        p[s] = equilibriumPressure(e[s], rhob[s]);
                        
                        u->ux[s] = 0.;
                        u->uy[s] = 0.;
                        u->un[s] = 0.;
                        u->ut[s] = 1.0;
                        q->nbt[s] = 0.;
                        q->nbx[s] = 0.;
                        q->nby[s] = 0.;
                        q->nbn[s] = 0.;
                    }
                }
            }
        }
}

/**************************************************************************************************************************************************/
// Initial conditions for the relativistic Sod shock-tube test
//		- set energy density, pressure, fluid velocity u^\mu
/**************************************************************************************************************************************************/
void setSodShockTubeInitialCondition(void * latticeParams, void * initCondParams) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double e0 = initCond->initialEnergyDensity;

	for(int i = 2; i < nx+2; ++i) {
		double x = (i-2 - (nx-1)/2.)*dx;
		for(int j = 2; j < ny+2; ++j) {
			double y = (j-2 - (ny-1)/2.)*dy;

			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
				if (!physics.baryon) {
				if (physics.eos == EOS_CONFORMAL) {
				if(x > 0) 	e[s] = (PRECISION) (0.00778147);
				else 			e[s] = (PRECISION) (0.124503);

				p[s] = e[s]/3;
				u->ux[s] = 0;
				u->uy[s] = 0;
				u->un[s] = 0;
				u->ut[s] = 1;
				}
				} else {
                if(x > 0)
                {
                    p[s] = (PRECISION) (0.0625);
                    rhob[s] = (PRECISION) (0.125);
                }
                else
                {
                    p[s] = (PRECISION) (1.0);
                    rhob[s] = (PRECISION) (1.0);
                }
                
                e[s] = 3.0*p[s];
                u->ux[s] = 0;
                u->uy[s] = 0;
                u->un[s] = 0;
                u->ut[s] = 1;

				}
			}
		}
	}
}

/**************************************************************************************************************************************************/
// Initial conditions for the relativistic Sod shock-tube test
//		- set energy density, pressure, fluid velocity u^\mu
/**************************************************************************************************************************************************/
void set2dSodShockTubeInitialCondition(void * latticeParams, void * initCondParams) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double e0 = initCond->initialEnergyDensity;

	for(int i = 2; i < nx+2; ++i) {
		double x = (i-2 - (nx-1)/2.)*dx;
		for(int j = 2; j < ny+2; ++j) {
			double y = (j-2 - (ny-1)/2.)*dy;

			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                
				if(y > x) 	e[s] = (PRECISION) (0.00778147);
				else 			e[s] = (PRECISION) (0.124503);
                
				p[s] = e[s]/3;
				u->ux[s] = 0;
				u->uy[s] = 0;
				u->un[s] = 0;
				u->ut[s] = 1;
			}
		}
	}
}

/**************************************************************************************************************************************************/
// Initial conditions for the implosion in a box test
//		- set energy density, pressure, fluid velocity u^\mu
/**************************************************************************************************************************************************/
void setImplosionBoxInitialCondition(void * latticeParams, void * initCondParams) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double e0 = initCond->initialEnergyDensity;
    double initialBaryonDensity = initCond->initialBaryonDensity;

	for(int i = 2; i < nx+2; ++i) {
		double x = (i-2 - (nx-1)/2.)*dx;
		for(int j = 2; j < ny+2; ++j) {
			double y = (j-2 - (ny-1)/2.)*dy;

			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);

				e[s] = (PRECISION) (0.00778147);
				if (sqrt(x*x+y*y)<=2.5) e[s] = (PRECISION) (5.24503);

				p[s] = e[s]/3;
				u->ux[s] = 0;
				u->uy[s] = 0;
				u->un[s] = 0;
				u->ut[s] = 1;

                rhob[s] = (PRECISION) initialBaryonDensity;
			}
		}
	}
}

/**************************************************************************************************************************************************/
// Initial conditions for the implosion in a box test
//		- set energy density, pressure, fluid velocity u^\mu
/**************************************************************************************************************************************************/
void setRayleighTaylorInstibilityInitialCondition(void * latticeParams, void * initCondParams) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double Lx = ( (nx-1)/2.)*dx;
	double Ly = ( (ny-1)/2.)*dy;

	for(int i = 2; i < nx+2; ++i) {
		double x = (i-2 - (nx-1)/2.)*dx;
		for(int j = 2; j < ny+2; ++j) {
			double y = (j-2 - (ny-1)/2.)*dy;

			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);

				double gasGamma = 1.4;
				double gravity = 0.1;

				double rhoTop = 2.0;
				double rhoBot = 1.0;
				double pr0 = 0.01;
				double pert = 0.01;

				double yloc = 0.5 + pert*cos(M_PI*x);
				double pr;
                
				if(y > yloc)
                    pr = rhoTop*gravity*(1-y);
				else
                    pr = rhoTop*gravity*(1-yloc) + rhoBot*gravity*(yloc-y);
                
				e[s] = pr;
				p[s] = e[s]/3;
                
				u->ux[s] = 0;
				u->uy[s] = 0;
				u->un[s] = 0;
				u->ut[s] = 1;
			}
		}
	}
}

/**************************************************************************************************************************************************/
// Initial conditions for the implosion in a box test
//		- set energy density, pressure, fluid velocity u^\mu
/**************************************************************************************************************************************************/
void setGaussianPulseInitialCondition(void * latticeParams, void * initCondParams) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double Lx = ( (nx-1)/2.)*dx;
	double Ly = ( (ny-1)/2.)*dy;

	for(int i = 2; i < nx+2; ++i) {
		double x = (i-2 - (nx-1)/2.)*dx;
		for(int j = 2; j < ny+2; ++j) {
			double y = (j-2 - (ny-1)/2.)*dy;

			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);

				double xc = 0.5;
				double yc = 0.5;
			    double beta = 50.0;
			    double pr = 1.0 + 1e-1*exp(-beta*((x-xc)*(x-xc)+(y-yc)*(y-yc)));

				e[s] = (PRECISION) (pr/(1.4-1.));

				p[s] = e[s]/3;
				u->ux[s] = 0;
				u->uy[s] = (1+cos(2*M_PI*x/Lx))*(1+cos(2*M_PI*y/Ly));
				u->un[s] = 0;
				u->ut[s] = sqrt(1+u->uy[s]*u->uy[s]);
			}
		}
	}
}

/**************************************************************************************************************************************************/
// Gaussian initial conditon
/**************************************************************************************************************************************************/
void GaussianProfile(void * latticeParams, void * initCondParams) {
    
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;
    
    double dx = lattice->latticeSpacingX;
    double dy = lattice->latticeSpacingY;
    double dz = lattice->latticeSpacingRapidity;
    
    double e0 = initCond->initialEnergyDensity;
    
    
    double T0 = (PRECISION) 0.5/HBARC;
    double R0 = 3.0;
    double omega = 100.0;
    double fac = (PRECISION) 16.0/M_PI/M_PI;
    
    for(int i = 2; i < nx+2; ++i) {
        for(int j = 2; j < ny+2; ++j) {
            for(int k = 2; k < nz+2; ++k) {
                int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                double x = (i - ((double)nx+2.)/2.)*dx;
                double y = (j - ((double)ny+2.)/2.)*dy;
                
                
                rhob[s] = fac * pow(T0,3.0) * exp(-2.0*omega*sqrt(1.0+(x*x+y*y)/R0/R0/omega) + 2.0*omega);
                PRECISION Ti = pow(rhob[s]/fac,0.33333333);
                
                e[s] = (PRECISION) 3.0 * rhob[s] * Ti;
                
                p[s] = (PRECISION) e[s]/3.0;
                
                PRECISION ux = 0.;
                PRECISION uy = 0.;
                PRECISION un = 0.;
                
                u->ux[s] = 0.;
                u->uy[s] = 0.;
                u->un[s] = 0.;
                u->ut[s] = 1.0;
                q->nbt[s] = 0.0;
                q->nbx[s] = 0.0;
                q->nby[s] = 0.0;
                q->nbn[s] = 0.0;
            }
        }
    }
}
