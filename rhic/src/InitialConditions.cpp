//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <math.h> // for math functions
#include <stdio.h> // for printf
#include <stdlib.h> //TEMP

#include <iostream>
#include <fstream>
#include <iomanip>
#include <gsl/gsl_math.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_sort_vector.h>

#include "../include/InitialConditions.h"
#include "../include/DynamicalVariables.h"
#include "../include/LatticeParameters.h"
#include "../include/InitialConditionParameters.h"
#include "../include/GlauberModel.h"
#include "../include/MonteCarloGlauberModel.h"
#include "../include/HydroParameters.h"
#include "../include/EquationOfState.h"
#include "../include/Physics.h"
#include "../include/TransportCoefficients.h"

#include "../include/SourceTerms.h"

#define THETA_FUNCTION(X) ((double)X < (double)0 ? (double)0 : (double)1)

using namespace std;

/**************************************************************************************************************************************************/
// Read in all initial profiles from a single file
/**************************************************************************************************************************************************/

//this reads all hydro variables from a single file; this way we do not need to fetch the coordinates many times
//note that the file must contain values for all dissipative currents, even if they are zero !!!
void setInitialTmunuFromFile(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory) {
    
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;
    
    float x, y, z, e_in, p_in, ut_in, ux_in, uy_in, un_in;
    float pitt_in, pitx_in, pity_in, pitn_in, pixx_in, pixy_in, pixn_in, piyy_in, piyn_in, pinn_in;
    float Pi_in;

    FILE *fileIn;
    char fname[255];
    
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/Tmunu.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open Tmunu.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f\n", &x, &y, &z, &e_in, &p_in, &ut_in, &ux_in, &uy_in, &un_in, &pitt_in, &pitx_in, &pity_in, &pitn_in, &pixx_in, &pixy_in, &pixn_in, &piyy_in, &piyn_in, &pinn_in, &Pi_in);
                    
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    
                    e[s] =  (PRECISION) e_in;
                    p[s] = p_in;
                    
                    u->ut[s] = ut_in;
                    u->ux[s] = ux_in;
                    u->uy[s] = uy_in;
                    u->un[s] = un_in;

                    q->pitt[s] = pitt_in;
                    q->pitx[s] = pitx_in;
                    q->pity[s] = pity_in;
                    q->pitn[s] = pitn_in;
                    q->pixx[s] = pixx_in;
                    q->pixy[s] = pixy_in;
                    q->pixn[s] = pixn_in;
                    q->piyy[s] = piyy_in;
                    q->piyn[s] = piyn_in;
                    q->pinn[s] = pinn_in;
                    q->Pi[s] = Pi_in;
                }
            }
        }
    }
    fclose(fileIn);
}


/**************************************************************************************************************************************************/
// Read in all initial profiles from seperate files
/**************************************************************************************************************************************************/

//this function reads a separate file for every hydrodynamic variable
void setInitialTmunuFromFiles(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory) {
    
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;
    
    float x, y, z, value;
    FILE *fileIn;
    char fname[255];
    
    //energy density
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/e.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open e.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    e[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pressure
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/p.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open p.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    p[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //ut
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/ut.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open ut.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    u->ut[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //ux
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/ux.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open ux.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    u->ux[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //uy
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/uy.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open uy.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    u->uy[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //un
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/un.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open un.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    u->un[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pitt
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pitt.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pitt.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pitt[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pitx
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pitx.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pitx.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pitx[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pity
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pity.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pity.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pity[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pitn
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pitn.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pitn.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pitn[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pixx
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pixx.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pixx.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pixx[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pixy
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pixy.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pixy.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pixy[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pixn
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pixn.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pixn.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pixn[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //piyy
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/piyy.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open piyy.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->piyy[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //piyn
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/piyn.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open piyn.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->piyn[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    
    //pinn
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/pinn.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open pinn.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->pinn[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
    //bulk
    snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/bulk.dat");
    fileIn = fopen(fname, "r");
    if (fileIn == NULL)
    {
        printf("Couldn't open bulk.dat!\n");
    }
    else
    {
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    fscanf(fileIn, "%f %f %f %f\n", &x, &y, &z, &value);
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    q->Pi[s] =  (PRECISION) value;
                }
            }
        }
    }
    fclose(fileIn);
}

/**************************************************************************************************************************************************/
// Set initial flow profile
//	- u^\mu = (1, 0, 0, 0)
// 	- No transverse flow (ux = uy = 0)
//	- Longitudinal scaling flow (u_z = z/t, i.e. un = 0)
/**************************************************************************************************************************************************/
void setFluidVelocityInitialCondition(void * latticeParams, void * hydroParams) {
    
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    
	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double t0 = hydro->initialProperTimePoint;

	for(int i = 2; i < nx+2; ++i) {
		for(int j = 2; j < ny+2; ++j) {
			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
				PRECISION ux = 0;
				PRECISION uy = 0;
				PRECISION un = 0;
				u->ux[s] = 0;
				u->uy[s] = 0;
				u->un[s] = 0;
				u->ut[s] = sqrt(1+ux*ux+uy*uy+t0*t0*un*un);
			}
		}
	}
}

/**************************************************************************************************************************************************/
// Set initial baryon diffusion current to be 0
/**************************************************************************************************************************************************/
void setNbmuInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams) {
    
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;

    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    double nbn0 = initCond->initialBaryonDiffusionEta;

    printf("Initialize \\nb^\\mu: n^tau = n^x = n^y = 0, n^eta = %g.\n", nbn0);
    for(int i = 2; i < nx+2; ++i) {
        for(int j = 2; j < ny+2; ++j) {
            for(int k = 2; k < nz+2; ++k) {
                int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                q->nbt[s] = 0.0;
                q->nbx[s] = 0.0;
                q->nby[s] = 0.0;
                q->nbn[s] = nbn0;
            }
        }
    }
}

/**************************************************************************************************************************************************/
// Set initial shear-stress tensor \pi^\mu\nu
//	- Navier-Stokes value, i.e. \pi^\mu\nu = 2 * (\epsilon + P) / T * \eta/S * \sigma^\mu\nu
// 	- No initial pressure anisotropies (\pi^\mu\nu = 0)
/**************************************************************************************************************************************************/
void setPimunuNavierStokesInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams) {
    
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
	struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    
	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	PRECISION dx = (PRECISION)(lattice->latticeSpacingX);
	PRECISION dz = (PRECISION)(lattice->latticeSpacingRapidity);

	PRECISION etabar = (PRECISION)(hydro->shearViscosityToEntropyDensity);
	PRECISION t = hydro->initialProperTimePoint;

	PRECISION e0 = initCond->initialEnergyDensity;

	for(int i = 2; i < nx+2; ++i) {
		for(int j = 2; j < ny+2; ++j) {
			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
				PRECISION T = effectiveTemperatureWB(e[s]);
				if (T == 0) T = 1.e-3;
				PRECISION pinn = -4.0/(3*t*t*t)*etabar*(e[s]+p[s])/T;
				q->pitt[s] = 0;
				q->pitx[s] = 0;
				q->pity[s] = 0;
				q->pitn[s] = 0;
				q->pixx[s] = -t*t*pinn/2;
				q->pixy[s] = 0;
				q->pixn[s] = 0;
				q->piyy[s] = -t*t*pinn/2;
				q->piyn[s] = 0;
				q->pinn[s] = pinn;
			}
		}
	}
}

void setPiNavierStokesInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams) {
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    int nx = lattice->numLatticePointsX;
    int ny = lattice->numLatticePointsY;
    int nz = lattice->numLatticePointsRapidity;
    
    PRECISION dx = (PRECISION)(lattice->latticeSpacingX);
    PRECISION dz = (PRECISION)(lattice->latticeSpacingRapidity);
    
    PRECISION etabar = (PRECISION)(hydro->shearViscosityToEntropyDensity);
    PRECISION t = hydro->initialProperTimePoint;
    
    PRECISION e0 = initCond->initialEnergyDensity;
    
    for(int i = 2; i < nx+2; ++i) {
        for(int j = 2; j < ny+2; ++j) {
            for(int k = 2; k < nz+2; ++k) {
                int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                PRECISION T = effectiveTemperatureWB(e[s]);
                if (T == 0) T = 1.e-3;

#define A_1 -13.77
#define A_2 27.55
#define A_3 13.45
                    
#define LAMBDA_1 0.9
#define LAMBDA_2 0.25
#define LAMBDA_3 0.9
#define LAMBDA_4 0.22
                    
#define SIGMA_1 0.025
#define SIGMA_2 0.13
#define SIGMA_3 0.0025
#define SIGMA_4 0.022
                    PRECISION x = T/1.01355;
                    PRECISION zetabar = A_1*x*x + A_2*x - A_3;
                    if(x > 1.05)
                        zetabar = LAMBDA_1*exp(-(x-1)/SIGMA_1) + LAMBDA_2*exp(-(x-1)/SIGMA_2)+0.001;
                    else if(x < 0.995)
                        zetabar = LAMBDA_3*exp((x-1)/SIGMA_3)+ LAMBDA_4*exp((x-1)/SIGMA_4)+0.03;
                    q->Pi[s] = -zetabar*(e[s]+p[s])/T/t;
            }
        }
    }
}

/**************************************************************************************************************************************************/
// set initial shear stress tensor and bulk pressure to be 0
/**************************************************************************************************************************************************/
void setPimunuInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams) {
	struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
	int initializePimunuNavierStokes = hydro->initializePimunuNavierStokes;
    int initializePiNavierStokes = hydro->initializePiNavierStokes;

	if (initializePimunuNavierStokes==1) {
		printf("Initialize \\pi^\\mu\\nu to its asymptotic Navier-Stokes value.\n");
		setPimunuNavierStokesInitialCondition(latticeParams, initCondParams, hydroParams);
	}
	else {
		printf("Initialize \\pi^\\mu\\nu to zero.\n");
		struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
		int nx = lattice->numLatticePointsX;
		int ny = lattice->numLatticePointsY;
		int nz = lattice->numLatticePointsRapidity;
		for(int i = 2; i < nx+2; ++i) {
			for(int j = 2; j < ny+2; ++j) {
				for(int k = 2; k < nz+2; ++k) {
					int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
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
				}
			}
		}
	}
    
    if (initializePiNavierStokes==1) {
        printf("Initialize \\Pi to its asymptotic Navier-Stokes value.\n");
        setPiNavierStokesInitialCondition(latticeParams, initCondParams, hydroParams);
        return;
    }
    else {
        printf("Initialize \\Pi to zero.\n");
        struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
        int nx = lattice->numLatticePointsX;
        int ny = lattice->numLatticePointsY;
        int nz = lattice->numLatticePointsRapidity;
        for(int i = 2; i < nx+2; ++i) {
            for(int j = 2; j < ny+2; ++j) {
                for(int k = 2; k < nz+2; ++k) {
                    int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                    
                    q->Pi[s] = 0;
                }
            }
        }
        return;
    }
}

/**************************************************************************************************************************************************/
// Longitudinal initial energy density distribution
/**************************************************************************************************************************************************/
void longitudinalEnergyDensityDistribution(double * const __restrict__ eL, void * latticeParams, void * initCondParams) {
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    
    int nz = lattice->numLatticePointsRapidity;
    double dz = lattice->latticeSpacingRapidity;
    
    double etaFlat = initCond->rapidityMean;
    double etaVariance = initCond->rapidityVariance;
    
    for(int k = 0; k < nz; ++k) {
        double eta = (k - (nz-1)/2)*dz;
        double etaScaled = fabs(eta) - etaFlat;
        double arg = -etaScaled * etaScaled / (etaVariance * etaVariance) / 2 * THETA_FUNCTION(etaScaled);
        eL[k] = 2 * exp(arg);
    }
}

/**************************************************************************************************************************************************/
// Longitudinal initial baryon density distribution
/**************************************************************************************************************************************************/
void longitudinalBaryonDensityDistribution(double * const __restrict__ rhoLa, double * const __restrict__ rhoLb, void * latticeParams, void * initCondParams) {
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    
    int nz = lattice->numLatticePointsRapidity;
    double dz = lattice->latticeSpacingRapidity;
    
    double etaVariance1 = initCond->bRapidityVariance1;
    double etaVariance2 = initCond->bRapidityVariance2;
    double etaMean = initCond->bRapidityMean;

    for(int k = 0; k < nz; ++k) {
        double eta = (k - (nz-1)/2)*dz;
        rhoLa[k] = (exp(-(eta-etaMean)*(eta-etaMean)/(2*etaVariance1*etaVariance1))*THETA_FUNCTION(eta-etaMean+1.e-2) + exp(-(eta-etaMean)*(eta-etaMean)/(2*etaVariance2*etaVariance2))*THETA_FUNCTION(etaMean-eta-1.e-2));
        rhoLb[k] = (exp(-(-eta-etaMean)*(-eta-etaMean)/(2*etaVariance1*etaVariance1))*THETA_FUNCTION(-eta-etaMean+1.e-2) + exp(-(-eta-etaMean)*(-eta-etaMean)/(2*etaVariance2*etaVariance2))*THETA_FUNCTION(etaMean+eta-1.e-2));
    }
}

/**************************************************************************************************************************************************/
// Initial conditions for hydro with dynamical sources
/**************************************************************************************************************************************************/
void setDynamicalSourceInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams, const char * rootDirectory){
    
    struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
    struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
    struct HydroParameters * hydro = (struct HydroParameters *) hydroParams;
    
    int sourceType = initCond->sourceType;
    
    double initialEnergyDensity = initCond->initialEnergyDensity;
    double initialBaryonDensity = initCond->initialBaryonDensity;
    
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
    
    switch(sourceType){
            
        case 0: {
            
            printf("initialized to be vaccum \n");
            
            double ed = initialEnergyDensity;
            double rhobd = initialBaryonDensity;
            double pd = equilibriumPressure(ed, rhobd);
            
            printf("Initialize \\pi^\\mu\\nu to zero.\n");
            printf("Initialize \\nb^\\mu to zero.\n");

            for(int i = 2; i < nx+2; ++i) {
                for(int j = 2; j < ny+2; ++j) {
                    for(int k = 2; k < nz+2; ++k) {
                        int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                        
                        e[s] = (PRECISION) 1.e-3;
                        rhob[s] = 1.e-5;
                        p[s] = 1.e-3;
                        
                        PRECISION ux = 0;
                        PRECISION uy = 0;
                        PRECISION un = 0;
                        
                        u->ux[s] = 0;
                        u->uy[s] = 0;
                        u->un[s] = 0;
                        u->ut[s] = 0;//sqrt(1+ux*ux+uy*uy+t0*t0*un*un);
                        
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
                        q->Pi[s] = 0;
                        q->nbt[s] = 0;
                        q->nbx[s] = 0;
                        q->nby[s] = 0;
                        q->nbn[s] = 0;
                    }
                }
            }
            
            return;
        }
            
        case 1: {
            printf("initialized with results in Landau frame \n");
            
            float x, y, z, e_in, p_in, ut_in, ux_in, uy_in, un_in;
            float pitt_in, pitx_in, pity_in, pitn_in, pixx_in, pixy_in, pixn_in, piyy_in, piyn_in, pinn_in;
            float Pi_in;
            
            FILE *fileIn;
            char fname[255];
            
            snprintf(fname, sizeof(fname), "%s/%s", rootDirectory, "/input/dynamical-source/Tmunu.dat");
            fileIn = fopen(fname, "r");
            if (fileIn == NULL)
            {
                printf("Couldn't open Tmunu.dat!\n");
            }
            else
            {
                for(int i = 2; i < nx+2; ++i) {
                    for(int j = 2; j < ny+2; ++j) {
                        for(int k = 2; k < nz+2; ++k) {
                            fscanf(fileIn, "%f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f\n", &x, &y, &z, &e_in, &p_in, &ut_in, &ux_in, &uy_in, &un_in, &pitt_in, &pitx_in, &pity_in, &pitn_in, &pixx_in, &pixy_in, &pixn_in, &piyy_in, &piyn_in, &pinn_in, &Pi_in);
                            
                            int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                            
                            e[s] =  (PRECISION) e_in + 1.e-2;
                            p[s] = p_in + 1.e-3;
                            
                            u->ut[s] = ut_in;
                            u->ux[s] = ux_in;
                            u->uy[s] = uy_in;
                            u->un[s] = un_in;
                            
                            q->pitt[s] = pitt_in;
                            q->pitx[s] = pitx_in;
                            q->pity[s] = pity_in;
                            q->pitn[s] = pitn_in;
                            q->pixx[s] = pixx_in;
                            q->pixy[s] = pixy_in;
                            q->pixn[s] = pixn_in;
                            q->piyy[s] = piyy_in;
                            q->piyn[s] = piyn_in;
                            q->pinn[s] = pinn_in;
                            q->Pi[s] = Pi_in;
                        }
                    }
                }
            }
            fclose(fileIn);
            
            return;
        }
    }
}

/**************************************************************************************************************************************************/
// Continuous optical glauber Glauber initial energy density distribution
/**************************************************************************************************************************************************/
void setGlauberInitialCondition(void * latticeParams, void * initCondParams) {
	struct LatticeParameters * lattice = (struct LatticeParameters *) latticeParams;
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;

	int nx = lattice->numLatticePointsX;
	int ny = lattice->numLatticePointsY;
	int nz = lattice->numLatticePointsRapidity;

	double dx = lattice->latticeSpacingX;
	double dy = lattice->latticeSpacingY;
	double dz = lattice->latticeSpacingRapidity;

	double e0 = initCond->initialEnergyDensity;
    double rhob0 = initCond->initialBaryonDensity;

	double eT[nx*ny], eL[nz];
    double rhoLa[nz], rhoLb[nz];
    double Ta[nx*ny], Tb[nx*ny];
    int wn; // number of wounded nucleons, deposisted baryon number
    
    energyDensityTransverseProfileAA(eT, nx, ny, dx, dy, initCondParams, Ta, Tb, &wn);
    longitudinalBaryonDensityDistribution(rhoLa, rhoLb, latticeParams, initCondParams);
    longitudinalEnergyDensityDistribution(eL, latticeParams, initCondParams);
    
	for(int i = 2; i < nx+2; ++i) {
		for(int j = 2; j < ny+2; ++j) {
			double transverseDensity = eT[i-2+(j-2)*nx];
			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
				double energyDensityLongitudinal = eL[k-2];

				e[s] =  (PRECISION) e0 * (transverseDensity * energyDensityLongitudinal + 1.e-5);
                rhob[s] = (PRECISION) rhob0 * wn * ((rhoLa[k-2] + rhoLb[k-2]) * transverseDensity + 1.e-5);
                p[s] = equilibriumPressure(e[s], rhob[s]);
			}
		}
	}

}


/**************************************************************************************************************************************************/
// Monte carlo Glauber initial energy density distribution
/**************************************************************************************************************************************************/
void setMCGlauberInitialCondition(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory) {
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
    double rhob0 = initCond->initialBaryonDensity;
    
    double t0 = hydro->initialProperTimePoint;

    double eT[nx*ny], eL[nz];
    double rhoLa[nz], rhoLb[nz];
    double Ta[nx*ny], Tb[nx*ny];
    int n1, n2;
    
    monteCarloGlauberEnergyDensityTransverseProfile(eT, nx, ny, dx, dy, initCondParams, Ta, Tb, &n1, &n2);
    longitudinalEnergyDensityDistribution(eL, latticeParams, initCondParams);
    longitudinalBaryonDensityDistribution(rhoLa, rhoLb, latticeParams, initCondParams);
    
    
        
	for(int i = 2; i < nx+2; ++i) {
		for(int j = 2; j < ny+2; ++j) {
			for(int k = 2; k < nz+2; ++k) {
				int s = columnMajorLinearIndex(i, j, k, nx+4, ny+4);
                
                double eta = (k-2 - (nz-1)/2)*dz;
                
                e[s] = e0 / t0 * (eL[k-2] * (Ta[i-2 + (j-2)*nx] + Tb[i-2 + (j-2)*nx]) + 1.e-5);
                rhob[s] = rhob0 / t0 * ((n1 * rhoLa[k-2] * Ta[i-2+(j-2)*nx] + n2 * rhoLb[k-2] * Tb[i-2+(j-2)*nx]) + 1.e-5);
                p[s] = equilibriumPressure(e[s], rhob[s]);
                

                			}
		}
	}
    
    }

/**************************************************************************************************************************************************/
// Initial conditions for the sound propagation test
//        - set energy density, pressure, fluid velocity u^\mu, and \pi^\mu\ny
/**************************************************************************************************************************************************/
// Initial conditions to use.
//	Set the energy density, pressure, fluid velocity u^\mu, and \pi^\mu\ny.
// 	0 - constant energy density
//		1 - Isreal-Stewart hydrodynamic Gubser flow test
//		2 - Continous optical Glauber
//		3 - Ideal hydrodynamic Gubser flow test
//		4 - Monte carlo Glauber
//		5 - Relativistic Sod shock-tube test
/**************************************************************************************************************************************************/
void setInitialConditions(void * latticeParams, void * initCondParams, void * hydroParams, const char *rootDirectory) {
	struct InitialConditionParameters * initCond = (struct InitialConditionParameters *) initCondParams;
	int initialConditionType = initCond->initialConditionType;
	printf("Setting initial conditions: ");
	switch (initialConditionType) {
		case 0: {
			printf("Constant energy density.\n");
			setConstantDensityInitialCondition(latticeParams, initCondParams, hydroParams);
			setFluidVelocityInitialCondition(latticeParams, hydroParams);
            setNbmuInitialCondition(latticeParams, initCondParams, hydroParams);
			setPimunuInitialCondition(latticeParams, initCondParams, hydroParams);
			return;
		}
		case 1: {
			printf("Isreal-Stewart hydrodynamic Gubser flow test.\n");
			setISGubserInitialCondition(latticeParams, rootDirectory);
			return;
		}
		case 2: {
			printf("Continous optical Glauber.\n");
			setGlauberInitialCondition(latticeParams, initCondParams);
			setFluidVelocityInitialCondition(latticeParams, hydroParams);
            setNbmuInitialCondition(latticeParams, initCondParams, hydroParams);
			setPimunuInitialCondition(latticeParams, initCondParams, hydroParams);
			return;
		}
		case 3: {
			printf("Ideal hydrodynamic Gubser flow test.\n");
			setIdealGubserInitialCondition(latticeParams, initCondParams, hydroParams, rootDirectory);
			return;
		}
		case 4: {
			printf("Monte carlo Glauber.\n");
			setMCGlauberInitialCondition(latticeParams, initCondParams, hydroParams, rootDirectory);
			setFluidVelocityInitialCondition(latticeParams, hydroParams);
            setNbmuInitialCondition(latticeParams, initCondParams, hydroParams);
			setPimunuInitialCondition(latticeParams, initCondParams, hydroParams);
			return;
		}
		case 5: {
			printf("Relativistic Sod shock-tube test.\n");
			setSodShockTubeInitialCondition(latticeParams, initCondParams);
			return;
		}
		case 6: {
			printf("Implosion in a box test.\n");
			setImplosionBoxInitialCondition(latticeParams, initCondParams);
			return;
		}
		case 7: {
			printf("Rayleigh-Taylor instability test.\n");
			setRayleighTaylorInstibilityInitialCondition(latticeParams, initCondParams);
			return;
		}
		case 8: {
			printf("Implosion in a box test.\n");
			setGaussianPulseInitialCondition(latticeParams, initCondParams);
			return;
		}
		case 9: {
			printf("Relativistic 2d Sod shock-tube test.\n");
			set2dSodShockTubeInitialCondition(latticeParams, initCondParams);
			return;
		}
        case 10: {
            printf("Reading initial T ^mu nu from input/e.dat , input/p.dat , etc... \n");
            setInitialTmunuFromFiles(latticeParams, initCondParams, hydroParams, rootDirectory);
            return;
        }
        case 11: {
            printf("Reading initial T ^mu nu from /input/Tmunu.dat \n");
            setInitialTmunuFromFile(latticeParams, initCondParams, hydroParams, rootDirectory);
            return;
        }
        case 12:{
            printf("Gaussian Profile \n");
            GaussianProfile(latticeParams, initCondParams);
            return;
        }
        case 13:{
            printf("Hydro with dynamical sources...\n");
            setDynamicalSourceInitialCondition(latticeParams, initCondParams, hydroParams, rootDirectory);
            return;
        }
        case 14:{
            printf("Test against MUSIC...\n");
            setMusicInitialCondition(latticeParams, rootDirectory);
            return;
        }
        case 15:{
            printf("Bjorken expansion...\n");
            setBjorkenExpansionInitialCondition(latticeParams, initCondParams);
            setFluidVelocityInitialCondition(latticeParams, hydroParams);
            setNbmuInitialCondition(latticeParams, initCondParams, hydroParams);
            setPimunuInitialCondition(latticeParams, initCondParams, hydroParams);
            return;
        }
        case 16:{
            printf("(1+1)D longitudinal expansion...\n");
            setLongitudinalExpansionInitialCondition(latticeParams, initCondParams, hydroParams);
            return;
        }
		default: {
			printf("Initial condition type not defined. Exiting ...\n");
			exit(-1);
		}
	}
}
