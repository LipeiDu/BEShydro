//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#include <stdlib.h>
#include <math.h>

#include "../include/EquationOfState.h"
#include "../include/TransportCoefficients.h"
#include "../include/Physics.h"

#define HBARC 0.197326938


/**************************************************************************************************************************************************/
// bulk viscosity as a function of temperature
/**************************************************************************************************************************************************/

// G. Denicol et. al. PRC80 (2009) 064901. parameters for the analytic parameterization of the bulk viscosity \zeta/S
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

PRECISION bulkViscosityToEntropyDensity(PRECISION T) {
    PRECISION x = T/1.01355;
    if(x > 1.05)
        return LAMBDA_1*exp(-(x-1)/SIGMA_1) + LAMBDA_2*exp(-(x-1)/SIGMA_2)+0.001;
    else if(x < 0.995)
        return LAMBDA_3*exp((x-1)/SIGMA_3)+ LAMBDA_4*exp((x-1)/SIGMA_4)+0.03;
    else
        return A_1*x*x + A_2*x - A_3;
}

/**************************************************************************************************************************************************/
// baryon diffusion coefficient of the medium from kinetic theory
/**************************************************************************************************************************************************/

// G. S. Denicol, C. Gale, S. Jeon, A. Monnai, B. Schenke, and C. Shen, (2018), arXiv:1804.10557 [nucl-th].
PRECISION baryonDiffusionCoefficientKinetic(PRECISION Cb, PRECISION T, PRECISION rhob, PRECISION alphaB, PRECISION e, PRECISION p){


    PRECISION HyCotangent = 1/(tanh(alphaB)+1.e-15);
    if(isnan(HyCotangent)){ 
	printf("kappaB is nan. e=%4e,\t rhob=%4e,\t mub_over_T=%4e,\t T=%4e. \n",e,rhob, alphaB, T);
	return 0.0;
    }
    // the kinetic-theory expression turns negative where n T/(e+p) > coth(mu_B/T)/3 (dilute cells with n beyond
    // the range of the EOS table); kappa_B < 0 would mean anti-diffusion, forbidden by the second law, and makes
    // n^mu grow exponentially
    return fmax(0.0, Cb/T * rhob * (0.3333333 * HyCotangent - rhob*T/(e+p)));
}

// test coefficients: kappa_B = cB n / mu_B to compare with MUSIC; with the massless
// Boltzmann EOS (longitudinal-expansion test) kappa_B = 3/16
PRECISION baryonDiffusionCoefficientTest(PRECISION Cb, PRECISION T, PRECISION rhob, PRECISION alphaB){
    if (physics.eos == EOS_BOLTZMANN) return 3.0/16.0;
    return Cb * rhob / (alphaB * T);
}

// D. T. Son and A. O. Starinets, JHEP 03, 052 (2006).
PRECISION baryonDiffusionCoefficientAdscft(PRECISION T, PRECISION rhob, PRECISION alphaB, PRECISION e, PRECISION p, PRECISION seq){
    PRECISION fac = rhob*T/(e+p);
    PRECISION mub = (alphaB * T);
    
    return fac * fac * T * seq * 2.0 * M_PI / (mub * mub);
}



/**************************************************************************************************************************************************/
// Baryon diffusion coefficients
/**************************************************************************************************************************************************/

// Baryon diffusion table of the holographic model of PRL 115 (2015) 202301 (see tables/baryon-diffusion/README.md);
// only needed for kappaType = 1
void getBaryonDiffusionCoefficientTable(int kappaType){
    if (!physics.baryonDiffusion || kappaType != 1) return;
    FILE *filebarycoeff;
    PRECISION temp;
    PRECISION chem;
    PRECISION chiB;

    // in the table: T [MeV] , muB [MeV] , chi2B / T^2 , sigmaB / T , T * DB
    filebarycoeff = fopen ("tables/baryon-diffusion/BaryonDiffData.dat","r");
    if(filebarycoeff==NULL){
        fprintf(stderr, "Cannot open tables/baryon-diffusion/BaryonDiffData.dat (run from the repository root).\n");
        exit(-1);
    }
    for(int i = 0; i < 128721; ++i){
        if (fscanf(filebarycoeff,"%lf %lf %lf %lf %lf", & temp, & chem, & chiB, & BaryDiffCoeff->sigmaB[i], & BaryDiffCoeff->DB[i]) != 5) {
            fprintf(stderr, "tables/baryon-diffusion/BaryonDiffData.dat: bad or missing line %d\n", i+1);
            exit(-1);
        }
    }
    fclose(filebarycoeff);
    
    printf("Baryon diffusion coefficients table is read in.\n");
}

void baryonDiffusionCoefficient(PRECISION T, PRECISION muB, PRECISION * const __restrict__ diffusionCoeff){
    
    PRECISION T0 = T*HBARC*1000; // MeV
    PRECISION muB0 = fabs(muB*HBARC*1000); // MeV
    
    PRECISION sigmaBT, DBT; // sigmaB/T and D_B*T
    
    diffusionCoeff[0] = 0.0;
    diffusionCoeff[1] = 0.0;
    
    if((100<=T0)&&(T0<419)){
        if((0<=muB0)&&(muB0<400)){
            sigmaBT = InferredPrimaryVariable(T0, muB0, 100., 1., 401, 1., 0, BaryDiffCoeff->sigmaB);
            DBT = InferredPrimaryVariable(T0, muB0, 100., 1., 401, 1., 0, BaryDiffCoeff->DB);
        }else{
            sigmaBT = InferredPrimaryVariable(T0, 400., 100., 1., 401, 1., 0, BaryDiffCoeff->sigmaB);
            DBT = InferredPrimaryVariable(T0, 400., 100., 1., 401, 1., 0, BaryDiffCoeff->DB);
        }
    }else if(T0<100)
    {
        if((0<=muB0)&&(muB0<400)){
            sigmaBT = InferredPrimaryVariable(100., muB0, 100., 1., 401, 1., 0, BaryDiffCoeff->sigmaB);
            DBT = InferredPrimaryVariable(100., muB0, 100., 1., 401, 1., 0, BaryDiffCoeff->DB);
        }else{ // using values at T=100 and muB=400
            sigmaBT = 0.0005433609062953698;
            DBT = 0.034289064162551376;
        }
    }else
    {
        if((0<=muB0)&&(muB0<400)){
            sigmaBT = InferredPrimaryVariable(419., muB0, 100., 1., 401, 1., 0, BaryDiffCoeff->sigmaB);
            DBT = InferredPrimaryVariable(419., muB0, 100., 1., 401, 1., 0, BaryDiffCoeff->DB);
        }else{ // using values at T=420 and muB=400
            sigmaBT = 0.049794598243803105;
            DBT = 0.1547150351237801;
        }
    }
    
    diffusionCoeff[0] = sigmaBT * T * T; // kappaB in [fm^-2]
    diffusionCoeff[1] = DBT / T; // DB in [fm]
}
