//**********************************************************************************//
//  BEShydro: A (3+1)-dimensional diffusive relativistic hydrodynamic code          //
//                                                                                  //
//          By Dennis Bazow, Lipei Du, Derek Everett and Ulrich Heinz               //
//**********************************************************************************//

#ifndef PHYSICS_H_
#define PHYSICS_H_

#include <libconfig.h>

// Equation of state choices
enum EquationOfStateType
{
	EOS_NEOS = 0,           // lattice-QCD based NEOS-B with net baryon density (eos/neosb)
	EOS_CONFORMAL_BARYON,   // massless quark-gluon gas with net baryon density (eos/EOS3)
	EOS_WB,                 // Wuppertal-Budapest parametrization, no baryon density
	EOS_CONFORMAL,          // p = e/3, no baryon density
	EOS_BOLTZMANN,          // massless Boltzmann gas with baryon density, analytic (test EOS)
	EOS_NEOS_BQS            // NEOS-BQS: n_S = 0, n_Q = 0.4 n_B (eos/neosbqs; MUSIC EOS_to_use = 14)
};

// Run-time physics and output options. Filled once at start-up from hydro.properties
// and read-only afterwards.
struct PhysicsOptions
{
	// which currents are evolved
	bool shear;            // pi^{mu nu}
	bool bulk;             // Pi
	bool baryon;           // net baryon current N^mu (needs an EOS with baryon density)
	bool baryonDiffusion;  // baryon diffusion current n^mu (requires baryon)
	double diluteEnergyDensityGeV; // dilute cells [GeV/fm^3]: n^mu switched off smoothly below this T^{tau tau} - pi^{tau tau},
	                               // u^tau capped at diluteMaxLorentzFactor below this e
	double diluteMaxLorentzFactor;

	bool dissipative;      // derived: shear || bulk || baryonDiffusion

	int  eos;              // EquationOfStateType

	bool dynamicalSources; // derived: set when the initial condition uses dynamical sources

	// coordinates: Milne (tau, x, y, eta_s) by default; Cartesian only for ideal fluids
	// on grids with a single cell in the third direction (e.g. the Riemann test)
	bool cartesian;

	// numerics
	double fluxLimiterTheta;    // generalized minmod flux limiter parameter, 1 <= theta <= 2
	bool regulation;            // regulate dissipative currents in dilute regions

	// second-order transport coefficients (DNMR)
	double delta_pipi, tau_pipi, delta_PiPi, lambda_piPi, tau_piw;
	double phi7;                // phi_7 = phi7 / P: coefficient of pi^<mu_alpha pi^nu>alpha (DNMR, massless: 9/70)
	double delta_nn, lambda_nn, tau_nw;
	int baryonRelaxationTimeType; // 0: tau_n = cB/T, 1: tau_n = 9/(4 n) (longitudinal test)

	// output
	int  outputEveryNSteps;     // write evolution snapshots every N time steps
	int  freezeoutEveryNSteps;  // freeze-out hypercubes span N time steps
	int  freezeoutCellStepX;    // ... and this many cells in x and y
	int  freezeoutCellStepEta;  // ... and this many cells in eta_s
	int  numOutputVariables;
	char outputVariables[32][16];
};

extern PhysicsOptions physics;

void loadPhysicsOptions(config_t *cfg, const char *configDirectory);

const char * equationOfStateName(int eos);

#endif /* PHYSICS_H_ */
