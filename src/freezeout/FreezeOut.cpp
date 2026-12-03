// Freeze-out surface finder (Cornelius), written in the 32-column format read by iS3D / the
// BES_framework adapter:
//   tau x y eta | tau*dSigma_mu (4) | u^mu (4) | e T P | pi^{mu nu} (10) | Pi | mu_B n_B | n^mu (4)
//
// The surface is found on hypercubes spanning `freezeoutEveryNSteps` time steps and
// `freezeoutCellStepX` (x, y) / `freezeoutCellStepEta` (eta_s) cells, as MUSIC does with
// average_surface_over_this_many_time_steps / freeze_Ncell_x_step / freeze_Ncell_eta_step.
// Only two time slices of the (coarse) grid are kept. The search runs in parallel; each x-slab
// writes into its own buffer and the buffers are written in order, so the file does not
// depend on the number of threads.

#include "../../include/DynamicalVariables.h"
#include "../../include/EquationOfState.h"
#include "../../include/FreezeOut.h"
#include "../../external/cornelius-1.3/cornelius.cpp"
#include <stdio.h>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

// stored variables: 0-3 u^mu, 4 e, 5-14 pi^{mu nu}, 15 Pi, 16 n_B, 17-20 n^mu
static const int N_FO_VARS = 21;

FreezeOutFinder::FreezeOutFinder(int nx_, int ny_, int nz_, double dx_, double dy_, double dz_,
                                 double dtau_, int stepX, int stepEta, double eFreeze, const char *fileName)
    : nx(nx_), ny(ny_), nz(nz_), sx(stepX), sz(stepEta), dx(dx_), dy(dy_), dz(dz_), dtau(dtau_),
      eF(eFreeze), tauPrev(0), havePrev(false)
{
    if ((nx > 1) && (ny > 1) && (nz > 1)) dim = 4;
    else if ((nx > 1) && (ny > 1)) dim = 3;
    else dim = 0;
    if (dim == 3) sz = 1;
    nxc = (nx - 1)/sx + 1;
    nyc = (ny - 1)/sx + 1;
    nzc = (dim == 4) ? (nz - 1)/sz + 1 : 1;
    if (dim > 0) {
        prev.assign((size_t)N_FO_VARS*nxc*nyc*nzc, 0.0);
        curr.assign((size_t)N_FO_VARS*nxc*nyc*nzc, 0.0);
        file.open(fileName);
        elements = 0;
    } else {
        printf("simulation is not in 3+1D or 2+1D; freezeout finder will not work!\n");
    }
}

FreezeOutFinder::~FreezeOutFinder()
{
    if (file.is_open()) file.close();
}

// copy the current state onto the coarse grid
void FreezeOutFinder::store(std::vector<double> &slice)
{
    const size_t ncell = (size_t)nxc*nyc*nzc;
    #pragma omp parallel for collapse(3)
    for (int ic = 0; ic < nxc; ++ic) {
        for (int jc = 0; jc < nyc; ++jc) {
            for (int kc = 0; kc < nzc; ++kc) {
                int s = columnMajorLinearIndex(ic*sx + 2, jc*sx + 2, kc*sz + 2, nx + 4, ny + 4);
                size_t c = ((size_t)ic*nyc + jc)*nzc + kc;
                double v[N_FO_VARS] = {
                    u->ut[s], u->ux[s], u->uy[s], u->un[s], e[s],
                    q->pitt[s], q->pitx[s], q->pity[s], q->pitn[s], q->pixx[s],
                    q->pixy[s], q->pixn[s], q->piyy[s], q->piyn[s], q->pinn[s],
                    q->Pi[s], physics.baryon ? rhob[s] : 0.0,
                    q->nbt[s], q->nbx[s], q->nby[s], q->nbn[s]};
                for (int var = 0; var < N_FO_VARS; ++var) slice[var*ncell + c] = v[var];
            }
        }
    }
}

// called with the state at time tau every freezeoutEveryNSteps steps (and at tau_0)
void FreezeOutFinder::step(double tau)
{
    if (dim == 0) return;
    store(curr);
    if (havePrev) find(tau);
    prev.swap(curr);
    tauPrev = tau;
    havePrev = true;
}

void FreezeOutFinder::find(double tauCurr)
{
    const size_t ncell = (size_t)nxc*nyc*nzc;
    const double hx = sx*dx, hy = sx*dy, hz = sz*dz;
    const int nkc = (dim == 4) ? nzc - 1 : 1;    // hypercubes along eta
    double spacing[4] = {tauCurr - tauPrev, hx, hy, hz};

    std::vector<std::string> slabs(nxc > 1 ? nxc - 1 : 0);
    long found = 0;

    #pragma omp parallel reduction(+:found)
    {
        Cornelius cor;
        cor.init(dim, eF, spacing);
        double ****cube4 = NULL;
        double ***cube3 = NULL;
        cube4 = calloc4dArray(cube4, 2, 2, 2, 2);
        cube3 = calloc3dArray(cube3, 2, 2, 2);

        #pragma omp for schedule(dynamic)
        for (int ic = 0; ic < nxc - 1; ++ic) {
            std::ostringstream out;
            out << std::setprecision(5);
            for (int jc = 0; jc < nyc - 1; ++jc) {
                for (int kc = 0; kc < nkc; ++kc) {
                    // corner (a, b, c, d) = (time, x, y, eta) offsets
                    auto idx = [&](int b, int c, int d) {
                        return ((size_t)(ic + b)*nyc + (jc + c))*nzc + (kc + d);
                    };
                    auto val = [&](int var, int a, int b, int c, int d) {
                        const std::vector<double> &sl = a ? curr : prev;
                        return sl[var*ncell + idx(b, c, d)];
                    };
                    if (dim == 4) {
                        for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b)
                        for (int c = 0; c < 2; ++c) for (int d = 0; d < 2; ++d)
                            cube4[a][b][c][d] = val(4, a, b, c, d);
                        cor.find_surface_4d(cube4);
                    } else {
                        for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b)
                        for (int c = 0; c < 2; ++c)
                            cube3[a][b][c] = val(4, a, b, c, 0);
                        cor.find_surface_3d(cube3);
                    }

                    for (int i = 0; i < cor.get_Nelements(); ++i) {
                        double f[4];
                        for (int m = 0; m < 4; ++m)
                            f[m] = (m < dim) ? cor.get_centroid_elem(i, m)/spacing[m] : 0.0;
                        // multilinear interpolation to the centroid; with energyWeighted, the corners are
                        // also weighted by their energy density, so that nearly empty corners (whose flow
                        // velocity and currents are not meaningful) do not contribute
                        auto interp = [&](int var, bool energyWeighted) {
                            double r = 0, norm = 0;
                            for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b)
                            for (int c = 0; c < 2; ++c) for (int d = 0; d < (dim == 4 ? 2 : 1); ++d) {
                                double w = (a ? f[0] : 1 - f[0])*(b ? f[1] : 1 - f[1])*(c ? f[2] : 1 - f[2]);
                                if (dim == 4) w *= (d ? f[3] : 1 - f[3]);
                                if (energyWeighted) w *= fmax(val(4, a, b, c, d), 0.0);
                                r += w*val(var, a, b, c, d);
                                norm += w;
                            }
                            return (norm > 0) ? r/norm : 0.0;
                        };

                        double tau = tauPrev + cor.get_centroid_elem(i, 0);
                        double x = (ic*sx - (nx - 1)/2.0)*dx + cor.get_centroid_elem(i, 1);
                        double y = (jc*sx - (ny - 1)/2.0)*dy + cor.get_centroid_elem(i, 2);
                        double eta = (dim == 4) ? (kc*sz - (nz - 1)/2.0)*dz + cor.get_centroid_elem(i, 3) : 0.0;

                        // the element lies on the e = eF surface; e and n_B are interpolated linearly
                        double ed = eF, nb = interp(16, false);
                        double ux = interp(1, true), uy = interp(2, true), un = interp(3, true);
                        double ut = sqrt(1 + ux*ux + uy*uy + tau*tau*un*un);   // normalized u^mu
                        double uvec[4] = {ut, ux, uy, un};
                        double Tl = effectiveTemperature(ed, nb);
                        double muB = chemicalPotentialOverT(ed, nb)*Tl;

                        out << std::setw(15) << tau << std::setw(15) << x << std::setw(15) << y << std::setw(15) << eta;
                        for (int m = 0; m < 4; ++m)    // covariant normal d^3sigma_mu times tau (Milne Jacobian)
                            out << std::setw(15) << ((m < dim) ? tau*cor.get_normal_elem(i, m) : 0.0);
                        for (int m = 0; m < 4; ++m) out << std::setw(15) << uvec[m];
                        out << std::setw(15) << ed << std::setw(15) << Tl << std::setw(15) << equilibriumPressure(ed, nb);
                        for (int var = 5; var < 16; ++var) out << std::setw(15) << interp(var, true);
                        out << std::setw(15) << muB << std::setw(15) << nb;
                        for (int var = 17; var < 21; ++var) out << std::setw(15) << interp(var, true);
                        out << '\n';
                        ++found;
                    }
                }
            }
            slabs[ic] = out.str();
        }
        free4dArray(cube4, 2, 2, 2);
        free3dArray(cube3, 2, 2);
    }

    for (size_t ic = 0; ic < slabs.size(); ++ic) file << slabs[ic];
    file.flush();
    elements += found;
}

// number of cells with e above the freeze-out energy density
long checkForCellsAboveTc(int nx, int ny, int nz, double freezeoutEnergyDensity, PRECISION *e)
{
    long accumulator = 0;
    #pragma omp parallel for collapse(3) reduction(+:accumulator)
    for (int ix = 2; ix < nx+2; ix++)
        for (int iy = 2; iy < ny+2; iy++)
            for (int iz = 2; iz < nz+2; iz++)
                if (e[columnMajorLinearIndex(ix, iy, iz, nx+4, ny+4)] > freezeoutEnergyDensity) accumulator += 1;
    return accumulator;
}
