#!/usr/bin/env python3
"""Participant thickness functions T_A, T_B of a single Monte Carlo Glauber event, for the
3D Glauber initial condition (initialConditionType = 17) with event-by-event fluctuations.

    python3 mc_glauber_event.py OUTDIR [--b 3.0] [--seed 1] [--sigma-nn 3.23] [--width 0.5]

Nucleons of each Au nucleus are sampled from a Woods-Saxon distribution (no hard core). Nucleus A is
centred at x = -b/2, nucleus B at x = +b/2. Two nucleons collide if their transverse distance d obeys
pi d^2 < sigma_NN. Each participant contributes a normalized 2D Gaussian of width `width`, so
int T_A dx dy = N_part(A). The tables have 261 x 261 points 0.1 fm apart, centred at 0, row index = x,
the format read by BEShydro (thicknessGridPoints = 261, thicknessGridSpacing = 0.1).
Writes OUTDIR/TA.dat, OUTDIR/TB.dat and prints N_part and the participant eccentricities eps_2, eps_3.
"""
import argparse, os
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("outdir")
ap.add_argument("--b", type=float, default=3.0, help="impact parameter [fm]")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--sigma-nn", type=float, default=3.23, help="inelastic NN cross section [fm^2]")
ap.add_argument("--width", type=float, default=0.5, help="nucleon Gaussian width [fm]")
ap.add_argument("--A", type=int, default=197)
ap.add_argument("--R", type=float, default=6.38, help="Woods-Saxon radius [fm]")
ap.add_argument("--a", type=float, default=0.535, help="Woods-Saxon diffuseness [fm]")
ap.add_argument("--points", type=int, default=261)
ap.add_argument("--spacing", type=float, default=0.1)
args = ap.parse_args()
rng = np.random.default_rng(args.seed)


def nucleus():
    """A nucleon positions (x, y) from a Woods-Saxon density, randomly oriented."""
    rmax = args.R + 10*args.a
    out = []
    while len(out) < args.A:
        r = rmax*rng.random(4*args.A)**(1/3)                       # uniform in the ball
        keep = rng.random(r.size) < 1/(1 + np.exp((r - args.R)/args.a))
        out.extend(r[keep])
    r = np.array(out[:args.A])
    cost = rng.uniform(-1, 1, args.A)
    phi = rng.uniform(0, 2*np.pi, args.A)
    sint = np.sqrt(1 - cost**2)
    return np.stack([r*sint*np.cos(phi), r*sint*np.sin(phi)], axis=1)


A = nucleus() + [-args.b/2, 0]
B = nucleus() + [+args.b/2, 0]
d2 = ((A[:, None, :] - B[None, :, :])**2).sum(axis=2)
hit = d2 < args.sigma_nn/np.pi
pA, pB = A[hit.any(axis=1)], B[hit.any(axis=0)]

n = args.points
x = (np.arange(n) - (n - 1)/2)*args.spacing
X, Y = np.meshgrid(x, x, indexing="ij")                            # row index = x


def thickness(p):
    w2 = args.width**2
    T = np.zeros_like(X)
    for px, py in p:
        T += np.exp(-((X - px)**2 + (Y - py)**2)/(2*w2))
    return T/(2*np.pi*w2)


TA, TB = thickness(pA), thickness(pB)
os.makedirs(args.outdir, exist_ok=True)
for name, T in (("TA", TA), ("TB", TB)):
    np.savetxt(os.path.join(args.outdir, name + ".dat"), T, fmt="%.6e")

# participant eccentricities about the centre of the participant density
w = TA + TB
xc, yc = (w*X).sum()/w.sum(), (w*Y).sum()/w.sum()
r = np.hypot(X - xc, Y - yc)
phi = np.arctan2(Y - yc, X - xc)
eps = {k: abs((w*r**k*np.exp(1j*k*phi)).sum())/(w*r**k).sum() for k in (2, 3)}
print(f"seed {args.seed}  b = {args.b} fm  N_part = {len(pA)} + {len(pB)} = {len(pA) + len(pB)}  "
      f"int T = {w.sum()*args.spacing**2:.1f}  eps_2 = {eps[2]:.3f}  eps_3 = {eps[3]:.3f}")
