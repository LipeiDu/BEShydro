#!/usr/bin/env python3
"""Compare BEShydro runs of the manual's validation tests with their reference solutions.

    tests/validation/run.sh ./beshydro /tmp/val          # run the tests
    python3 tests/validation/validate.py /tmp/val        # compare, print a summary
    python3 tests/validation/validate.py /tmp/val --json summary.json --plots plots/

Only numpy is required. If matplotlib is installed, --plots writes comparison figures.

References (ported from the Mathematica notebooks in tests/Plotting/):
  riemann  exact solution of the relativistic Sod problem for p = e/3, with a passive density
  bjorken  0+1D ODEs for e, Pi, pi = -tau^2 pi^{eta eta}, n and n^eta, using the code's own
           WB EOS and zeta/s(T), started from the code's tau_0 values
  gubser   semi-analytic Israel-Stewart Gubser solution with baryon diffusion (conformal EOS)
  music    MUSIC results stored in tests/MUSIC-test/
  longitudinal  no reference here (the notebook solves the PDE in Mathematica); baryon-number
           conservation is checked instead
"""
import argparse
import glob
import json
import math
import os
import sys

import numpy as np

HBARC = 0.197326938
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


# --------------------------------------------------------------------------- io
def load(run, var, t):
    """Return an array with columns x, y, eta, value."""
    return np.loadtxt(os.path.join(run, f"{var}_{t:.3f}.dat"), ndmin=2)


def times(run, var):
    ts = []
    for f in glob.glob(os.path.join(run, f"{var}_*.dat")):
        try:
            ts.append(float(os.path.basename(f)[len(var) + 1:-4]))
        except ValueError:
            pass
    return sorted(ts)


def rel_l1(num, ref):
    """L1 difference relative to the L1 norm of the reference."""
    num, ref = np.asarray(num), np.asarray(ref)
    return float(np.sum(np.abs(num - ref)) / max(np.sum(np.abs(ref)), 1e-300))


def rel_max(num, ref):
    num, ref = np.asarray(num), np.asarray(ref)
    return float(np.max(np.abs(num - ref)) / max(np.max(np.abs(ref)), 1e-300))


def rk4(f, y0, x0, x1, n):
    """Integrate y' = f(x, y) from x0 to x1 in n steps; returns xs, ys."""
    xs = np.linspace(x0, x1, n + 1)
    ys = np.empty((n + 1, len(y0)))
    ys[0] = y0
    h = (x1 - x0) / n
    y = np.array(y0, dtype=float)
    for i in range(n):
        x = xs[i]
        k1 = f(x, y)
        k2 = f(x + h / 2, y + h / 2 * k1)
        k3 = f(x + h / 2, y + h / 2 * k2)
        k4 = f(x + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        ys[i + 1] = y
    return xs, ys


# ------------------------------------------------------- code's EOS (ported)
def p_wb(e):
    a = [-0.25181736420168666, 9737.845799644809, 1.077580993288114e6, 3.1729694865420084e6,
         1.6357487344679043e6, 334334.4309240126, 41913.439282708554, 6340.448389300905,
         141.5073484468774, 0.7158279081255019, 0.0009417586777847889, 3.1188455176941583e-7,
         1.9531729608963267e-11]
    b = [45829.44617893836, 4.0574329080826794e6, 2.0931169138134286e7, 1.3512402226067686e7,
         1.7851642641834426e6, 278581.2989342773, 26452.34905933697, 499.04919730607065,
         2.3405487982094204, 0.002962497695527404, 9.601103399348206e-7, 5.928138360995685e-11,
         3.2581066229887368e-18]
    return np.polyval(a[::-1], e) / np.polyval(b[::-1], e)


def t_wb(e):
    num = [1.510073201405604e-29, 8.014062800678687e-18, 2.4954778310451065e-10, 0.000063810382643387,
           0.4873490574161924, 207.48582344326206, 6686.07424325115, 14109.766109389702,
           1471.6180520527757, 14.055788949565482, 0.015421252394182246, 1.5780479034557783e-6]
    den = [7.558667139355393e-28, 1.3686372302041508e-16, 2.998130743142826e-9, 0.0005036835870305458,
           2.316902328874072, 578.0778724946719, 11179.193315394154, 17965.67607192861,
           1051.0730543534657, 5.916312075925817, 0.003778342768228011, 1.8472801679382593e-7]
    return np.polyval(num[::-1], e) / np.polyval(den[::-1], e)


def cs2_wb(e):
    num = [5.191934309650155e-32, 4.123605749683891e-23, 3.1955868410879504e-16, 1.4170364808063119e-10,
           6.087136671592452e-6, 0.02969737949090831, 15.382615282179595, 460.6487249985994,
           1612.4245252438795, 275.0492627924299, 58.60283714484669, 6.504847576502024,
           0.03009027913262399, 8.189430244031285e-6]
    den = [1.4637868900982493e-30, 6.716598285341542e-22, 3.5477700458515908e-15, 1.1225580509306008e-9,
           0.00003551782901018317, 0.13653226327408863, 60.85769171450653, 1800.5461219450308,
           15190.225535036281, 590.2572000057821, 293.99144775704605, 21.461303090563028,
           0.09301685073435291, 0.000024810902623582917]
    return np.polyval(num[::-1], e) / np.polyval(den[::-1], e)


def zeta_over_s(T):
    x = T / 1.01355
    if x > 1.05:
        return 0.9 * math.exp(-(x - 1) / 0.025) + 0.25 * math.exp(-(x - 1) / 0.13) + 0.001
    if x < 0.995:
        return 0.9 * math.exp((x - 1) / 0.0025) + 0.22 * math.exp((x - 1) / 0.022) + 0.03
    return -13.77 * x * x + 27.55 * x - 13.45


def read_props(path):
    out = {}
    for line in open(path):
        line = line.split("#")[0].strip().rstrip(";")
        if "=" in line:
            k, v = [s.strip() for s in line.split("=", 1)]
            out[k] = v.strip('"')
    return out


def config(test):
    c = {}
    for f in ("lattice", "ic", "hydro"):
        c.update(read_props(os.path.join(HERE, test, f + ".properties")))
    return c


# ------------------------------------------------------------------ riemann
def riemann(run):
    """Notebook Test_Riemann.nb: pL=1, pR=0.0625, nL=1, nR=0.125, e = 3p."""
    pL, pR, nL, nR = 1.0, 0.0625, 1.0, 0.125
    cs = math.sqrt(1 / 3)
    pC, betaC, betaShock = 0.247, 0.541, 0.785

    def ref(t, x):
        z = np.clip(x / t, -0.999999, 0.999999)
        zH, zT, zC, zS = -cs, (betaC - cs) / (1 - betaC * cs), betaC, betaShock
        fan = ((1 - cs) / (1 + cs) * (1 - z) / (1 + z))
        p = np.where(z < zH, pL, np.where(z < zT, pL * fan ** (2 / math.sqrt(3)), np.where(z < zS, pC, pR)))
        beta = np.where(z < zH, 0.0, np.where(z < zT, (cs + z) / (1 + cs * z), np.where(z < zS, betaC, 0.0)))
        nI = nL * (pC / pL) ** 0.75
        nII = nR * math.sqrt(pC * (pR + 3 * pC) / (pR * (pC + 3 * pR)))
        n = np.where(z < zH, nL, np.where(z < zT, nL * fan ** (math.sqrt(3) / 2),
                     np.where(z < zC, nI, np.where(z < zS, nII, nR))))
        return p, beta, n

    t0 = float(config("riemann")["initialProperTimePoint"])
    res = {}
    curves = []
    for t in (2.0, 4.0, 8.0):
        tau = t0 + t
        x = load(run, "p", tau)[:, 0]
        p = load(run, "p", tau)[:, 3]
        beta = load(run, "ux", tau)[:, 3] / load(run, "ut", tau)[:, 3]
        n = load(run, "rhob", tau)[:, 3]
        pr, br, nr = ref(t, x)
        res[f"t={t:g}"] = {"p L1": rel_l1(p, pr), "v L1": rel_l1(beta, br), "n L1": rel_l1(n, nr)}
        curves.append((t, x, {"p": (p, pr), "v": (beta, br), "n": (n, nr)}))
    return res, curves


# ------------------------------------------------------------------ bjorken
def bjorken(run):
    c = config("bjorken")
    etabar = float(c["shearViscosityToEntropyDensity"])
    cB = float(c["cB"])
    dpp, tpp = float(c["delta_pipi"]), float(c["tau_pipi"])
    dPP, lpP = float(c["delta_PiPi"]), float(c["lambda_piPi"])
    dnn, lnn = float(c["delta_nn"]), float(c["lambda_nn"])

    ts = times(run, "e")
    def val(var, t):
        return load(run, var, t)[0, 3]
    tau = np.array(ts)
    num = {
        "e": np.array([val("e", t) for t in ts]),
        "Pi": np.array([val("Pi", t) for t in ts]),
        "pi": np.array([-t * t * val("pinn", t) for t in ts]),
        "n": np.array([val("rhob", t) for t in ts]),
        "neta": np.array([val("nbn", t) for t in ts]),
    }

    def rhs(t, y):
        e, Pi, pi, n, neta = y
        p = p_wb(e)
        T = t_wb(e)
        a = 1 / 3 - cs2_wb(e)
        betaPi = 15 * a * a * (e + p)
        tauPiInv = 15 * a * a * T / zeta_over_s(T)
        lambdaPipi = 8 * a / 5
        betapi = (e + p) / 5
        taupiInv = T / (5 * etabar)
        taunInv = T / cB
        return np.array([
            -(e + p + Pi - pi) / t,
            -Pi * tauPiInv - betaPi / t - dPP * Pi / t + lambdaPipi * pi / t,
            -pi * taupiInv + betapi * 4 / 3 / t - (tpp / 3 + dpp) * pi / t + 2 * lpP * Pi / 3 / t,
            -n / t,
            -neta * taunInv - (1 + dnn + 2 / 3 * lnn) * neta / t,
        ])

    y0 = [num["e"][0], num["Pi"][0], num["pi"][0], num["n"][0], num["neta"][0]]
    steps = 20 * (len(ts) - 1)
    xs, ys = rk4(rhs, y0, ts[0], ts[-1], steps)
    ref = {k: ys[::20, i] for i, k in enumerate(["e", "Pi", "pi", "n", "neta"])}
    res = {}
    for k in ref:
        if k == "Pi":
            # Pi changes sign scale-free; compare relative to its largest magnitude
            res[f"{k} max"] = rel_max(num[k], ref[k])
        else:
            res[f"{k} max rel"] = float(np.max(np.abs(num[k] / ref[k] - 1)))
    return res, [(tau, num, ref)]


# ------------------------------------------------------------------- gubser
def gubser(run):
    c = config("gubser")
    etabar = float(c["shearViscosityToEntropyDensity"])
    cB = float(c["cB"])
    dpp, tpp = float(c["delta_pipi"]), float(c["tau_pipi"])
    dnn, lnn = float(c["delta_nn"]), float(c["lambda_nn"])
    fac = 13.8997  # EOS_FACTOR, conformal gas with Nc = 3, Nf = 2.5
    T0 = 1.2
    y0 = [fac * T0 ** 4, 0.0, 50.0, 20.0]  # e, pi, n, n^eta at rho = 0 (as in Test_Gubser.nb)

    def rhs(rho, y):
        e, pi, n, nn = y
        th = math.tanh(rho)
        Tint = (e / fac) ** 0.25
        return np.array([
            -2 * e * th - 2 * e / 3 * th + pi * th,
            -Tint / (5 * etabar) * pi + th * (4 / 3 * (4 * e / 15) - 2 * dpp * pi + tpp * pi / 3),
            -2 * th * n,
            -Tint / cB * nn - th * (2 * dnn - 2 / 3 * lnn) * nn,
        ])

    xf, yf = rk4(rhs, y0, 0.0, 10.0, 20000)
    xb, yb = rk4(rhs, y0, 0.0, -10.0, 20000)
    rho_grid = np.concatenate([xb[::-1], xf[1:]])
    sol = np.concatenate([yb[::-1], yf[1:]])

    def hat(i, rho):
        return np.interp(rho, rho_grid, sol[:, i])

    def ref(t, x):
        r = np.abs(x)
        rho = -np.arcsinh((1 - t * t + r * r) / (2 * t))
        e = hat(0, rho) / t ** 4
        n = hat(2, rho) / t ** 3
        nn = hat(3, rho) / t ** 4
        pinn = hat(1, rho) / t ** 6   # pi^{eta eta}
        kappa = np.arctanh(2 * t * r / (1 + t * t + r * r))
        ux = np.sign(x) * np.sinh(kappa)
        th_pi = -0.5 * np.cosh(rho) ** 2 * hat(1, rho)
        d = -r * r + t * t + 1
        dthdr = (4 * r * r / d ** 2 + 2 / d) / (4 * r * r / d ** 2 + 1)
        pixx = dthdr ** 2 * th_pi / t ** 2
        return {"e": e, "rhob": n, "nbn": nn, "pinn": pinn, "ux": ux, "pixx": pixx}

    res = {}
    curves = []
    for t in (1.0, 1.5, 2.0):
        data = {}
        for var in ("e", "rhob", "nbn", "pinn", "ux", "pixx"):
            a = load(run, var, t)
            row = (np.abs(a[:, 1]) < 1e-9) & (a[:, 0] >= 0) & (a[:, 0] <= 4.0)  # y = 0, 0 <= x <= 4
            data[var] = (a[row, 0], a[row, 3])
        x = data["e"][0]
        r = ref(t, x)
        res[f"tau={t:g}"] = {v: rel_l1(data[v][1], r[v]) for v in data}
        curves.append((t, x, {v: (data[v][1], r[v]) for v in data}))
    return res, curves


# -------------------------------------------------------------------- music
def music(run):
    res = {}
    curves = []
    for t, tag in ((2.0, "t2"), (5.0, "t5"), (10.0, "t10"), (20.0, "t20")):
        out = {}
        for var, mfile in (("e", f"e_baryon_{tag}.dat"), ("rhob", f"rhoB_baryon_{tag}.dat")):
            m = np.loadtxt(os.path.join(ROOT, "tests", "MUSIC-test", mfile))
            a = load(run, var, t)
            eta, v = a[:, 2], a[:, 3]
            if var == "e":
                v = v * HBARC  # fm^-4 -> GeV/fm^3
            num = np.interp(m[:, 0], eta, v)
            out[var] = (m[:, 0], num, m[:, 1])
        res[f"tau={t:g}"] = {v: rel_l1(out[v][1], out[v][2]) for v in out}
        curves.append((t, out))
    return res, curves


# ------------------------------------------------------------- longitudinal
def longitudinal(run):
    """Total baryon number tau * int N^tau d eta should be conserved."""
    c = config("longitudinal")
    deta = float(c["latticeSpacingRapidity"])
    res = {}
    first = None
    for t in times(run, "Nbt"):
        a = load(run, "Nbt", t)
        total = t * np.sum(a[:, 3]) * deta
        first = total if first is None else first
        res[f"tau={t:g}"] = {"baryon number drift": total / first - 1}
    return res, []


TESTS = {"riemann": riemann, "bjorken": bjorken, "gubser": gubser, "music": music, "longitudinal": longitudinal}


def plots(name, curves, outdir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available; skipping plots")
        return
    os.makedirs(outdir, exist_ok=True)
    if name == "bjorken":
        tau, num, ref = curves[0]
        fig, axs = plt.subplots(1, 5, figsize=(20, 3.5))
        for ax, k in zip(axs, num):
            ax.plot(tau, ref[k], "k-", lw=3, alpha=0.3, label="reference")
            ax.plot(tau, num[k], "r--", label="BEShydro")
            ax.set_title(k); ax.set_xlabel("tau [fm]")
        axs[0].legend()
    elif name in ("riemann", "gubser"):
        keys = list(curves[0][2].keys())
        fig, axs = plt.subplots(1, len(keys), figsize=(4 * len(keys), 3.5))
        for t, x, d in curves:
            for ax, k in zip(axs, keys):
                ax.plot(x, d[k][1], "-", lw=3, alpha=0.3)
                ax.plot(x, d[k][0], "--", label=f"t={t:g}")
                ax.set_title(k); ax.set_xlabel("x [fm]")
        axs[0].legend()
    elif name == "music":
        fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
        for t, d in curves:
            for ax, k in zip(axs, ("e", "rhob")):
                eta, num, ref = d[k]
                ax.plot(eta, ref, "-", lw=3, alpha=0.3)
                ax.plot(eta, num, "--", label=f"tau={t:g}")
                ax.set_title(k); ax.set_xlabel("eta_s")
        axs[0].legend()
    else:
        return
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"{name}.png"), dpi=120)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results", help="directory with one sub-directory per test (from run.sh)")
    ap.add_argument("--json", help="write the summary to this file")
    ap.add_argument("--plots", help="write comparison plots (needs matplotlib) to this directory")
    ap.add_argument("tests", nargs="*", default=list(TESTS))
    args = ap.parse_args()

    summary = {}
    for name in args.tests:
        run = os.path.join(args.results, name)
        if not os.path.isdir(run):
            print(f"{name:13s} missing")
            continue
        try:
            res, curves = TESTS[name](run)
        except Exception as exc:  # noqa: BLE001 - report and continue with the next test
            print(f"{name:13s} FAILED: {exc}")
            summary[name] = {"error": str(exc)}
            continue
        summary[name] = res
        print(f"== {name}")
        for k, v in res.items():
            print(f"   {k:10s} " + "  ".join(f"{m} {x:.2e}" for m, x in v.items()) if isinstance(v, dict) else f"   {k:22s} {v:.2e}")
        if args.plots:
            plots(name, curves, args.plots)
    if args.json:
        with open(args.json, "w") as f:
            json.dump(summary, f, indent=1)


if __name__ == "__main__":
    sys.exit(main())
