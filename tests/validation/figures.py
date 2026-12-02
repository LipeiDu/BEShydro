"""Figures for docs/validation.md (needs matplotlib).

Called by validate.py --plots DIR. Conventions: references (exact, semi-analytic or MUSIC) are
thick translucent solid lines, BEShydro results are dashed lines in the same colour.
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import validate as V  # noqa: E402

COLORS = ["#d62728", "#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd"]
plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "stix",
    "font.serif": ["STIXGeneral", "Times New Roman", "DejaVu Serif"],
    "font.size": 12,
    "axes.labelsize": 13,
    "legend.fontsize": 10,
    "legend.frameon": False,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})
REF = dict(lw=5, alpha=0.3, solid_capstyle="butt")
NUM = dict(lw=1.6, ls="--")


def _legend_handles(ax, labels):
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color="k", **REF), Line2D([], [], color="k", **NUM)]
    ax.legend(handles + [Line2D([], [], color=c, lw=2) for c in COLORS[:len(labels)]],
              ["reference", "BEShydro"] + labels, loc="best")


def _label(ax, text, where="left"):
    """Panel tag; leaves headroom so it does not sit on the curves."""
    if ax.get_yscale() == "log":
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi * (hi / lo) ** 0.12)
    else:
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 0.12 * (hi - lo))
    x, ha = (0.03, "left") if where == "left" else (0.97, "right")
    ax.text(x, 0.96, text, transform=ax.transAxes, va="top", ha=ha)


def _save(fig, outdir, name):
    os.makedirs(outdir, exist_ok=True)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"{name}.png"), dpi=160)
    plt.close(fig)


def riemann(run, curves, outdir):
    t0 = float(V.config("riemann")["initialProperTimePoint"])
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    names = {"p": r"$\mathcal{P}\ [\mathrm{fm}^{-4}]$", "v": r"$u^x/u^\tau$", "n": r"$n\ [\mathrm{fm}^{-3}]$"}
    x0 = V.load(run, "p", t0)[:, 0]
    init = {"p": V.load(run, "p", t0)[:, 3],
            "v": V.load(run, "ux", t0)[:, 3] / V.load(run, "ut", t0)[:, 3],
            "n": V.load(run, "rhob", t0)[:, 3]}
    for ax, k, tag in zip(axs, ["p", "v", "n"], "abc"):
        ax.plot(x0, init[k], color="0.5", lw=1, label="initial")
        for c, (t, x, d) in zip(COLORS, curves):
            ax.plot(x, d[k][1], color=c, **REF)
            ax.plot(x, d[k][0], color=c, **NUM)
        ax.set_xlabel(r"$x$ [fm]")
        ax.set_ylabel(names[k])
        ax.set_xlim(-10, 10)
        _label(ax, f"({tag})")
    _legend_handles(axs[0], [f"$t = {t:g}$ fm" for t, _, _ in curves])
    _save(fig, outdir, "riemann")


def bjorken(run, curves, outdir):
    tau, num, ref = curves[0]
    fig, axs = plt.subplots(1, 4, figsize=(16, 3.8))
    # (a) e/e0 and pi/pi0
    for k, c, lab in (("e", COLORS[0], r"$\mathcal{E}/\mathcal{E}_0$"), ("pi", COLORS[1], r"$\pi/\pi_0$")):
        axs[0].semilogy(tau, ref[k] / ref[k][0], color=c, **REF)
        axs[0].semilogy(tau, num[k] / num[k][0], color=c, label=lab, **NUM)
    axs[0].legend(loc="center right")
    # (b) Pi
    axs[1].plot(tau, ref["Pi"] * V.HBARC, color=COLORS[2], **REF)
    axs[1].plot(tau, num["Pi"] * V.HBARC, color=COLORS[2], **NUM)
    axs[1].set_ylabel(r"$\Pi$ [GeV/fm$^3$]")
    # (c) n/n0, (d) n^eta / n^eta_0
    for ax, k, lab in ((axs[2], "n", r"$n/n_0$"), (axs[3], "neta", r"$n^\eta/n^\eta_0$")):
        ax.semilogy(tau, ref[k] / ref[k][0], color=COLORS[3], **REF)
        ax.semilogy(tau, num[k] / num[k][0], color=COLORS[3], **NUM)
        ax.set_ylabel(lab)
    for ax, tag in zip(axs, "abcd"):
        ax.set_xlabel(r"$\tau$ [fm]")
        _label(ax, f"({tag})")
    from matplotlib.lines import Line2D
    axs[1].legend([Line2D([], [], color="k", **REF), Line2D([], [], color="k", **NUM)],
                  ["semi-analytic", "BEShydro"], loc="center right")
    _save(fig, outdir, "bjorken")


def gubser(run, curves, outdir):
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.2))
    panels = [("e", r"$\mathcal{E}\ [\mathrm{fm}^{-4}]$"), ("rhob", r"$n\ [\mathrm{fm}^{-3}]$"),
              ("ux", r"$u^x$"), ("pixx", r"$\pi^{xx}\ [\mathrm{fm}^{-4}]$"),
              ("pinn", r"$\pi^{\eta\eta}\ [\mathrm{fm}^{-6}]$"), ("nbn", r"$n^\eta\ [\mathrm{fm}^{-4}]$")]
    for ax, (k, lab), tag in zip(axs.flat, panels, "abcdef"):
        for c, (t, x, d) in zip(COLORS, curves):
            ax.plot(x, d[k][1], color=c, **REF)
            ax.plot(x, d[k][0], color=c, **NUM)
        ax.set_xlabel(r"$x$ [fm] ($y = 0$)")
        ax.set_ylabel(lab)
        ax.set_xlim(0, 4)
        _label(ax, f"({tag})")
    _legend_handles(axs.flat[0], [rf"$\tau = {t:g}$ fm" for t, _, _ in curves])
    _save(fig, outdir, "gubser")


def music(run, curves, outdir):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for c, (t, d) in zip(COLORS, curves):
        for ax, k in zip(axs, ("e", "rhob")):
            eta, num, ref = d[k]
            ax.plot(eta, ref, color=c, **REF)
            ax.plot(eta, num, color=c, **NUM)
    axs[0].set_ylabel(r"$\mathcal{E}$ [GeV/fm$^3$]")
    axs[1].set_ylabel(r"$n$ [fm$^{-3}$]")
    for ax, tag in zip(axs, "ab"):
        ax.set_xlabel(r"$\eta_s$")
        ax.set_yscale("log")
        ax.set_ylim(1e-3, None)
        _label(ax, f"({tag})")
    from matplotlib.lines import Line2D
    axs[0].legend([Line2D([], [], color="k", **REF), Line2D([], [], color="k", **NUM)]
                  + [Line2D([], [], color=c, lw=2) for c in COLORS[:len(curves)]],
                  ["MUSIC", "BEShydro"] + [rf"$\tau = {t:g}$ fm" for t, _ in curves],
                  loc="lower center", ncol=2)
    _save(fig, outdir, "music")


def longitudinal(run, curves, outdir):
    fig, axs = plt.subplots(1, 4, figsize=(16, 3.8))
    # (a) baryon density (no tabulated reference): evolution from the initial double bump
    for c, t in zip(["0.5"] + COLORS, (1.0, 2.0, 4.0, 6.0)):
        a = V.load(run, "rhob", t)
        axs[0].plot(a[:, 2], a[:, 3], color=c, lw=1.6, ls="-" if t == 1.0 else "--")
    axs[0].set_ylabel(r"$n\ [\mathrm{fm}^{-3}]$")
    panels = [("muB", r"$\mu_B\ [\mathrm{fm}^{-1}]$"), ("un", r"$u^\eta\ [\mathrm{fm}^{-1}]$"),
              ("nbn", r"$n^\eta\ [\mathrm{fm}^{-4}]$")]
    for ax, (k, lab) in zip(axs[1:], panels):
        for c, (t, eta, d) in zip(COLORS, curves):
            ax.plot(eta, d[k][1], color=c, **REF)
            ax.plot(eta, d[k][0], color=c, **NUM)
        ax.set_ylabel(lab)
    for ax, tag in zip(axs, "abcd"):
        ax.set_xlabel(r"$\eta_s$")
        ax.set_xlim(-4, 4)
        _label(ax, f"({tag})")
    _legend_handles(axs[1], [rf"$\tau = {t:g}$ fm" for t, _, _ in curves])
    _save(fig, outdir, "longitudinal")


FIGURES = {"riemann": riemann, "bjorken": bjorken, "gubser": gubser, "music": music, "longitudinal": longitudinal}


def make(name, run, curves, outdir):
    if name in FIGURES:
        FIGURES[name](run, curves, outdir)
