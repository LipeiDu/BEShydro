#!/usr/bin/env python3
"""Movies of a BEShydro run: temperature and baryon chemical potential in the transverse plane at
eta_s = 0 and in the x-eta_s plane at y = 0.

Two steps, so the large snapshots can stay on the cluster:

    python3 make_evolution_movie.py extract OUTPUT_DIR slices.npz      # numpy only
    python3 make_evolution_movie.py render slices.npz MOVIE_DIR      # matplotlib and ffmpeg; see --help

`extract` reads the snapshots e_<tau>.dat and muBT_<tau>.dat (outputVariables = ["e", "muBT"]; columns
x y eta value(s), x fastest, then y, then eta; T and mu_B in fm^-1) and keeps the two planes.
`render` writes MOVIE_DIR/{transverse,longitudinal}.mp4, a GIF of each and a poster PNG of each. Fields are
interpolated linearly in tau between snapshots, with more in-between frames while the initial lumps
dissolve; cells fade into the white background below the freeze-out energy density. Publication style:
true LaTeX with Computer Modern (needs latex, dvipng), 7.0 x 3.0 in canvas, 11/10 pt labels/ticks.
"""
import argparse, glob, os, re, shutil, subprocess, sys
import numpy as np

HBARC = 0.197327          # GeV fm
E_FREEZEOUT = 0.35        # GeV/fm^3, contour drawn in the movies
E_FADE = (0.08, E_FREEZEOUT)  # GeV/fm^3: opaque above freeze-out, fading into the background below


def extract(a):
    taus = sorted((float(m.group(1)), f) for f in glob.glob(os.path.join(a.output, "e_*.dat"))
                  for m in [re.search(r"e_([\d.]+)\.dat$", f)] if float(m.group(1)) <= a.tmax)
    if not taus:
        sys.exit("no e_<tau>.dat in " + a.output)
    first = np.fromfile(taus[0][1], sep=" ").reshape(-1, 4)
    xs, ys, zs = (np.unique(first[:, i]) for i in range(3))
    nx, ny, nz = len(xs), len(ys), len(zs)
    jy, kz = np.argmin(abs(ys)), np.argmin(abs(zs))
    out = {k: [] for k in ("e_eta0", "T_eta0", "muB_eta0", "e_y0", "T_y0", "muB_y0")}
    for tau, f in taus:
        e = np.fromfile(f, sep=" ").reshape(nz, ny, nx, 4)[..., 3]*HBARC               # GeV/fm^3
        mt = np.fromfile(f.replace("e_", "muBT_"), sep=" ").reshape(nz, ny, nx, 5)
        muB, T = mt[..., 3]*HBARC, mt[..., 4]*HBARC                                    # GeV
        for name, v in (("e", e), ("T", T), ("muB", muB)):
            out[name + "_eta0"].append(v[kz].astype(np.float32))                      # [y, x]
            out[name + "_y0"].append(v[:, jy, :].astype(np.float32))                  # [eta, x]
        print(f"tau = {tau:.3f}  max e = {e.max():.3g} GeV/fm^3", flush=True)
    np.savez_compressed(a.npz, tau=np.array([t for t, _ in taus]), x=xs, y=ys, eta=zs,
                        **{k: np.array(v) for k, v in out.items()})


def render(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from matplotlib.ticker import FormatStrFormatter, MultipleLocator
    d = np.load(a.npz)
    tau, x, y, eta = d["tau"], d["x"], d["y"], d["eta"]
    os.makedirs(a.moviedir, exist_ok=True)
    Tmax = float(np.ceil(d["T_eta0"][0].max()*20)/20)
    # NEOS-BQS stores mu_B = 0.6 GeV wherever the true value would be higher: the scale ends there
    muBmax = float(np.ceil(np.percentile(d["muB_y0"][d["e_y0"] > E_FREEZEOUT], 99.5)*10 - 1e-3)/10)
    for tool in ("latex", "dvipng", "ffmpeg"):
        if shutil.which(tool) is None:
            sys.exit(f"render needs {tool} on PATH (true-LaTeX labels and video encoding)")
    plt.rcParams.update({
        "text.usetex": True, "font.family": "serif", "font.serif": ["Computer Modern Roman"],
        "font.size": 10, "axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
        "axes.linewidth": 0.8, "axes.grid": False,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 3.5, "ytick.major.size": 3.5, "xtick.minor.size": 2, "ytick.minor.size": 2,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    })

    # movie time: linear interpolation between snapshots, more in-between frames while the
    # initial lumps dissolve
    times = [tau[0]]
    for t0, t1 in zip(tau[:-1], tau[1:]):
        m = a.sub_early if t0 < a.slow_until else a.sub
        times += list(t0 + (t1 - t0)*np.arange(1, m + 1)/m)
    times = np.array(times)
    poster_frame = int(np.argmin(abs(times - a.poster_tau)))

    def field(name, t):
        n = min(np.searchsorted(tau, t, side="right") - 1, len(tau) - 2)
        w = np.clip((t - tau[n])/(tau[n + 1] - tau[n]), 0, 1)
        return (1 - w)*d[name][n] + w*d[name][n + 1]

    def rgba(v, e, cmap, norm):
        """colour by v, fading to the white background as log(e) drops from E_FADE[1] to E_FADE[0]"""
        c = plt.get_cmap(cmap)(norm(np.nan_to_num(v)))
        lo, hi = np.log(E_FADE[0]), np.log(E_FADE[1])
        alpha = np.clip((np.log(np.maximum(e, 1e-12)) - lo)/(hi - lo), 0, 1)
        # 3x3 median (display only): removes isolated near-vacuum debris cells, keeps smooth edges
        p = np.pad(alpha, 1, mode="edge")
        c[..., 3] = np.median([p[i:i + alpha.shape[0], j:j + alpha.shape[1]]
                               for i in range(3) for j in range(3)], axis=0)
        return c

    def frames(kind):
        if kind == "transverse":
            sl, ext, X, Y = "_eta0", [x[0], x[-1], y[0], y[-1]], x, y
            labels, lim, where = (r"$x$ [fm]", r"$y$ [fm]"), dict(xlim=(-10, 10), ylim=(-10, 10)), r"$\eta_s = 0$"
            aspect = "equal"
        else:
            sl, ext, X, Y = "_y0", [x[0], x[-1], eta[0], eta[-1]], x, eta
            labels, lim, where = (r"$x$ [fm]", r"$\eta_s$"), dict(xlim=(-9, 9), ylim=(-3.5, 3.5)), r"$y = 0$"
            aspect = "auto"
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), layout="constrained")
        panels = []
        for ax, q, cmap, vmin, vmax, label in (
                (axs[0], "T", "inferno", a.tmin, Tmax, r"$T$ [GeV]"),
                (axs[1], "muB", "viridis", 0.0, muBmax, r"$\mu_B$ [GeV]")):
            norm = Normalize(vmin, vmax)
            im = ax.imshow(np.zeros((2, 2, 4)), origin="lower", extent=ext, aspect=aspect,
                           interpolation="bilinear")
            cb = fig.colorbar(ScalarMappable(norm, cmap), cax=ax.inset_axes([1.03, 0, 0.045, 1]), label=label)
            cb.ax.yaxis.set_major_locator(MultipleLocator(0.05 if q == "T" else 0.1))
            cb.ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f" if q == "T" else "%.1f"))
            cb.ax.tick_params(direction="in", width=0.8)
            cb.outline.set_linewidth(0.8)
            ax.set(xlabel=labels[0], ylabel=labels[1], **lim)
            ax.minorticks_on()
            panels.append((ax, q, cmap, norm, im))
        axs[0].text(0.04, 0.96, r"Au+Au, $\sqrt{s_{NN}} = 19.6$ GeV", transform=axs[0].transAxes,
                    ha="left", va="top")
        axs[0].text(0.04, 0.04, where, transform=axs[0].transAxes, ha="left", va="bottom")
        clock = axs[1].text(0.04, 0.96, "", transform=axs[1].transAxes, ha="left", va="top")
        files = []
        for n, t in enumerate(times):
            e = field("e" + sl, t)
            for ax, q, cmap, norm, im in panels:
                im.set_data(rgba(field(q + sl, t), e, cmap, norm))
                for c in ax.collections[:]:
                    c.remove()
                if e.max() > E_FREEZEOUT:
                    ax.contour(X, Y, e, [E_FREEZEOUT], colors="0.1", linewidths=0.8)
            clock.set_text(rf"$\tau = {t:.2f}$ fm/$c$")
            f = os.path.join(a.moviedir, f"{kind}_{n:04d}.png")
            fig.savefig(f, dpi=a.dpi)
            files.append(f)
        plt.close(fig)
        return files

    for kind in ("transverse", "longitudinal"):
        files = frames(kind)
        pattern = os.path.join(a.moviedir, kind + "_%04d.png")
        mp4, gif = (os.path.join(a.moviedir, kind + s) for s in (".mp4", ".gif"))
        hold = f"tpad=stop_mode=clone:stop_duration={a.hold}"
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", pattern,
                        "-vf", f"{hold},scale=trunc(iw/2)*2:trunc(ih/2)*2", "-c:v", "libx264",
                        "-pix_fmt", "yuv420p", "-crf", "20", mp4], check=True)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", pattern,
                        "-vf", f"fps={a.fps/a.gif_step},{hold},scale={a.gif_width}:-1:flags=lanczos,"
                        "split[s0][s1];[s0]palettegen=max_colors=128[p];[s1][p]paletteuse=dither=bayer",
                        gif], check=True)
        poster = os.path.join(a.moviedir, kind + "_poster.png")
        os.replace(files[poster_frame], poster)
        for f in files:
            if os.path.exists(f):
                os.remove(f)
        print(mp4, gif, poster)


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
sub = ap.add_subparsers(dest="cmd", required=True)
p = sub.add_parser("extract")
p.add_argument("output")
p.add_argument("npz")
p.add_argument("--tmax", type=float, default=np.inf, help="last snapshot time [fm/c]")
p = sub.add_parser("render")
p.add_argument("npz")
p.add_argument("moviedir")
p.add_argument("--fps", type=int, default=24)
p.add_argument("--dpi", type=int, default=250, help="7.0 in canvas -> 1750 px wide")
p.add_argument("--sub", type=int, default=4, help="frames per snapshot interval")
p.add_argument("--sub-early", type=int, default=8, help="frames per snapshot interval before --slow-until")
p.add_argument("--slow-until", type=float, default=3.5, help="tau [fm/c] up to which the movie is slowed")
p.add_argument("--tmin", type=float, default=0.1, help="lower end of the T colour scale [GeV]")
p.add_argument("--hold", type=float, default=2.0, help="seconds to hold the last frame")
p.add_argument("--gif-width", type=int, default=480)
p.add_argument("--gif-step", type=int, default=2, help="GIF keeps every n-th frame")
p.add_argument("--poster-tau", type=float, default=2.5, help="tau of the poster frame [fm/c]")
a = ap.parse_args()
extract(a) if a.cmd == "extract" else render(a)
