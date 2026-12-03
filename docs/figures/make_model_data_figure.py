"""Model-data figure of the README: Au+Au 19.6 GeV, 0-10 %, BEShydro+iS3D+UrQMD against PHOBOS dN_ch/deta,
STAR midrapidity yields and STAR pT spectra.

    python3 make_model_data_figure.py <particlization-dir> <bes-hydro-calibration>/data \
        data/star_spectra_AuAu19.6_0-10.csv model_data_AuAu19.6_0-10.png

<particlization-dir> is the iS3D+UrQMD output of the BES_framework run (completion.json, pooled/ and
star_analysis/). <bes-hydro-calibration>/data is the data folder of
https://github.com/LipeiDu/bes-hydro-calibration. data/star_spectra_AuAu19.6_0-10.csv: see README.md here.
"""
import sys, os, json, csv
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
run, cal, spec_csv, out = sys.argv[1:5]
comp = json.load(open(os.path.join(run, "completion.json"))); star = comp["star_midrapidity"]; choice = star["feed_down_choice"]
MODEL, DATA = "#1f6fb4", "black"
mlabel = "BEShydro+iS3D+UrQMD"
plt.rcParams.update({"font.size": 11})
fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.8))

# (a) charged hadrons
d = np.loadtxt(os.path.join(run, "pooled/analysis/results/particle_9999_dNdeta_pT_0.01_10.dat"))
ax[0].fill_between(d[:, 0], d[:, 1] - d[:, 2], d[:, 1] + d[:, 2], color=MODEL, alpha=0.3, lw=0)
ax[0].plot(d[:, 0], d[:, 1], color=MODEL, label=mlabel + ", 0-10%")
ph = [r for r in csv.DictReader(open(os.path.join(cal, "charged_measurements.csv"))) if r["energy_GeV"] == "19.6"]
ax[0].errorbar([float(r["eta"]) for r in ph], [float(r["dNch_deta"]) for r in ph],
               [[float(r["error_low"]) for r in ph], [float(r["error_high"]) for r in ph]],
               fmt="s", ms=4, mfc="none", color=DATA, lw=0.8, label="PHOBOS, " + ph[0]["centrality"].replace("–", "-"))
ax[0].set_xlim(-5.5, 5.5); ax[0].set_ylim(0, None); ax[0].set_xlabel(r"$\eta$"); ax[0].set_ylabel(r"$dN_\mathrm{ch}/d\eta$")
ax[0].legend(fontsize=9, loc="lower center"); ax[0].set_title("charged hadrons", fontsize=11)

# (b) midrapidity yields; STAR 0-10% = mean of the published 0-5% and 5-10% values
nat = {}
for r in csv.DictReader(open(os.path.join(cal, "hadron_native_measurements.csv"))):
    if r["energy_GeV"] == "19.6" and r["observable"] == "yield":
        nat.setdefault(r["species"], {})[r["centrality"]] = (float(r["value"]), float(r["error"]))
def star10(s):
    a, b = nat[s]["00_05"], nat[s]["05_10"]; return 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])
sd = {s: star10(s) for s in ["pi+", "K+", "p", "pbar"]}
sd["net_proton"] = (sd["p"][0] - sd["pbar"][0], np.hypot(sd["p"][1], sd["pbar"][1]))
for r in csv.DictReader(open(os.path.join(cal, "hadron_measurements.csv"))):   # published combined net-p, if present
    if r["energy_GeV"] == "19.6" and r["panel_centrality"] == "00_10" and r["observable"] == "yield" and r["species"] == "netp":
        sd["net_proton"] = (float(r["value"]), float(r["error"]))
species = ["pi+", "K+", "p", "pbar", "net_proton"]
lab = {"pi+": r"$\pi^+$", "K+": r"$K^+$", "p": r"$p$", "pbar": r"$\bar p$", "net_proton": r"net-$p$"}
def model_yield(s):
    v = star["passes"][choice[s]]["spectra"]["species"][s]["dN_dy"]
    if s == "net_proton": return v, np.hypot(model_err("p"), model_err("pbar"))
    return v, model_err(s)
def model_err(s):
    pdg = {"pi+": 211, "K+": 321, "p": 2212, "pbar": -2212}[s]; sign = "-" if pdg < 0 else ""
    return np.loadtxt(os.path.join(run, "star_analysis", choice[s], "results", f"particle_{sign}{abs(pdg)}_vndata_y_-0.1_0.1_pT_0_8.dat"))[0, 2]
x = np.arange(len(species))
mv = [model_yield(s) for s in species]
ax[1].errorbar(x - 0.1, [m[0] for m in mv], [m[1] for m in mv], fmt="o", color=MODEL, label=mlabel)
ax[1].errorbar(x + 0.1, [sd[s][0] for s in species], [sd[s][1] for s in species], fmt="s", mfc="none", color=DATA, label="STAR")
ax[1].set_xticks(x, [lab[s] for s in species]); ax[1].set_yscale("log"); ax[1].set_xlim(-0.5, len(species) - 0.5)
ax[1].set_ylabel(r"$dN/dy$, $|y|<0.1$"); ax[1].legend(fontsize=9); ax[1].set_title("midrapidity yields, 0-10%", fontsize=11)

# (c) pT spectra, scaled apart
rows = list(csv.DictReader(open(spec_csv)))
fac = {"pi+": 1000, "K+": 100, "p": 1, "pbar": 0.1}
ftxt = {1000: r"$\times 1000$", 100: r"$\times 100$", 1: r"$\times 1$", 0.1: r"$\times 0.1$"}
cols = {"pi+": "C0", "K+": "C1", "p": "C2", "pbar": "C3"}
for s in fac:
    pdg = {"pi+": 211, "K+": 321, "p": 2212, "pbar": -2212}[s]; sign = "-" if pdg < 0 else ""
    m = np.loadtxt(os.path.join(run, "star_analysis", choice[s], "results", f"particle_{sign}{abs(pdg)}_vndata_diff_y_-0.1_0.1_pT_0_8.dat"))
    pt, v, e = m[:, 0], m[:, 2], m[:, 3]
    # merge pairs of 0.1 GeV bins above 1 GeV to steady the sparse tail
    lo = pt < 1.0; P, V, E = list(pt[lo]), list(v[lo]), list(e[lo])
    hi = np.where(~lo & (pt < 2.4))[0]
    for i in range(0, len(hi) - 1, 2):
        j = hi[i:i + 2]; w = pt[j]
        P.append(w.mean()); V.append((v[j] * w).sum() / w.sum()); E.append(np.sqrt(((e[j] * w) ** 2).sum()) / w.sum())
    P, V, E = map(np.array, (P, V, E)); k = (V > 0) & (P < 2.1)
    f = fac[s]
    ax[2].fill_between(P[k], f * (V - E)[k], f * (V + E)[k], color=cols[s], alpha=0.3, lw=0)
    ax[2].plot(P[k], f * V[k], color=cols[s], lw=1.3, label=f"{lab[s]} {ftxt[f]}")
    r = [q for q in rows if q["species"] == s]
    lo_, hi_ = np.array([float(q["pT_low"]) for q in r]), np.array([float(q["pT_high"]) for q in r])
    ax[2].errorbar(0.5 * (lo_ + hi_), f * np.array([float(q["d2N_2pi_pT_dpT_dy"]) for q in r]),
                   f * np.array([float(q["error_stat_sys"]) for q in r]), fmt="s", ms=3, mfc="none", color=DATA, lw=0.7)
ax[2].plot([], [], "s", ms=3, mfc="none", color=DATA, label="STAR")
ax[2].set_yscale("log"); ax[2].set_xlim(0, 2.1); ax[2].set_xlabel(r"$p_T$ [GeV]")
ax[2].set_ylabel(r"$\frac{1}{2\pi p_T}\frac{d^2N}{dp_T\,dy}$ [GeV$^{-2}$]")
ax[2].legend(fontsize=9, ncol=1, loc="upper right"); ax[2].set_title(r"$p_T$ spectra, $|y|<0.1$, 0-10%", fontsize=11)
fig.suptitle(r"Au+Au $\sqrt{s_{NN}}$ = 19.6 GeV", fontsize=12)
fig.tight_layout(); fig.savefig(out, dpi=130)
for s in species: print(s, "model %.2f +- %.2f" % mv[species.index(s)], "STAR %.2f +- %.2f" % sd[s])
