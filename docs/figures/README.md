# Figures and movies

| file | made by |
|---|---|
| `model_data_AuAu19.6_0-10.png` | `make_model_data_figure.py` |
| `evolution_transverse.gif`, `evolution_longitudinal.gif` | `mc_glauber_event.py`, a BEShydro run, then `make_evolution_movie.py` |

## Model-data figure

`make_model_data_figure.py` reads the iS3D+UrQMD output of the BES_framework Au+Au 19.6 GeV 0–10 % run,
the measurements in the `data/` folder of
[bes-hydro-calibration](https://github.com/LipeiDu/bes-hydro-calibration) (PHOBOS $dN_\mathrm{ch}/d\eta$,
STAR midrapidity yields) and `data/star_spectra_AuAu19.6_0-10.csv`.

`data/star_spectra_AuAu19.6_0-10.csv`: STAR $\pi^+$, $K^+$, $p$, $\bar p$ spectra at $|y| < 0.1$ in
Au+Au at 19.6 GeV (STAR, Phys. Rev. C 96, 044904 (2017), [arXiv:1701.07065](https://arxiv.org/abs/1701.07065),
HEPData ins1510593). 0–10 % is the bin-by-bin average of the published 0–5 % and 5–10 % spectra;
statistical errors are averaged in quadrature, systematic errors linearly (treated as correlated), and
the column `error_stat_sys` is their quadrature sum.

## Evolution movies

```bash
python3 mc_glauber_event.py glauber --b 3.0 --seed 7         # T_A, T_B of one lumpy event
# BEShydro with initialConditionType = 17, thicknessFileA/B = glauber/TA.dat, TB.dat,
# outputVariables = ["e", "muBT"], snapshots every 0.25 fm/c
python3 make_evolution_movie.py extract <output-dir> slices.npz
python3 make_evolution_movie.py render slices.npz movies --gif-width 640 --gif-step 3
```

The README GIFs come from this recipe with seed 7 (N_part = 323), baryon diffusion off, the settings
of `runs/AuAu19.6/template` in BES_framework otherwise, on a 131 x 131 x 129 grid
($\Delta x = 0.2$ fm, $\Delta\eta_s = 0.078$). `render` also writes MP4s and poster frames.
