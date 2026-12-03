# Baryon transport coefficients of a holographic model

Baryon conductivity and diffusion constant of the holographic (Einstein-Maxwell-dilaton) model of
R. Rougemont, J. Noronha and J. Noronha-Hostler, Phys. Rev. Lett. 115, 202301 (2015).
They are used only with `kappaType = 1` (`kappa_B = sigma_B T`, `D_B`); the default kinetic-theory
`kappa_B` (`kappaType = 0`) needs no table.

| File | Grid | Columns |
|---|---|---|
| `BaryonDiffData.dat` | $T = 100$–$420$ MeV, $\mu_B = 0$–$400$ MeV, steps of 1 MeV ($321 \times 401$ rows) | $T$ [MeV], $\mu_B$ [MeV], $\chi_2^B/T^2$, $\sigma_B/T$, $T D_B$ |
| `sigmaB.dat` | $T = 100$–$450$ MeV, $\mu_B = 0$–$400$ MeV, steps of 5 MeV | $T$ [MeV], $\mu_B$ [MeV], $\sigma_B$ [MeV] |

`BaryonDiffData.dat` is read by `getBaryonDiffusionCoefficientTable()` in
`src/TransportCoefficients.cpp` (path relative to the repository root). Outside the table the code
uses the values on its boundary. `sigmaB.dat` is not read by the code; it is kept for reference (on the
common grid it agrees with $T \times (\sigma_B/T)$ of `BaryonDiffData.dat` to its 6 printed digits).
