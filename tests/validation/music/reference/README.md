# Reference data for the `music` validation test

(1+1)D longitudinal expansion with baryon diffusion only, compared with MUSIC
(see [docs/validation.md](../../../../docs/validation.md)).

| File | Content |
|---|---|
| `musictest.dat` | initial profile, read by `initialConditionType = 14` |
| `e_baryon_init.dat`, `rhoB_baryon_init.dat` | MUSIC initial $e(\eta_s)$, $n_B(\eta_s)$ |
| `e_baryon_t{2,5,10,20}.dat`, `rhoB_baryon_t{2,5,10,20}.dat` | MUSIC results at $\tau = 2, 5, 10, 20$ fm |
| `music_input` | MUSIC input file used to produce them |

MUSIC solves $\Delta^{\mu\nu} D n_\nu = -\frac{1}{\tau_n}\left(n^\mu - \kappa_B \nabla^\mu \frac{\mu_B}{T}\right)$
without second-order non-linear terms, with $\kappa_B = 0.2\, n_B/\mu_B$, $\tau_n = 0.2/T$, and no
shear or bulk viscosity; BEShydro is run with the same settings (`kappaType = 4`, $C_B = 0.2$,
$\delta_{nn} = \lambda_{nn} = 0$).
