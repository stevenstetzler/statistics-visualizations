# Systematic ranging for 2008 TC3 (reproduction of Fig. 2, Farnocchia, Chesley & Micheli 2015)

Reproduces the normalized astrometric RMS maps in (rho, rho_dot) for the first tracklet (4 obs, 43.2 min) and first two
tracklets (7 obs, 99.4 min), 0.5" weights.

Web write-up: open `index.html` (needs an HTTP server, e.g. `python -m http.server` from the repo root, because it loads ES modules and the KaTeX files in `../dof/vendor`). `export_web_data.py` regenerates `data.js` from the cached grids.

## Files
| File | Purpose |
|---|---|
| `fetch_obs.py` | MPC `get-obs` + `obscodes` -> `obs_2008TC3.csv`, `stations.json` |
| `sr_core.py` | DE440s observer/perturbers, numba DP5(4) N-body integrator, observation model, Gauss-Newton, grid scan |
| `run_systematic_ranging.py` | 200x200 grid scan, cached to `sr_n{N}_sig{...}.npz` (`--sigma 1.0` for the 1" run) |
| `report_tables.py` | observation table + attributables/covariances (`tables_output.txt`, `attributables.json`) |
| `make_figures.py` | `sky_track.png`, `rms_*.png`, `fig2_paper_style_*.png` |
| `checks.py` | validation checks (below) |

Setup: `pip install astropy spiceypy numba scipy matplotlib pandas requests`; download `de440s.bsp` and `naif0012.tls`
(`naif_leap.tls` is committed) from NAIF (`de440s.bsp`, 32 MB, is git-ignored). Run order: `fetch_obs.py`, `run_systematic_ranging.py`, `report_tables.py`, `make_figures.py`.

## Figures
* `sky_track.png` - observed alpha/delta vs time, linear fits (4-obs and 7-obs) and magnified residuals.
* `rms_first_tracklet.png`, `rms_two_tracklets.png` - RMS maps, **sqrt(Q/m)** convention (matches paper). `*_sqrtQ.png`: sqrt(Q) convention.
* `fig2_paper_style_sigdefault.png` - two panels, contours only, like paper Fig. 2. `*_sigma1*.png`, `fig2_paper_style_sig1*.png` - 1.0" weights.

## Choices
* **Observations**: 7 G96 observations (Kowalski, Mt. Lemmon), sorted by time. The earliest 4 span 43.24 min and the 7 span 99.36 min, matching the paper.
  The 7 earliest observations overall include station 854 (obs 7 in time order), which is **excluded**; the 7 G96 obs give the paper's 99 min.
* sigma = 0.5" (G96, Table 1; other stations would be 1.0", none used); diagonal W; `--sigma` overrides.
* t0 = mean observation time of each subset, reference direction = first obs; observed attributable from a weighted straight-line fit (`tables_output.txt`).
  Linear-fit chi2: 14.2 (4 dof, 4 obs), 1007 (10 dof, 7 obs); the sky curvature is large for the 7-obs arc (residuals up to ~8").
* Ephemeris DE440s (spiceypy); UTC->TDB with the NAIF leap-second kernel; station position from MPC parallax constants and astropy GCRS rotation (UT1 from bundled IERS data).
  Perturbers Sun, Earth, Moon and the Jupiter barycentre, interpolated by degree-48 Chebyshev fits (error 1e-14 au). No relativity, no non-gravitational forces, no aberration.
* Integrator: own adaptive Dormand-Prince 5(4) in numba, rtol 1e-13, atol 1e-15 au (not DOP853; checked against `solve_ivp` DOP853, see below).
  The state is propagated to the reception times and the light-time shift is applied with a 2nd-order Taylor expansion (4 passes); the truncation is < 1e-13 au.
* Gauss-Newton with central finite differences (steps 1e-7 rad, 1e-6 rad/d), step-halving safeguard, warm start along rho_dot, retry from the observed attributable, convergence flagged (hatched in the maps).
* Grid: rho = 1e-3 .. 0.7 au (200 log-spaced), rho_dot = -0.02 .. 0.03 au/d (200 linear); plotted over rho 1e-3..0.5, rho_dot -0.015..0.027 as in the paper.
* Parabolic curve: E = 0 at the converged A_ij (helio energy of the Step-3 state, Sun state from DE440s).
* Grazing curve (red dash-dot): N-body propagation of the converged orbit **forward 2 d**, minimum geocentric distance = 6378 km.

## Which RMS convention?
**sqrt(Q/m) matches Fig. 2**; the paper's "square root of Q" evidently includes the 1/m normalisation. With plain sqrt(Q) the minimum is 0.49 (4 obs) / 0.99 (7 obs) and the
0.5 contour all but vanishes in the left panel, whereas sqrt(Q/m) (minimum 0.17 / 0.27) reproduces the closed 0.5 loop, the 1-3-5-10 contours, the valley location
(rho ~ 3-4e-3 au, rho_dot ~ -3e-3 au/d) and the narrow 2-tracklet valley rising towards rho_dot ~ 0.025.

## Checks (`checks.py`)
1. Round trip at t0: 8e-13 rad. 2. Jacobian change for step x0.1 / x10: <= 1e-6 (relative). 3. Integrator vs DOP853: <= 3e-4 arcsec at the target distance (1.5 d propagation).
4. RMS floor: minima are *below* the noise expectation (sqrt(Q) 0.49 vs 2 for 4 obs; 0.99 vs 3.2 for 7 obs) - the data scatter is about 0.2-0.3", smaller than the 0.5" weights, so
   the floor check passes (nothing too large => no gross model error), but it is not a sharp test.
5. Valley shape: first tracklet - wide valley spanning impacting and non-impacting orbits; two tracklets - much narrower, centred on the impact side. Both as expected.
6. Sensitivity: with 1.0" weights the region with sqrt(Q/m) < 2 grows from 287 to 3253 grid cells for 7 obs (28334 -> 32397 for 4 obs).

## Crude impact probability (Step 6; uniform prior, rho Jacobian, E < 0 only, impact = forward 2-d point-mass min distance < 6378 km)
| | this work (0.5") | paper Table 2 | this work (1.0") |
|---|---|---|---|
| 4 obs | 2.2e-2 | 4.4e-2 | 2.0e-3 |
| 7 obs | 0.998 | 1.0 | 0.87 |

The factor ~2 on the 4-obs case is plausibly down to the impact criterion/horizon, grid bounds and the thin non-impact band described below.

## Mismatches with the paper / caveats
* **Grazing-impact curve.** The paper's dash-dotted line is a clean vertical curve at rho ~ 5-6e-3 au for all rho_dot, including positive rho_dot where the object recedes and cannot hit the Earth in the future.
  The requested forward-2-day criterion therefore gives (a) a horizontal edge near rho_dot ~ -0.002 (objects arriving after 2 d are not counted) and nothing for rho_dot > 0, and
  (b) a small closed loop near rho ~ 2.5e-3, rho_dot ~ -0.004: there the point-mass perigee distance peaks at ~6650 km, 4% above 6378 km, a thin "graze but miss" band (sensitive to the Earth radius used).
  I therefore also draw (blue dotted) the closest approach within +/-4 d (past or future), which gives the paper's vertical curve at rho ~ 6e-3. The paper's exact definition is not stated; this is my inference.
* Not converged: 268 of 40000 grid points for 7 obs (0.5") at rho ~ 1e-3, rho_dot > 0.017 (RMS > 100), hatched, not plotted.
* The two-tracklet RMS minimum is at (rho, rho_dot) = (3.3e-3 au, -3.4e-3 au/d), about 4.9e5 km, i.e. a distance of the order expected for an object that struck the Earth ~20 h after discovery.
* Contour shapes were compared with the paper figure by eye only (no digitised data).

## Why one tracklet constrains (rho, rho_dot): `curvature_demo.py`, `curvature_demo.png`, `curvature_demo.txt`
First tracklet only (4 obs, 0.5"). The weighted quadratic fit of the data gives curvature x = +13.6 +/- 4.3, y = -8.6 +/- 4.3 arcsec/h^2
(a straight line, i.e. rho -> infinity, would cost Q = 13.8 from curvature alone). Models at several (rho, rho_dot) each refit their own attributable;
almost all of their Q is the curvature mismatch (Q_quad column), the remaining 2 dof contribute < 0.7. The information is real but modest, which is why the valley is broad.

### Curvature split: `curvature_components.py`, `curvature_components.png`, `curvature_components.txt`
Sky curvature = [(a_obj - a_obs)_perp - 2 rho_dot n'] / rho. The observer-minus-object term is dominated by Earth's rotation (diurnal, A1);
Earth's gravity on the object and the Sun/Moon/Jupiter-minus-Earth-orbital remainder are < 1 arcsec/h^2. The analytic sum agrees with the numerically measured curvature to ~0.5 arcsec/h^2.
Which observations enter the fit: always the raw RA/Dec of each observation (4, or 7 for two tracklets), never the straight-line attributable (only the starting guess).

### Two-tracklet case (`python curvature_demo.py 7`, `python curvature_components.py 7`)
Outputs `*_two_tracklets.png/.txt`, plus `curvature_timeseries[_two_tracklets].png`. The same split is tested pointwise in time: the analytic A + B + G agrees with the numerical
second derivative of the model's predicted track to 0.01-0.03 arcsec/h^2 across the arc (4 and 7 obs). With 7 obs the data curvature is x = +20.7 +/- 0.7, y = -9.8 +/- 0.7 arcsec/h^2
(6x tighter than 4 obs) and the x-curvature of the best-fit model changes from +3 to +38 arcsec/h^2 over the arc (the diurnal term follows the Earth's rotation), so the data also constrain a
time-varying (non-quadratic) part: Q_cubic is large for models whose mean curvature matches but whose time dependence differs (`curvature_demo_two_tracklets.txt`).
