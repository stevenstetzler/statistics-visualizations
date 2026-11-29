"""Print the observation table and observed attributables (+covariances) for both subsets; write attributables.json."""
import json
import numpy as np, pandas as pd
import sr_core as S
from run_systematic_ranging import prepare

S.load_kernels(); obs = S.read_obs()
pd.set_option("display.width", 200)
tab = obs.copy()
tab["t_min"] = (S.utc_to_tdb_days(obs.utc) - S.utc_to_tdb_days(obs.utc)[0]) * 1440
print("OBSERVATIONS (UTC; RA/Dec J2000 deg; t_min = minutes since first obs)")
print(tab[["utc", "ra_deg", "dec_deg", "station", "sigma_arcsec", "trkid", "t_min"]].to_string(float_format=lambda x: f"{x:.5f}"))
print()
out = {}
for n, name in [(4, "first tracklet"), (7, "first two tracklets")]:
    P = prepare(obs, n)
    A, cov = P["A_obs"], P["cov"]
    deg, dpd = 180 / np.pi, 180 / np.pi
    print(f"=== {name}: N={n} obs, span {(P['tk'][-1]-P['tk'][0])*1440:.2f} min, t0 = mean obs time = {P['utc0']} UTC, "
          f"ref direction = first obs, sigma={P['sub'].sigma_arcsec.iloc[0]}\"")
    print(f"  alpha     = {A[0]*deg:.6f} deg    +/- {np.sqrt(cov[0,0])*deg*3600:.3f} arcsec (on-sky: x cos(dec))")
    print(f"  delta     = {A[1]*deg:.6f} deg    +/- {np.sqrt(cov[1,1])*deg*3600:.3f} arcsec")
    print(f"  alpha_dot = {A[2]*dpd:.5f} deg/day = {A[2]*dpd*3600/1440:.5f} arcsec/min  +/- {np.sqrt(cov[2,2])*dpd:.5f} deg/day")
    print(f"  delta_dot = {A[3]*dpd:.5f} deg/day = {A[3]*dpd*3600/1440:.5f} arcsec/min  +/- {np.sqrt(cov[3,3])*dpd:.5f} deg/day")
    unit = np.diag([deg, deg, dpd, dpd]); covd = unit @ cov @ unit
    print("  covariance (alpha[deg], delta[deg], alpha_dot[deg/d], delta_dot[deg/d]):")
    print(np.array2string(covd, formatter={"float_kind": lambda x: f"{x: .3e}"}))
    sd = np.sqrt(np.diag(cov)); print("  correlation:\n" + np.array2string(cov / np.outer(sd, sd), precision=3))
    print(f"  chi2 = {P['chi2']:.3f} with 2N-4 = {P['dof']} dof; residuals [arcsec] (dx=dalpha*cos(dec), ddelta):")
    print(np.array2string(P["resid"], precision=3))
    print()
    out[name] = dict(N=n, t0_utc=P["utc0"], alpha_deg=A[0]*deg, delta_deg=A[1]*deg, alpha_dot_deg_per_day=A[2]*dpd,
                     delta_dot_deg_per_day=A[3]*dpd, cov_deg_degperday=covd.tolist(), chi2=P["chi2"], dof=P["dof"])
json.dump(out, open("attributables.json", "w"), indent=1)
