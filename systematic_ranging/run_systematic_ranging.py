"""Run the systematic-ranging (rho, rho_dot) scan for the first tracklet (4 obs) and first two tracklets (7 obs).

python run_systematic_ranging.py [--sigma 0.5] [--nrho 160] [--nrhod 160] [--subsets 4 7]
Writes sr_n{N}_sig{sigma}.npz (cached) and observed-attributable JSON.
"""
import argparse, json, os, time
import numpy as np
import sr_core as S

def prepare(obs, n, sigma_override=None):
    S.load_kernels()
    sub = obs.iloc[:n].reset_index(drop=True)
    sig_as = sub.sigma_arcsec.values.copy() if sigma_override is None else np.full(n, sigma_override)
    tk, robs, stations = S.build_observer_data(sub)
    utc0 = S.mean_utc(sub)
    t0, robs0, vobs0 = S.observer_at(sub.station[0], utc0, stations)
    a = np.radians(sub.ra_deg.values); d = np.radians(sub.dec_deg.values)
    sig = sig_as * S.ARCSEC
    A_obs, cov, chi2, dof, resid, _ = S.linear_attributable(tk, a, d, sig, t0, a[0], d[0])
    T0, T1 = t0 - 4.6, t0 + 4.6
    C, CV = S.build_ephemeris(T0, T1)
    return dict(sub=sub, tk=tk, robs=robs, utc0=utc0, t0=t0, robs0=robs0, vobs0=vobs0, a=a, d=d, sig=sig,
                A_obs=A_obs, cov=cov, chi2=chi2, dof=dof, resid=resid, T0=T0, T1=T1, C=C, CV=CV, w=np.repeat(1 / sig**2, 2))

def scan(P, rho, rhod, rtol=1e-13, atol=1e-15, maxit=15, tol=1e-4, horizon=2.0, horizon_sym=4.0, do_impact=True):
    return S.scan_grid(rho, rhod, P["A_obs"], S.FD_STEP, P["tk"], P["robs"], P["a"], P["d"], P["w"], P["robs0"], P["vobs0"],
                       P["t0"], P["C"], P["CV"], S.GM, P["T0"], P["T1"], rtol, atol, maxit, tol, horizon, horizon_sym, do_impact)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sigma", type=float, default=None, help="override sigma [arcsec] for all obs (default: 0.5 for G96)")
    ap.add_argument("--nrho", type=int, default=160); ap.add_argument("--nrhod", type=int, default=160)
    ap.add_argument("--rho-range", type=float, nargs=2, default=[1e-3, 0.7])
    ap.add_argument("--rhod-range", type=float, nargs=2, default=[-0.02, 0.03])
    ap.add_argument("--subsets", type=int, nargs="+", default=[4, 7])
    a = ap.parse_args()
    obs = S.read_obs()
    rho = np.geomspace(*a.rho_range, a.nrho); rhod = np.linspace(*a.rhod_range, a.nrhod)
    sigtag = "default" if a.sigma is None else f"{a.sigma:g}"
    for n in a.subsets:
        P = prepare(obs, n, a.sigma)
        t = time.time()
        Q, A, cov, ok, it, E, dmin, tmin, dsym = scan(P, rho, rhod)
        print(f"n={n}: scan {a.nrho}x{a.nrhod} in {time.time()-t:.1f}s; converged {ok.mean()*100:.2f}%; "
              f"min Q={np.nanmin(Q):.3f} (sqrt={np.sqrt(np.nanmin(Q)):.3f}, sqrt(Q/m)={np.sqrt(np.nanmin(Q)/(2*n)):.3f})")
        np.savez_compressed(f"sr_n{n}_sig{sigtag}.npz", rho=rho, rhod=rhod, Q=Q, A=A, cov=cov, converged=ok, iters=it, E=E,
                            dmin=dmin, tmin=tmin, dmin_sym=dsym, t0=P["t0"], m=2 * n, A_obs=P["A_obs"], R_EARTH_AU=S.R_EARTH_AU)

if __name__ == "__main__":
    main()
