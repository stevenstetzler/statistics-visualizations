"""Split the model sky-curvature into its physical terms (python curvature_components.py [N], N = 4 or 7).

Topocentric vector r = rho n.  r'' = a_ast - a_obs = rho'' n + 2 rho' n' + rho n''  =>
    n''_perp = [ (a_ast - a_obs)_perp - 2 rho_dot n' ] / rho
Term A: (a_ast - a_obs)_perp / rho  (observer minus object), sub-split:
    A1 Earth rotation (station centripetal), A2 Earth's gravity on the object,
    A3 remainder (Sun/Jupiter/Moon on object minus Earth's barycentric acceleration: tidal-type)
Term B: -2 rho_dot n' / rho  (range-rate term; n' = sky velocity)
Term G: coordinate term from using (alpha cos d, delta) rather than a great-circle plane.
Curvature c2 = (1/2) d^2(position)/dt^2 in arcsec/hour^2.

Checks: (1) analytic sum at the mean epoch vs the numerically fitted quadratic coefficient;
        (2) analytic terms vs the numerical second derivative of the model's predicted track at several times
            across the arc (this tests the split pointwise and shows how A and B change with time).
"""
import sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spiceypy as sp
from astropy.time import Time, TimeDelta
from astropy.coordinates import EarthLocation
import astropy.units as u
import sr_core as S
from run_systematic_ranging import prepare

N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
SUF = "" if N == 4 else "_two_tracklets"
obs = S.read_obs(); P = prepare(obs, N)
d = np.load(f"sr_n{N}_sigdefault.npz"); rho, rhod, Q = d["rho"], d["rhod"], d["Q"]
stations = S.json.load(open(S.os.path.join(S.HERE, "stations.json")))
t0 = P["t0"]; C = P["C"]; T0, T1 = P["T0"], P["T1"]
CONV = 206265.0 / 24.0**2 * 0.5            # rad/day^2 -> (1/2) arcsec/hour^2
sig = P["sub"].sigma_arcsec.iloc[0]
s = stations["G96"]; lon = np.radians(float(s["longitude"])); re = 6378.1366
loc = EarthLocation.from_geocentric(*(np.array([float(s["rhocosphi"]) * np.cos(lon), float(s["rhocosphi"]) * np.sin(lon), float(s["rhosinphi"])]) * re * u.km))
H = 300.0

def observer_acc(t, utc):
    """(a_Earth_barycentric, a_rotation) [au/d^2] at TDB day t / UTC string, by central differences."""
    sv = lambda tt: np.array(sp.spkez(399, tt, "J2000", "NONE", 0)[0][3:])
    a_E = (sv(t * 86400 + H) - sv(t * 86400 - H)) / (2 * H) * 86400**2 / S.AU_KM
    tm = Time(utc, scale="utc")
    vp = loc.get_gcrs_posvel(tm + TimeDelta(H, format="sec"))[1].xyz.to(u.km / u.s).value
    vm = loc.get_gcrs_posvel(tm - TimeDelta(H, format="sec"))[1].xyz.to(u.km / u.s).value
    return a_E, (vp - vm) / (2 * H) * 86400**2 / S.AU_KM

def terms(y, ts_, t_obs, utc, rh, rd, adot, ddot, a_, d_):
    """Curvature terms (arcsec/h^2) for state y at emission time ts_, observed at t_obs. x and y."""
    ca, sa, cd, sd = np.cos(a_), np.sin(a_), np.cos(d_), np.sin(d_)
    ea = np.array([-sa, ca, 0.0]); ed = np.array([-sd * ca, -sd * sa, cd])
    a_E, a_rot = observer_acc(t_obs, utc)
    ab = {}
    for k, nid in enumerate(["Sun", "Earth", "Moon", "Jup"]):
        dr = y[:3] - S.body_pos(C, k, ts_, T0, T1); ab[nid] = -S.GM[k] * dr / np.linalg.norm(dr) ** 3
    out = {}
    for ax, e in (("x", ea), ("y", ed)):
        A1 = -(a_rot @ e) / rh; A2 = (ab["Earth"] @ e) / rh; A3 = ((ab["Sun"] + ab["Moon"] + ab["Jup"] - a_E) @ e) / rh
        B = -2 * rd * ((adot * cd) if ax == "x" else ddot) / rh
        G = 2 * adot * ddot * sd if ax == "x" else -adot**2 * sd * cd
        out[ax] = dict(A1=A1 * CONV, A2=A2 * CONV, A3=A3 * CONV, A=(A1 + A2 + A3) * CONV, B=B * CONV, G=G * CONV, total=(A1 + A2 + A3 + B + G) * CONV)
    return out

def components(i, j):                      # at the mean epoch t0 (state at t0 - rho/c)
    A = d["A"][i, j]; y, ts = S.attributable_to_state(A, rho[i], rhod[j], P["robs0"], P["vobs0"], t0)
    return terms(y, ts, t0, P["utc0"], rho[i], rhod[j], A[2], A[3], A[0], A[1])

# data curvature (weighted quadratic fit of the raw observations)
tk = P["tk"]; th = (tk - t0) * 24; M = np.vander(th, 3, increasing=True); Cov = np.linalg.inv(M.T @ M / sig**2)
A_ref = P["A_obs"]; dref = P["d"][0]
xo = ((P["a"] - (A_ref[0] + A_ref[2] * (tk - t0)) + np.pi) % (2 * np.pi) - np.pi) * np.cos(dref) / S.ARCSEC
yo = (P["d"] - (A_ref[1] + A_ref[3] * (tk - t0))) / S.ARCSEC
cd_ = {"x": np.linalg.solve(M.T @ M, M.T @ xo)[2], "y": np.linalg.solve(M.T @ M, M.T @ yo)[2]}; sc = np.sqrt(Cov[2, 2])
head = f"{N} obs: data curvature x = {cd_['x']:+.1f} +/- {sc:.1f}, y = {cd_['y']:+.1f} +/- {sc:.1f} arcsec/h^2"
print(head)

Qm = np.where(d["converged"] & (d["E"] < 0), Q, np.nan)
ib, jb = np.unravel_index(np.nanargmin(Qm), Q.shape)
def pick(rho_t, rd_t=None):
    i = np.argmin(abs(np.log(rho) - np.log(rho_t)))
    return i, (np.argmin(abs(rhod - rd_t)) if rd_t is not None else np.nanargmin(np.where(d["E"][i] < 0, Q[i], np.nan)))
off = (0.010, -0.010) if N == 4 else (rhod[jb] + 0.004, rhod[jb] - 0.004)
# numerical quadratic coefficient of the model's predicted track at the observation times
def num_c2(i, j):
    A = d["A"][i, j]; y, ts = S.attributable_to_state(A, rho[i], rhod[j], P["robs0"], P["vobs0"], t0)
    ak, dk = S.predict(y, ts, tk, P["robs"], C, S.GM, T0, T1, 1e-13, 1e-15, rho[i])
    xk = ((ak - (A_ref[0] + A_ref[2] * (tk - t0)) + np.pi) % (2 * np.pi) - np.pi) * np.cos(dref) / S.ARCSEC
    yk = (dk - (A_ref[1] + A_ref[3] * (tk - t0))) / S.ARCSEC
    return np.linalg.solve(M.T @ M, M.T @ xk)[2], np.linalg.solve(M.T @ M, M.T @ yk)[2]

rows = [head, f"{'model':28s} {'rho':>7s} {'rhodot':>8s} ax | {'A1 rot':>7s} {'A2 Egrav':>8s} {'A3 tidal':>8s} {'A sum':>7s} | {'B':>7s} {'G':>6s} | {'A+B+G':>7s} {'numeric':>8s}   [arcsec/h^2]"]
for name, (i, j) in [("best fit", (ib, jb)), ("valley, far", pick(0.1)), ("valley, near", pick(0.0015)),
                     ("off valley (rho_dot higher)", pick(rho[ib], off[0])), ("off valley (rho_dot lower)", pick(rho[ib], off[1]))]:
    c = components(i, j); nc = num_c2(i, j)
    for ax, n_ in zip("xy", nc):
        z = c[ax]
        rows.append(f"{name:28s} {rho[i]:7.4f} {rhod[j]:+8.4f}  {ax} | {z['A1']:+7.1f} {z['A2']:+8.1f} {z['A3']:+8.1f} {z['A']:+7.1f} | {z['B']:+7.1f} {z['G']:+6.2f} | {z['total']:+7.1f} {n_:+8.1f}")
print("\n".join(rows))

# ---- pointwise test across the arc: analytic terms vs numerical second derivative of the predicted track (best fit)
i, j = ib, jb; A = d["A"][i, j]; rh, rd = rho[i], rhod[j]
y0, ts0 = S.attributable_to_state(A, rh, rd, P["robs0"], P["vobs0"], t0)
span = (tk[-1] - tk[0]) * 1440; utc_first = Time(P["sub"].utc.iloc[0], scale="utc")
tgrid = np.arange(-4, span + 4.1, 1.0)                      # 1-minute grid for the numerical second derivative
utc_g = [(utc_first + TimeDelta(mm * 60, format="sec")).isot for mm in tgrid]
tg = S.utc_to_tdb_days(utc_g)
rg = np.array([S.observer_state("G96", u_, t, stations)[0] for u_, t in zip(utc_g, tg)])
ag, dg = S.predict(y0, ts0, tg, rg, C, S.GM, T0, T1, 1e-13, 1e-15, rh)
xg = ((ag - ag[0] + np.pi) % (2 * np.pi) - np.pi) * np.cos(dref) / S.ARCSEC; yg = (dg - dg[0]) / S.ARCSEC
dth = 1.0 / 60.0                                            # hours
xdd = 0.5 * (xg[2:] - 2 * xg[1:-1] + xg[:-2]) / dth**2; ydd = 0.5 * (yg[2:] - 2 * yg[1:-1] + yg[:-2]) / dth**2
tc = tgrid[1:-1]
t_an = np.linspace(0, span, 9); ser = {ax: {k: [] for k in ("A", "B", "total")} for ax in "xy"}
for mm in t_an:
    utc = (utc_first + TimeDelta(mm * 60, format="sec")).isot; t = S.utc_to_tdb_days([utc])[0]
    robs, vobs = S.observer_state("G96", utc, t, stations)
    r_ = rh
    for _ in range(3):                                      # emission epoch for this observation time
        yy = S.integrate(y0, ts0, t - r_ / S.C_AUD, C, S.GM, T0, T1, 1e-13, 1e-15, 0.05); dv = yy[:3] - robs; r_ = np.linalg.norm(dv)
    n_ = dv / r_; rdot = (yy[3:] - vobs) @ n_; ndot = ((yy[3:] - vobs) - rdot * n_) / r_
    a_, d_ = np.arctan2(n_[1], n_[0]), np.arcsin(n_[2])
    ea = np.array([-np.sin(a_), np.cos(a_), 0.0]); ed = np.array([-np.sin(d_) * np.cos(a_), -np.sin(d_) * np.sin(a_), np.cos(d_)])
    z = terms(yy, t - r_ / S.C_AUD, t, utc, r_, rdot, (ndot @ ea) / np.cos(d_), ndot @ ed, a_, d_)
    for ax in "xy":
        for k in ser[ax]: ser[ax][k].append(z[ax][k])
fig, axs = plt.subplots(1, 2, figsize=(12, 4.4), sharex=True)
for ax, a, lab, num in zip(axs, "xy", [r"$\alpha\cos\delta$", r"$\delta$"], [xdd, ydd]):
    ax.plot(tc, num, "k-", lw=3, alpha=0.35, label="numerical: 2nd derivative of predicted track")
    ax.plot(t_an, ser[a]["total"], "ko", ms=5, label="analytic A + B + G")
    ax.plot(t_an, ser[a]["A"], "b-", label="A: observer-minus-object (mostly Earth rotation)")
    ax.plot(t_an, ser[a]["B"], "r-", label=r"B: $-2\dot\rho\,\dot n/\rho$")
    ax.axhline(0, c="k", lw=0.5); ax.grid(alpha=0.25); ax.set_xlabel("minutes since first observation")
    ax.set_ylabel(f"{lab} curvature, (1/2) d$^2$/dt$^2$ [arcsec/h$^2$]")
axs[0].legend(fontsize=7); axs[0].set_title(f"x: best fit rho={rh:.4f}, rho_dot={rd:+.4f} ({N} obs)", fontsize=9); axs[1].set_title("y", fontsize=9)
fig.tight_layout(); fig.savefig(f"curvature_timeseries{SUF}.png", dpi=170)
# quantitative pointwise agreement
num_at = {ax: np.interp(t_an, tc, v) for ax, v in (("x", xdd), ("y", ydd))}
rows.append("")
rows.append(f"pointwise check, best fit, {N} obs: max |analytic - numerical| over the arc [arcsec/h^2]: "
            f"x {np.max(abs(np.array(ser['x']['total']) - num_at['x'])):.2f}, y {np.max(abs(np.array(ser['y']['total']) - num_at['y'])):.2f}   "
            f"(range of the numerical curvature over the arc: x {num_at['x'].min():+.1f}..{num_at['x'].max():+.1f}, y {num_at['y'].min():+.1f}..{num_at['y'].max():+.1f})")
print(rows[-1])

# ---- components along the valley floor
idx = sorted(set(pick(r)[0] for r in np.geomspace(1.2e-3, 0.1, 40)))
vals = {ax: {k: [] for k in ("A1", "A", "B", "total")} for ax in "xy"}; rr = []
for i in idx:
    Qb = np.where(d["converged"][i] & (d["E"][i] < 0), Q[i], np.nan)
    if np.all(np.isnan(Qb)): continue
    j = np.nanargmin(Qb); c = components(i, j); rr.append(rho[i])
    for ax in "xy":
        for k in vals[ax]: vals[ax][k].append(c[ax][k])
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharex=True)
for ax, a, lab in zip(axs, "xy", [r"$\alpha\cos\delta$", r"$\delta$"]):
    ax.axhspan(cd_[a] - sc, cd_[a] + sc, color="0.8", label=r"data curvature $\pm1\sigma$"); ax.axhline(cd_[a], c="0.5", lw=0.8)
    ax.plot(rr, vals[a]["A1"], "b:", label="A1: Earth rotation (diurnal)"); ax.plot(rr, vals[a]["A"], "b-", label="A: observer-minus-object acceleration")
    ax.plot(rr, vals[a]["B"], "r-", label=r"B: $-2\dot\rho\,\dot n/\rho$"); ax.plot(rr, vals[a]["total"], "k-", lw=2, label="A + B (+ tiny geometry term)")
    ax.set_xscale("log"); ax.set_xlabel(r"$\rho$ [au]  (with $\dot\rho$ on the valley floor, E<0)"); ax.grid(alpha=0.25)
    ax.set_ylabel(f"{lab} curvature at mean epoch [arcsec/h$^2$]"); ax.axhline(0, c="k", lw=0.5)
axs[0].legend(fontsize=7, loc="best"); axs[0].set_title(f"x-curvature along the valley floor ({N} obs)"); axs[1].set_title("y-curvature along the valley floor")
fig.tight_layout(); fig.savefig(f"curvature_components{SUF}.png", dpi=170)
open(f"curvature_components{SUF}.txt", "w").write("\n".join(rows) + "\n")

import json
best = components(ib, jb)
json.dump(dict(N=N, data_curv=[cd_["x"], cd_["y"]], sig_curv=float(sc), rr=rr, vals=vals, tc=tc.tolist(), xdd=xdd.tolist(), ydd=ydd.tolist(),
               t_an=t_an.tolist(), ser=ser, best=best, best_ij=[int(ib), int(jb)], pointwise=rows[-1]), open(f"curvature_components{SUF}.json", "w"))
