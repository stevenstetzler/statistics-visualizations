"""Why does a short arc constrain (rho, rho_dot)?  Predicted sky tracks of several (rho, rho_dot) vs the data.

python curvature_demo.py [N]     N = 4 (first tracklet, default) or 7 (first two tracklets)
Writes curvature_demo[_two_tracklets].png / .txt.  Uses the cached 0.5" grid sr_n{N}_sigdefault.npz.
"""
import sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.time import Time, TimeDelta
import sr_core as S
from run_systematic_ranging import prepare
from make_figures import rms_map

N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
SUF = "" if N == 4 else "_two_tracklets"
obs = S.read_obs(); P = prepare(obs, N)
d = np.load(f"sr_n{N}_sigdefault.npz"); rho, rhod, Q = d["rho"], d["rhod"], d["Q"]
m = float(d["m"]); R = np.sqrt(Q / m)
stations = S.json.load(open(S.os.path.join(S.HERE, "stations.json")))

def pick(rho_t, rd_t=None):
    i = np.argmin(abs(np.log(rho) - np.log(rho_t)))
    Qb = np.where(d["E"][i] < 0, Q[i], np.nan)                                   # bound orbits only
    j = np.argmin(abs(rhod - rd_t)) if rd_t is not None else np.nanargmin(Qb)    # valley floor in this column
    return i, j

Qm = np.where(d["converged"] & (d["E"] < 0), Q, np.nan)
ib, jb = np.unravel_index(np.nanargmin(Qm), Q.shape); rho_b, rd_b = rho[ib], rhod[jb]
off = (0.010, -0.010) if N == 4 else (rd_b + 0.004, rd_b - 0.004)
models = [("best fit", pick(rho_b)), ("valley, far", pick(0.1)), ("valley, near", pick(0.0015)),
          ("off valley (rho_dot higher)", pick(rho_b, off[0])), ("off valley (rho_dot lower)", pick(rho_b, off[1]))]
cols = ["k", "tab:green", "tab:orange", "tab:red", "tab:purple"]

span = (P["tk"][-1] - P["tk"][0]) * 1440
utc0 = Time(P["sub"].utc.iloc[0], scale="utc")
tmin_f = np.linspace(-3, span + 4, 60)
utc_f = [(utc0 + TimeDelta(mm * 60, format="sec")).isot for mm in tmin_f]
tk_f = S.utc_to_tdb_days(utc_f)
robs_f = np.array([S.observer_state("G96", u_, t, stations)[0] for u_, t in zip(utc_f, tk_f)])
t0 = P["t0"]; A_ref = P["A_obs"]; dref = P["d"][0]; tmin_obs = (P["tk"] - P["tk"][0]) * 1440

def to_res(tk, a, dd):             # offsets from the OBSERVED straight line, arcsec (x includes cos dec)
    a_l = A_ref[0] + A_ref[2] * (tk - t0); d_l = A_ref[1] + A_ref[3] * (tk - t0)
    return ((a - a_l + np.pi) % (2 * np.pi) - np.pi) * np.cos(dref) / S.ARCSEC, (dd - d_l) / S.ARCSEC

xo, yo = to_res(P["tk"], P["a"], P["d"])
sig = P["sub"].sigma_arcsec.iloc[0]
th = (P["tk"] - t0) * 24                      # hours from the mean obs time
def design(deg): return np.vander(th, deg + 1, increasing=True)
M = design(2); Cov = np.linalg.inv(M.T @ M / sig**2)
def quad(v): return np.linalg.solve(M.T @ M, M.T @ v)
def qres(v, deg):                             # chi2 left after a degree-`deg` polynomial fit
    Md = design(deg); r = v - Md @ np.linalg.lstsq(Md, v, rcond=None)[0]; return np.sum(r**2) / sig**2
def qdecomp(dx, dy):                          # Q split into quadratic / cubic / higher polynomial parts
    q1 = qres(dx, 1) + qres(dy, 1); q2 = qres(dx, 2) + qres(dy, 2)
    q3 = (qres(dx, 3) + qres(dy, 3)) if N > 4 else 0.0
    return q1 - q2, q2 - q3, q3

lines = [f"{N} observations, sigma = {sig}\"",
         f"data curvature (weighted quadratic fit of the {N} obs): x = {quad(xo)[2]:+.1f} +/- {np.sqrt(Cov[2,2]):.1f},  y = {quad(yo)[2]:+.1f} +/- {np.sqrt(Cov[2,2]):.1f}  arcsec/hour^2",
         f"zero curvature (straight line, i.e. rho -> infinity) would give Q_quad = {(quad(xo)[2]**2+quad(yo)[2]**2)/Cov[2,2]:.1f}",
         "(curvature = coefficient c2 in pos = c0 + c1 t + c2 t^2, t in hours from the mean obs time)", "",
         f"{'model':28s} {'rho[au]':>8s} {'rhodot':>8s} {'sqrt(Q/m)':>9s} {'Q':>7s} | {'curv_x':>7s} {'curv_y':>7s} [\"/h^2] | {'Q_quad':>7s} {'Q_cubic':>7s} {'Q_higher':>8s}"]
MODELS_JSON = []
fig = plt.figure(figsize=(12, 9)); gs = fig.add_gridspec(2, 2)
axm = fig.add_subplot(gs[0, 0]); axr = fig.add_subplot(gs[0, 1]); axx = fig.add_subplot(gs[1, 0]); axy = fig.add_subplot(gs[1, 1])
rms_map(axm, d, "sqrtQm", fill=True, sym_curve=False)
axm.set_title(r"%s: $\sqrt{Q/m}$ with the models below" % ("First tracklet" if N == 4 else "First two tracklets"), fontsize=9)
axm.set_ylim(-0.015, 0.027)
for (name, (i, j)), c in zip(models, cols):
    A = d["A"][i, j]; r_, rd_ = rho[i], rhod[j]
    y, ts = S.attributable_to_state(A, r_, rd_, P["robs0"], P["vobs0"], t0)
    af, df = S.predict(y, ts, tk_f, robs_f, P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15, r_)
    ak, dk = S.predict(y, ts, P["tk"], P["robs"], P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15, r_)
    xf, yf = to_res(tk_f, af, df); xk, yk = to_res(P["tk"], ak, dk)
    lab = f"{name}: rho={r_:.4f}, rhodot={rd_:+.4f}, RMS={R[i,j]:.2f}"
    axx.plot(tmin_f, xf, c=c, label=lab); axy.plot(tmin_f, yf, c=c)
    axr.plot((((af - P["a"][0] + np.pi) % (2 * np.pi) - np.pi) * np.cos(dref)) / S.ARCSEC / 60, (df - P["d"][0]) / S.ARCSEC / 60, c=c, lw=1.2)
    axm.plot(r_, rd_, "o", c=c, mec="w", ms=8, zorder=6)
    qq, qc, qh = qdecomp(xo - xk, yo - yk)
    MODELS_JSON.append(dict(name=name, i=int(i), j=int(j), rho=float(r_), rhod=float(rd_), rms=float(R[i, j]), Q=float(Q[i, j]), cx=float(quad(xk)[2]), cy=float(quad(yk)[2]), Qquad=float(qq), Qcubic=float(qc), Qhigher=float(qh)))
    lines.append(f"{name:28s} {r_:8.4f} {rd_:+8.4f} {R[i,j]:9.2f} {Q[i,j]:7.2f} | {quad(xk)[2]:+7.1f} {quad(yk)[2]:+7.1f}           | {qq:7.2f} {qc:7.2f} {qh:8.2f}")
axx.errorbar(tmin_obs, xo, yerr=sig, fmt="ko", mfc="w", ms=7, capsize=3, zorder=8, label=f"observations ({sig}\" bars)")
axy.errorbar(tmin_obs, yo, yerr=sig, fmt="ko", mfc="w", ms=7, capsize=3, zorder=8)
for ax, lab in [(axx, r"$\alpha\cos\delta$ offset from observed straight line [arcsec]"), (axy, r"$\delta$ offset from observed straight line [arcsec]")]:
    ax.axhline(0, c="0.6", lw=0.8); ax.set_xlabel("minutes since first observation"); ax.set_ylabel(lab, fontsize=9); ax.grid(alpha=0.25)
axx.legend(fontsize=7, loc="best"); axx.set_title("Predicted tracks, magnified (each model refits its own attributable)", fontsize=9)
axr.set_title("Same tracks, un-magnified (arcmin from first obs)", fontsize=9)
axr.set_xlabel(r"$\Delta\alpha\cos\delta$ [arcmin]"); axr.set_ylabel(r"$\Delta\delta$ [arcmin]"); axr.grid(alpha=0.25)
axr.plot((P["a"] - P["a"][0]) * np.cos(dref) / S.ARCSEC / 60, (P["d"] - P["d"][0]) / S.ARCSEC / 60, "ko", mfc="w")
fig.tight_layout(); fig.savefig(f"curvature_demo{SUF}.png", dpi=170)
import json
json.dump(dict(N=N, data_curv=[quad(xo)[2], quad(yo)[2]], sig_curv=float(np.sqrt(Cov[2, 2])), zero_curv_Q=float((quad(xo)[2]**2 + quad(yo)[2]**2) / Cov[2, 2]), models=MODELS_JSON),
          open(f"curvature_demo{SUF}.json", "w"))
open(f"curvature_demo{SUF}.txt", "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
