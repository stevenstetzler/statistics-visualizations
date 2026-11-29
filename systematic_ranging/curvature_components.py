"""Split the model sky-curvature into its physical terms.

Topocentric vector r = rho n.  r'' = a_ast - a_obs  =  rho'' n + 2 rho' n' + rho n''   =>
    n''_perp = [ (a_ast - a_obs)_perp  -  2 rho_dot n' ] / rho
Term A: (a_ast - a_obs)_perp / rho       "differential acceleration" (observer minus object), sub-split:
    A1  Earth rotation (station centripetal)      -a_rot/rho
    A2  Earth's gravity on the object             +a_Earth(ast)/rho
    A3  remainder (Sun/Jupiter/Moon on object minus Earth's barycentric acceleration; a tidal-type difference)
Term B: -2 rho_dot n' / rho            (range-rate term; n' = sky velocity)
Term G: coordinate term from using (alpha cos d, delta) rather than a great-circle plane.
Curvature c2 = (1/2) d^2(position)/dt^2 in arcsec/hour^2 (same quantity as in curvature_demo.py).
"""
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spiceypy as sp
from astropy.time import Time, TimeDelta
from astropy.coordinates import EarthLocation
import astropy.units as u
import sr_core as S
from run_systematic_ranging import prepare

obs = S.read_obs(); P = prepare(obs, 4)
d = np.load("sr_n4_sigdefault.npz"); rho, rhod, Q = d["rho"], d["rhod"], d["Q"]
stations = S.json.load(open(S.os.path.join(S.HERE, "stations.json")))
t0 = P["t0"]; C = P["C"]; T0, T1 = P["T0"], P["T1"]
CONV = 206265.0 / 24.0**2 * 0.5            # rad/day^2 -> (1/2) * arcsec/hour^2

# observer accelerations at t0 (au/day^2)
h = 300.0
a_E = (np.array(sp.spkez(399, t0 * 86400 + h, "J2000", "NONE", 0)[0][3:]) - np.array(sp.spkez(399, t0 * 86400 - h, "J2000", "NONE", 0)[0][3:])) / (2 * h) * 86400**2 / S.AU_KM  # km/s^2 -> au/d^2
s = stations["G96"]; lon = np.radians(float(s["longitude"])); re = 6378.1366
loc = EarthLocation.from_geocentric(*(np.array([float(s["rhocosphi"]) * np.cos(lon), float(s["rhocosphi"]) * np.sin(lon), float(s["rhosinphi"])]) * re * u.km))
tm = Time(P["utc0"], scale="utc")
vp = loc.get_gcrs_posvel(tm + TimeDelta(h, format="sec"))[1].xyz.to(u.km / u.s).value
vm = loc.get_gcrs_posvel(tm - TimeDelta(h, format="sec"))[1].xyz.to(u.km / u.s).value
a_rot = (vp - vm) / (2 * h) * 86400**2 / S.AU_KM
print(f"|a_rot| = {np.linalg.norm(a_rot)*S.AU_KM/86400**2*1e3:.4f} m/s^2   |a_Earth,bary| = {np.linalg.norm(a_E)*S.AU_KM/86400**2*1e3:.5f} m/s^2")

def components(i, j):
    rh, rd = rho[i], rhod[j]; A = d["A"][i, j]
    a_, d_, ad, dd = A
    ca, sa, cd, sd = np.cos(a_), np.sin(a_), np.cos(d_), np.sin(d_)
    ea = np.array([-sa, ca, 0.0]); ed = np.array([-sd * ca, -sd * sa, cd])
    y, ts = S.attributable_to_state(A, rh, rd, P["robs0"], P["vobs0"], t0)
    r = y[:3]
    ab = {}
    for k, nid in enumerate(["Sun", "Earth", "Moon", "Jup"]):
        rb = S.body_pos(C, k, ts, T0, T1); dr = r - rb
        ab[nid] = -S.GM[k] * dr / np.linalg.norm(dr) ** 3
    a_ast = sum(ab.values())
    out = {}
    for ax, e in (("x", ea), ("y", ed)):
        A1 = -(a_rot @ e) / rh
        A2 = (ab["Earth"] @ e) / rh
        A3 = ((ab["Sun"] + ab["Moon"] + ab["Jup"] - a_E) @ e) / rh
        B = -2 * rd * ((ad * cd) if ax == "x" else dd) / rh
        G = 2 * ad * dd * sd if ax == "x" else -ad**2 * sd * cd
        out[ax] = dict(A1=A1 * CONV, A2=A2 * CONV, A3=A3 * CONV, A=(A1 + A2 + A3) * CONV, B=B * CONV, G=G * CONV,
                       total=(A1 + A2 + A3 + B + G) * CONV)
    return out

# data curvature
tk = P["tk"]; th = (tk - t0) * 24
M = np.column_stack([np.ones(4), th, th**2]); Cov = np.linalg.inv(M.T @ M / 0.25)
a0 = A_ref = P["A_obs"]; dref = P["d"][0]
xo = ((P["a"] - (A_ref[0] + A_ref[2] * (tk - t0)) + np.pi) % (2 * np.pi) - np.pi) * np.cos(dref) / S.ARCSEC
yo = (P["d"] - (A_ref[1] + A_ref[3] * (tk - t0))) / S.ARCSEC
cd_ = {"x": np.linalg.solve(M.T @ M, M.T @ xo)[2], "y": np.linalg.solve(M.T @ M, M.T @ yo)[2]}; sc = np.sqrt(Cov[2, 2])
print(f"data curvature: x = {cd_['x']:+.1f} +/- {sc:.1f},  y = {cd_['y']:+.1f} +/- {sc:.1f}  arcsec/h^2\n")

def pick(rho_t, rd_t=None):
    i = np.argmin(abs(np.log(rho) - np.log(rho_t)))
    Qb = np.where(d["E"][i] < 0, Q[i], np.nan)
    return i, (np.argmin(abs(rhod - rd_t)) if rd_t is not None else np.nanargmin(Qb))

rows = []
hdr = f"{'model':24s} {'rho':>7s} {'rhodot':>8s} ax | {'A1 rot':>7s} {'A2 Egrav':>8s} {'A3 tidal':>8s} {'A sum':>7s} | {'B':>7s} {'G':>6s} | {'total':>7s}   [arcsec/h^2]"
rows.append(hdr)
for name, (i, j) in [("best fit", pick(0.0036)), ("valley, far", pick(0.1)), ("valley, near", pick(0.0015)),
                     ("off valley rho_dot>0", pick(0.0036, 0.010)), ("off valley rho_dot<<0", pick(0.0036, -0.010))]:
    c = components(i, j)
    for ax in "xy":
        z = c[ax]
        rows.append(f"{name:24s} {rho[i]:7.4f} {rhod[j]:+8.4f}  {ax} | {z['A1']:+7.1f} {z['A2']:+8.1f} {z['A3']:+8.1f} {z['A']:+7.1f} | {z['B']:+7.1f} {z['G']:+6.2f} | {z['total']:+7.1f}")
print("\n".join(rows))
open("curvature_components.txt", "w").write(f"data curvature: x = {cd_['x']:+.1f} +/- {sc:.1f}, y = {cd_['y']:+.1f} +/- {sc:.1f} arcsec/h^2\n" + "\n".join(rows) + "\n")

# components along the valley floor
idx = [pick(r)[0] for r in np.geomspace(1.2e-3, 0.1, 40)]
idx = sorted(set(idx)); vals = {ax: {k: [] for k in ("A1", "A", "B", "total")} for ax in "xy"}; rr = []; rdv = []
for i in idx:
    Qb = np.where(d["E"][i] < 0, Q[i], np.nan); j = np.nanargmin(Qb); c = components(i, j); rr.append(rho[i]); rdv.append(rhod[j])
    for ax in "xy":
        for k in vals[ax]: vals[ax][k].append(c[ax][k])
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharex=True)
for ax, a, lab in zip(axs, "xy", [r"$\alpha\cos\delta$", r"$\delta$"]):
    ax.axhspan(cd_[a] - sc, cd_[a] + sc, color="0.8", label=r"data curvature $\pm1\sigma$"); ax.axhline(cd_[a], c="0.5", lw=0.8)
    ax.plot(rr, vals[a]["A1"], "b:", label="A1: Earth rotation (diurnal)")
    ax.plot(rr, vals[a]["A"], "b-", label="A: observer-minus-object acceleration")
    ax.plot(rr, vals[a]["B"], "r-", label=r"B: $-2\dot\rho\,\dot n/\rho$")
    ax.plot(rr, vals[a]["total"], "k-", lw=2, label="A + B (+ tiny geometry term)")
    ax.set_xscale("log"); ax.set_xlabel(r"$\rho$ [au]  (with $\dot\rho$ on the valley floor, E<0)"); ax.grid(alpha=0.25)
    ax.set_ylabel(f"{lab} curvature [arcsec/h$^2$]"); ax.axhline(0, c="k", lw=0.5)
axs[0].legend(fontsize=7, loc="best"); axs[0].set_title("x-curvature along the valley floor"); axs[1].set_title("y-curvature along the valley floor")
fig.tight_layout(); fig.savefig("curvature_components.png", dpi=170)
