"""Validation checks for the systematic-ranging implementation."""
import numpy as np, time
import sr_core as S
from scipy.integrate import solve_ivp
S.load_kernels()
obs = S.read_obs()
tk, robs, stations = S.build_observer_data(obs)
utc0 = S.mean_utc(obs)
t0, robs0, vobs0 = S.observer_at("G96", utc0, stations)
T0, T1 = t0 - 4.6, t0 + 4.6
C, CV = S.build_ephemeris(T0, T1)
GM = S.GM
a_obs = np.radians(obs.ra_deg.values); d_obs = np.radians(obs.dec_deg.values)
sig = obs.sigma_arcsec.values * S.ARCSEC
print("t0 (UTC) =", utc0, " obs span [min]:", (tk[-1]-tk[0])*1440)

# 0. ephemeris interpolation vs SPICE
import spiceypy as sp
err = 0
for t in np.linspace(T0+0.01, T1-0.01, 50):
    for b, nid in enumerate(S.BODIES):
        e = np.linalg.norm(S.body_pos(C, b, t, T0, T1) - sp.spkez(nid, t*86400, "J2000", "NONE", 0)[0][:3]/S.AU_KM)
        err = max(err, e)
print(f"[0] Chebyshev vs SPICE max position error: {err:.2e} au = {err*S.AU_KM*1e3:.3f} m")

# observed attributable (linear fit), first 4 obs
n = 4
tt = tk[:n]; t0_4 = tt.mean()
A_lin, cov, chi2, dof, resid, _ = S.linear_attributable(tt, a_obs[:n], d_obs[:n], sig[:n], t0_4, a_obs[:n].mean(), d_obs[:n].mean())
w = np.repeat(1/sig[:n]**2, 2)
# need observer at this subset's own t0
utc04 = S.mean_utc(obs.iloc[:n]); t0_, r0_, v0_ = S.observer_at("G96", utc04, stations)

# 1. round trip
rho, rhod = 0.004, -0.003
for label, tkk, aa, dd in [("t0 as single obs", np.array([t0_]), np.array([A_lin[0]]), np.array([A_lin[1]]))]:
    y, ts = S.attributable_to_state(A_lin, rho, rhod, r0_, v0_, t0_)
    ac, dc = S.predict(y, ts, tkk, np.array([r0_]), C, GM, T0, T1, 1e-13, 1e-15, rho)
    print(f"[1] round trip: d_alpha={abs((ac[0]-A_lin[0]+np.pi)%(2*np.pi)-np.pi):.2e} rad, d_delta={abs(dc[0]-A_lin[1]):.2e} rad  (target ~1e-9)")

# 2. DOP853 comparison of the integrator on an orbit (backward + forward + 2 days)
def rhs(t, y):
    a = S.accel(t, y[:3], C, GM, T0, T1); return np.concatenate([y[3:], a])
for rho, rhod in [(0.004, -0.003), (0.0015, 0.0), (0.05, 0.01)]:
    y, ts = S.attributable_to_state(A_lin, rho, rhod, r0_, v0_, t0_)
    for tend in [ts-0.04, ts+0.05, ts+1.5]:
        ref = solve_ivp(rhs, (ts, tend), y, method="DOP853", rtol=1e-13, atol=1e-16).y[:, -1]
        mine = S.integrate(y, ts, tend, C, GM, T0, T1, 1e-13, 1e-15, 0.05)
        print(f"[2] rho={rho:g} dt={tend-ts:+.2f}d  |dr|={np.linalg.norm(ref[:3]-mine[:3]):.1e} au  (angle at rho: {np.linalg.norm(ref[:3]-mine[:3])/rho/S.ARCSEC:.1e} arcsec)")

# 3. Jacobian step stability
for rho, rhod in [(0.004, -0.003), (0.0015, 0.0), (0.1, 0.01)]:
    args = (rho, rhod)
    Bs = []
    for f in [0.1, 1, 10]:
        B = S.jacobian(A_lin, rho, rhod, S.FD_STEP*f, tk[:n], robs[:n], a_obs[:n], d_obs[:n], r0_, v0_, t0_, C, GM, T0, T1, 1e-13, 1e-15)
        Bs.append(B)
    rel = [np.abs(Bs[k]-Bs[1]).max()/np.abs(Bs[1]).max() for k in (0, 2)]
    print(f"[3] Jacobian rel. change for step x0.1 / x10 at rho={rho:g}: {rel[0]:.1e} / {rel[1]:.1e}")

# timing of one fit
t = time.time()
A, Q, covf, it, ok = S.fit_point(A_lin, 0.004, -0.003, S.FD_STEP, tk[:n], robs[:n], a_obs[:n], d_obs[:n], w, r0_, v0_, t0_, C, GM, T0, T1, 1e-13, 1e-15, 12, 1e-4)
print("fit (compile+run)", time.time()-t, "s"); t = time.time()
A, Q, covf, it, ok = S.fit_point(A_lin, 0.004, -0.003, S.FD_STEP, tk[:n], robs[:n], a_obs[:n], d_obs[:n], w, r0_, v0_, t0_, C, GM, T0, T1, 1e-13, 1e-15, 12, 1e-4)
print(f"one fit: {time.time()-t:.3f}s  iters={it} ok={ok} Q={Q:.3f}; dA from linear fit [arcsec,arcsec,arcsec/min..]:", (A-A_lin)[:2]/S.ARCSEC, (A-A_lin)[2:]/S.ARCSEC/1440)
t = time.time(); dm = S.min_geocentric(*S.attributable_to_state(A, 0.004, -0.003, r0_, v0_, t0_), 2.0*0+ (S.attributable_to_state(A,0.004,-0.003,r0_,v0_,t0_)[1]) + 2.0, C, GM, T0, T1, 1e-13, 1e-15) if False else None
y, ts = S.attributable_to_state(A, 0.004, -0.003, r0_, v0_, t0_)
dm = S.min_geocentric(y, ts, ts+2.0, C, GM, T0, T1, 1e-13, 1e-15); t=time.time()
dm = S.min_geocentric(y, ts, ts+2.0, C, GM, T0, T1, 1e-13, 1e-15)
print(f"impact propagation: dmin={dm[0]*S.AU_KM:.0f} km at +{(dm[1]-ts)*24:.2f} h after epoch ({time.time()-t:.2f}s)")
