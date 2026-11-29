"""Systematic ranging core: ephemeris, N-body propagation (numba), observation model, constrained fit.

Units: au, day (TDB days from J2000), radians.
"""
import os, json
import numpy as np
import numba as nb
from numba import njit, prange
import spiceypy as sp
import pandas as pd
from astropy.time import Time
from astropy.coordinates import EarthLocation
import astropy.units as u
from astropy.utils import iers
iers.conf.auto_download = False

HERE = os.path.dirname(os.path.abspath(__file__))
AU_KM = 149597870.700
DAY_S = 86400.0
C_AUD = 299792.458 * DAY_S / AU_KM                      # speed of light [au/day]
R_EARTH_AU = 6378.0 / AU_KM                             # grazing-impact radius
ARCSEC = np.pi / 180 / 3600
# DE440 GM [km^3/s^2]: Sun, Earth, Moon, Jupiter system barycentre
GM_KM = np.array([132712440041.279419, 398600.435507, 4902.800118, 126712764.8])
GM = GM_KM * DAY_S**2 / AU_KM**3
BODIES = [10, 399, 301, 5]                              # NAIF ids (de440s has the Jupiter barycentre, id 5)
I_SUN, I_EARTH = 0, 1
FD_STEP = np.array([1e-7, 1e-7, 1e-6, 1e-6])            # finite-difference steps: rad, rad, rad/day, rad/day


def load_kernels():
    sp.kclear()
    sp.furnsh(os.path.join(HERE, "de440s.bsp"))
    sp.furnsh(os.path.join(HERE, "naif_leap.tls"))


# ----------------------------------------------------------------------------- observations / observer
def read_obs(path=None):
    return pd.read_csv(path or os.path.join(HERE, "obs_2008TC3.csv"), dtype={"trkid": str})


def utc_to_tdb_days(utc_strs):
    """UTC ISO strings -> TDB days from J2000 (SPICE leap-second kernel)."""
    return np.array([sp.str2et(s) for s in utc_strs]) / DAY_S


def earth_bary(t_days):
    st = np.array([sp.spkez(399, t * DAY_S, "J2000", "NONE", 0)[0] for t in np.atleast_1d(t_days)])
    return st[:, :3] / AU_KM, st[:, 3:] * DAY_S / AU_KM


def observer_state(station, utc_str, t_days, stations):
    """Barycentric position/velocity [au, au/d] of an MPC station at one epoch."""
    s = stations[station]
    lon = np.radians(float(s["longitude"]))
    x = float(s["rhocosphi"]) * np.cos(lon); y = float(s["rhocosphi"]) * np.sin(lon); z = float(s["rhosinphi"])
    re = 6378.1366  # km, MPC convention (parallax constants in units of equatorial radius)
    loc = EarthLocation.from_geocentric(x * re * u.km, y * re * u.km, z * re * u.km)
    p, v = loc.get_gcrs_posvel(Time(utc_str, scale="utc"))
    p = p.xyz.to(u.km).value / AU_KM
    v = v.xyz.to(u.km / u.s).value * DAY_S / AU_KM
    re_, ve_ = earth_bary(t_days)
    return re_[0] + p, ve_[0] + v


def build_observer_data(obs):
    """Per-observation TDB times and barycentric observer positions, plus t0 data."""
    stations = json.load(open(os.path.join(HERE, "stations.json")))
    tk = utc_to_tdb_days(obs.utc)
    robs = np.array([observer_state(s, u_, t, stations)[0] for s, u_, t in zip(obs.station, obs.utc, tk)])
    return tk, robs, stations


def observer_at(station, utc_mean_str, stations):
    t0 = sp.str2et(utc_mean_str) / DAY_S
    return (t0,) + observer_state(station, utc_mean_str, t0, stations)


def mean_utc(obs):
    t = Time(list(obs.utc), scale="utc")
    return Time(t.jd1.mean() + t.jd2.mean(), format="jd", scale="utc").isot


# ----------------------------------------------------------------------------- ephemeris (Chebyshev)
def build_ephemeris(T0, T1, deg=48):
    """Chebyshev fits of barycentric positions of Sun, Earth, Moon, Jupiter on [T0,T1] (days)."""
    k = np.arange(deg + 1)
    xn = np.cos(np.pi * (k + 0.5) / (deg + 1))                  # Chebyshev nodes in [-1,1]
    tn = 0.5 * (T0 + T1) + 0.5 * (T1 - T0) * xn
    C = np.zeros((len(BODIES), deg + 1, 3)); CV = np.zeros((len(BODIES), deg, 3))
    for b, nid in enumerate(BODIES):
        pos = np.array([sp.spkez(nid, t * DAY_S, "J2000", "NONE", 0)[0][:3] for t in tn]) / AU_KM
        for c in range(3):
            cf = np.polynomial.chebyshev.chebfit(xn, pos[:, c], deg)
            C[b, :, c] = cf
            CV[b, :, c] = np.polynomial.chebyshev.chebder(cf) * 2.0 / (T1 - T0)
    return C, CV


@njit(cache=True)
def _cheb(C, b, x, k):
    n = C.shape[1]
    b1 = 0.0; b2 = 0.0
    for j in range(n - 1, 0, -1):
        b0 = 2 * x * b1 - b2 + C[b, j, k]
        b2 = b1; b1 = b0
    return x * b1 - b2 + C[b, 0, k]


@njit(cache=True)
def body_pos(C, b, t, T0, T1):
    x = (2 * t - (T0 + T1)) / (T1 - T0)
    return np.array([_cheb(C, b, x, 0), _cheb(C, b, x, 1), _cheb(C, b, x, 2)])


@njit(cache=True)
def accel(t, r, C, GM, T0, T1):
    a = np.zeros(3)
    x = (2 * t - (T0 + T1)) / (T1 - T0)
    for b in range(C.shape[0]):
        d0 = r[0] - _cheb(C, b, x, 0); d1 = r[1] - _cheb(C, b, x, 1); d2 = r[2] - _cheb(C, b, x, 2)
        r2 = d0 * d0 + d1 * d1 + d2 * d2
        f = -GM[b] / (r2 * np.sqrt(r2))
        a[0] += f * d0; a[1] += f * d1; a[2] += f * d2
    return a


# ----------------------------------------------------------------------------- integrator (Dormand-Prince 5(4), adaptive)
@njit(cache=True)
def _rhs(t, y, C, GM, T0, T1):
    a = accel(t, y[:3], C, GM, T0, T1)
    return np.array([y[3], y[4], y[5], a[0], a[1], a[2]])


@njit(cache=True)
def integrate(y, t, tend, C, GM, T0, T1, rtol, atol, hmax):
    """Propagate state y from t to tend (either direction). Returns new state."""
    y = y.copy()
    sgn = 1.0 if tend >= t else -1.0
    h = sgn * min(abs(tend - t), 0.01, hmax)
    nstep = 0
    while (tend - t) * sgn > 1e-15:
        if (t + h - tend) * sgn > 0:
            h = tend - t
        k1 = _rhs(t, y, C, GM, T0, T1)
        k2 = _rhs(t + h / 5, y + h * (k1 / 5), C, GM, T0, T1)
        k3 = _rhs(t + 3 * h / 10, y + h * (3 * k1 / 40 + 9 * k2 / 40), C, GM, T0, T1)
        k4 = _rhs(t + 4 * h / 5, y + h * (44 * k1 / 45 - 56 * k2 / 15 + 32 * k3 / 9), C, GM, T0, T1)
        k5 = _rhs(t + 8 * h / 9, y + h * (19372 * k1 / 6561 - 25360 * k2 / 2187 + 64448 * k3 / 6561 - 212 * k4 / 729), C, GM, T0, T1)
        k6 = _rhs(t + h, y + h * (9017 * k1 / 3168 - 355 * k2 / 33 + 46732 * k3 / 5247 + 49 * k4 / 176 - 5103 * k5 / 18656), C, GM, T0, T1)
        y5 = y + h * (35 * k1 / 384 + 500 * k3 / 1113 + 125 * k4 / 192 - 2187 * k5 / 6784 + 11 * k6 / 84)
        k7 = _rhs(t + h, y5, C, GM, T0, T1)
        e = h * (71 * k1 / 57600 - 71 * k3 / 16695 + 71 * k4 / 1920 - 17253 * k5 / 339200 + 22 * k6 / 525 - k7 / 40)
        err = 0.0
        for i in range(6):
            sc = atol + rtol * max(abs(y[i]), abs(y5[i]))
            err = max(err, abs(e[i]) / sc)
        if err <= 1.0:
            t += h; y = y5
        fac = 0.9 * (1.0 / max(err, 1e-10)) ** 0.2
        h *= min(5.0, max(0.2, fac))
        if abs(h) > hmax:
            h = sgn * hmax
        nstep += 1
        if nstep > 200000:
            break
    return y


# ----------------------------------------------------------------------------- model
@njit(cache=True)
def attributable_to_state(A, rho, rhod, robs0, vobs0, t0):
    a, d, ad, dd = A
    ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(d), np.sin(d)
    rh = np.array([cd * ca, cd * sa, sd])
    ea = np.array([-sa, ca, 0.0])
    ed = np.array([-sd * ca, -sd * sa, cd])
    r = robs0 + rho * rh
    v = vobs0 + rhod * rh + rho * (ad * cd * ea + dd * ed)
    y = np.empty(6); y[:3] = r; y[3:] = v
    return y, t0 - rho / C_AUD


@njit(cache=True)
def predict(y, ts, tk, robs, C, GM, T0, T1, rtol, atol, rho_guess):
    """Computed (alpha, delta) [rad] for each reception time tk (sorted ascending) given state y at ts."""
    n = len(tk)
    ac = np.empty(n); dc = np.empty(n)
    for direction in range(2):
        yy = y.copy(); tt = ts
        for kk in range(n):
            k = kk if direction == 0 else n - 1 - kk
            fwd = tk[k] >= ts
            if (direction == 0) != fwd:
                continue
            yy = integrate(yy, tt, tk[k], C, GM, T0, T1, rtol, atol, 0.05); tt = tk[k]
            ap = accel(tt, yy[:3], C, GM, T0, T1)
            tau = rho_guess / C_AUD
            for _ in range(4):
                rast = yy[:3] - tau * yy[3:] + 0.5 * tau * tau * ap
                dv = rast - robs[k]
                tau = np.sqrt(dv[0] ** 2 + dv[1] ** 2 + dv[2] ** 2) / C_AUD
            rast = yy[:3] - tau * yy[3:] + 0.5 * tau * tau * ap
            dv = rast - robs[k]
            nrm = np.sqrt(dv[0] ** 2 + dv[1] ** 2 + dv[2] ** 2)
            ac[k] = np.arctan2(dv[1], dv[0]); dc[k] = np.arcsin(dv[2] / nrm)
    return ac, dc


@njit(cache=True)
def residual_vec(A, rho, rhod, tk, robs, aobs, dobs, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol):
    y, ts = attributable_to_state(A, rho, rhod, robs0, vobs0, t0)
    ac, dc = predict(y, ts, tk, robs, C, GM, T0, T1, rtol, atol, rho)
    n = len(tk)
    nu = np.empty(2 * n)
    for k in range(n):
        da = aobs[k] - ac[k]
        da = (da + np.pi) % (2 * np.pi) - np.pi
        nu[2 * k] = da * np.cos(dobs[k]); nu[2 * k + 1] = dobs[k] - dc[k]
    return nu


@njit(cache=True)
def jacobian(A, rho, rhod, hstep, tk, robs, aobs, dobs, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol):
    m = 2 * len(tk)
    B = np.empty((m, 4))
    for j in range(4):
        Ap = A.copy(); Am = A.copy()
        Ap[j] += hstep[j]; Am[j] -= hstep[j]
        np_ = residual_vec(Ap, rho, rhod, tk, robs, aobs, dobs, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol)
        nm_ = residual_vec(Am, rho, rhod, tk, robs, aobs, dobs, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol)
        B[:, j] = (np_ - nm_) / (2 * hstep[j])
    return B


@njit(cache=True)
def fit_point(A0, rho, rhod, hstep, tk, robs, aobs, dobs, w, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol, maxit, tol):
    """Gauss-Newton for A at fixed (rho, rhod). Returns A, Q, cov(4x4), n_iter, converged."""
    A = A0.copy()
    nu = residual_vec(A, rho, rhod, tk, robs, aobs, dobs, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol)
    Q = np.sum(w * nu * nu)
    cov = np.zeros((4, 4))
    ok = False
    it = 0
    for it in range(1, maxit + 1):
        B = jacobian(A, rho, rhod, hstep, tk, robs, aobs, dobs, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol)
        BW = B.T * w
        N = BW @ B
        g = BW @ nu
        # scale columns for conditioning
        s = np.sqrt(np.diag(N))
        Ns = N / np.outer(s, s)
        dA = -np.linalg.solve(Ns, g / s) / s
        lam = 1.0
        for _ in range(8):                              # step halving safeguard
            An = A + lam * dA
            nun = residual_vec(An, rho, rhod, tk, robs, aobs, dobs, robs0, vobs0, t0, C, GM, T0, T1, rtol, atol)
            Qn = np.sum(w * nun * nun)
            if Qn <= Q * (1 + 1e-12) or Q < 1e-12:
                break
            lam *= 0.5
        step = lam * dA
        stepnorm = np.sqrt(max(step @ N @ step, 0.0))       # step length in sigma units
        A = An; nu = nun; Q = Qn
        cov = np.linalg.inv(Ns) / np.outer(s, s)
        if stepnorm < tol:
            ok = True
            break
    return A, Q, cov, it, ok


@njit(cache=True)
def helio_energy(y, ts, C, GM, T0, T1, CV):
    """Heliocentric two-body energy [au^2/d^2] of state y at ts (Sun state from the ephemeris)."""
    x = (2 * ts - (T0 + T1)) / (T1 - T0)
    rs = body_pos(C, I_SUN, ts, T0, T1)
    vs = np.array([_cheb(CV, I_SUN, x, 0), _cheb(CV, I_SUN, x, 1), _cheb(CV, I_SUN, x, 2)])
    dr = y[:3] - rs; dv = y[3:] - vs
    return 0.5 * (dv @ dv) - GM[I_SUN] / np.sqrt(dr @ dr)


@njit(cache=True)
def min_geocentric(y, ts, tend, C, GM, T0, T1, rtol, atol):
    """Minimum geocentric distance [au] of the propagated orbit between ts and tend (either direction) and its time."""
    sgn = 1.0 if tend >= ts else -1.0
    dt = 0.002
    npts = int(abs(tend - ts) / dt) + 1
    dist = np.empty(npts + 1); tt = np.empty(npts + 1)
    t = ts; yy = y.copy()
    for i in range(npts + 1):
        te = ts + sgn * min(i * dt, abs(tend - ts))
        yy = integrate(yy, t, te, C, GM, T0, T1, rtol, atol, dt)
        t = te
        d = yy[:3] - body_pos(C, I_EARTH, t, T0, T1)
        dist[i] = np.sqrt(d @ d); tt[i] = t
    i = np.argmin(dist)
    dmin = dist[i]; tmin = tt[i]
    if 0 < i < npts:                                   # refine around the minimum on a fine sub-grid
        ta = tt[i - 1]; tb = tt[i + 1]
        yy = integrate(y, ts, ta, C, GM, T0, T1, rtol, atol, dt)
        t = ta
        for j in range(1, 201):
            te = ta + (tb - ta) * j / 200
            yy = integrate(yy, t, te, C, GM, T0, T1, rtol, atol, dt)
            t = te
            d = yy[:3] - body_pos(C, I_EARTH, t, T0, T1)
            dj = np.sqrt(d @ d)
            if dj < dmin:
                dmin = dj; tmin = t
    return dmin, tmin


@njit(parallel=True, cache=True)
def scan_grid(rho_arr, rhod_arr, A_obs, hstep, tk, robs, aobs, dobs, w, robs0, vobs0, t0, C, CV, GM, T0, T1,
              rtol, atol, maxit, tol, horizon, horizon_sym, do_impact):
    ni, nj = len(rho_arr), len(rhod_arr)
    Qg = np.full((ni, nj), np.nan); Ag = np.full((ni, nj, 4), np.nan)
    covg = np.full((ni, nj, 4, 4), np.nan)
    okg = np.zeros((ni, nj), dtype=np.bool_); itg = np.zeros((ni, nj), dtype=np.int64)
    Eg = np.full((ni, nj), np.nan); dming = np.full((ni, nj), np.nan); tming = np.full((ni, nj), np.nan)
    dsym = np.full((ni, nj), np.nan)
    for i in prange(ni):
        Aprev = A_obs.copy()
        for j in range(nj):
            A, Q, cov, it, ok = fit_point(Aprev, rho_arr[i], rhod_arr[j], hstep, tk, robs, aobs, dobs, w, robs0, vobs0,
                                          t0, C, GM, T0, T1, rtol, atol, maxit, tol)
            if not ok:                                   # retry from the observed attributable
                A2, Q2, cov2, it2, ok2 = fit_point(A_obs, rho_arr[i], rhod_arr[j], hstep, tk, robs, aobs, dobs, w,
                                                   robs0, vobs0, t0, C, GM, T0, T1, rtol, atol, maxit, tol)
                if ok2 or Q2 < Q:
                    A, Q, cov, it, ok = A2, Q2, cov2, it2, ok2
            Qg[i, j] = Q; Ag[i, j] = A; covg[i, j] = cov; okg[i, j] = ok; itg[i, j] = it
            if ok:
                Aprev = A
            y, ts = attributable_to_state(A, rho_arr[i], rhod_arr[j], robs0, vobs0, t0)
            Eg[i, j] = helio_energy(y, ts, C, GM, T0, T1, CV)
            if do_impact:
                dming[i, j], tming[i, j] = min_geocentric(y, ts, ts + horizon, C, GM, T0, T1, rtol, atol)
                # time-symmetric variant: closest approach within +/- horizon_sym (past or future)
                df, _ = min_geocentric(y, ts, ts + horizon_sym, C, GM, T0, T1, rtol, atol)
                db, _ = min_geocentric(y, ts, ts - horizon_sym, C, GM, T0, T1, rtol, atol)
                dsym[i, j] = min(df, db)
    return Qg, Ag, covg, okg, itg, Eg, dming, tming, dsym


# ----------------------------------------------------------------------------- observed attributable (linear fit)
def linear_attributable(t_days, a_rad, d_rad, sig_rad, t0, a_ref, d_ref):
    """Weighted straight-line fit of tangent-plane offsets. Returns A (rad, rad, rad/d, rad/d), cov(4x4), chi2, dof, resid(arcsec)."""
    tau = t_days - t0
    x = ((a_rad - a_ref + np.pi) % (2 * np.pi) - np.pi) * np.cos(d_ref)
    y = d_rad - d_ref
    w = 1 / sig_rad**2
    M = np.column_stack([np.ones_like(tau), tau])
    N = M.T @ (M * w[:, None]); Ninv = np.linalg.inv(N)
    px = Ninv @ (M.T @ (w * x)); py = Ninv @ (M.T @ (w * y))
    A = np.array([a_ref + px[0] / np.cos(d_ref), d_ref + py[0], px[1] / np.cos(d_ref), py[1]])
    # parameter order (alpha, delta, alpha_dot, delta_dot); alpha parameters carry 1/cos(d_ref)
    k = 1 / np.cos(d_ref)
    cov = np.zeros((4, 4))
    cov[np.ix_([0, 2], [0, 2])] = Ninv * k * k          # (alpha, alpha_dot) from (x0, xdot)
    cov[np.ix_([1, 3], [1, 3])] = Ninv                  # (delta, delta_dot) from (y0, ydot)
    rx = x - M @ px; ry = y - M @ py
    chi2 = np.sum(w * (rx**2 + ry**2))
    resid = np.column_stack([rx, ry]) / ARCSEC
    return A, cov, chi2, 2 * len(tau) - 4, resid, (px, py)
