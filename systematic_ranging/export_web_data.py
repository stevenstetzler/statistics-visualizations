"""Pack everything the web write-up needs into data.js (run after run_systematic_ranging.py, curvature_*.py).

python export_web_data.py
"""
import base64, json
import numpy as np
import spiceypy as sp
import contourpy
from astropy.time import Time, TimeDelta
import sr_core as S
from run_systematic_ranging import prepare

obs_all = S.read_obs()
stations = json.load(open("stations.json"))
AS = S.ARCSEC
def b64(a, dt="<i2"): return base64.b64encode(np.ascontiguousarray(a, dtype=dt).tobytes()).decode()
def i16(a, scale):
    a = np.nan_to_num(np.asarray(a, float) * scale, nan=-32768, posinf=32767, neginf=-32767)
    return np.clip(np.round(a), -32768, 32767).astype("<i2")
def pl(lines, nd=4): return [np.round(l, nd).tolist() for l in lines]

def admissible_roots(rho, A, r_obs, v_obs, r_sun, v_sun, GMs):
    a, d, ad, dd = A; ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(d), np.sin(d)
    n = np.array([cd * ca, cd * sa, sd]); ea = np.array([-sa, ca, 0]); ed = np.array([-sd * ca, -sd * sa, cd])
    out = []
    for r in rho:
        w = r * (ad * cd * ea + dd * ed); vrel = v_obs - v_sun; rr = r_obs + r * n - r_sun
        b = n @ vrel; c = (vrel + w) @ (vrel + w) - 2 * GMs / np.linalg.norm(rr); disc = b * b - c
        out.append((-b - np.sqrt(disc), -b + np.sqrt(disc)) if disc >= 0 else (np.nan, np.nan))
    return np.array(out)

def gauss_newton_log(P, i_rho, i_rhod, rho, rhod):
    r, rd = rho[i_rho], rhod[i_rhod]; A = P["A_obs"].copy(); w = P["w"]; log = []
    args = (P["tk"], P["robs"], P["a"], P["d"])
    for it in range(1, 7):
        nu = S.residual_vec(A, r, rd, *args, P["robs0"], P["vobs0"], P["t0"], P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15)
        B = S.jacobian(A, r, rd, S.FD_STEP, *args, P["robs0"], P["vobs0"], P["t0"], P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15)
        Nn = (B.T * w) @ B; dA = -np.linalg.solve(Nn, (B.T * w) @ nu)
        step = float(np.sqrt(dA @ Nn @ dA)); Q = float(np.sum(w * nu**2))
        cd = np.cos(P["d"][0])
        log.append(dict(it=it, Q=Q, step=step, dA=[dA[0] * cd / AS, dA[1] / AS, dA[2] * cd / AS / 1440 * 1.0, dA[3] / AS / 1440]))
        A = A + dA
        if step < 1e-6: break
    nu = S.residual_vec(A, r, rd, *args, P["robs0"], P["vobs0"], P["t0"], P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15)
    B = S.jacobian(A, r, rd, S.FD_STEP, *args, P["robs0"], P["vobs0"], P["t0"], P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15)
    cov = np.linalg.inv((B.T * w) @ B)
    Bd = B.copy(); Bd[:, 2:] *= 1440.0                      # -> arcsec per arcsec (cols 0,1) and per arcsec/min (cols 2,3)
    sd = np.sqrt(np.diag(cov)); cd = np.cos(P["d"][0])
    return dict(log=log, Qfinal=float(np.sum(w * nu**2)), B=np.round(Bd, 4).tolist(),
                sigA=[sd[0] / AS, sd[1] / AS, sd[2] / AS / 1440 * 1.0, sd[3] / AS / 1440], nu=(nu / AS).tolist())

out = dict(paper=dict(P4=4.4e-2, P7=1.0), const=dict(c=S.C_AUD, REarth_au=S.R_EARTH_AU, au_km=S.AU_KM, GMsun=S.GM[0], GMearth=S.GM[1]),
           station=stations["G96"], cases={})
for N in (4, 7):
    P = prepare(obs_all, N); dz = np.load(f"sr_n{N}_sigdefault.npz")
    rho, rhod, Q, m = dz["rho"], dz["rhod"], dz["Q"], float(dz["m"]); ok = dz["converged"]; E = dz["E"]
    t0 = P["t0"]; Re = S.R_EARTH_AU; sub = P["sub"]
    suf = "" if N == 4 else "_two_tracklets"
    cdem = json.load(open(f"curvature_demo{suf}.json")); ccmp = json.load(open(f"curvature_components{suf}.json"))
    span = (P["tk"][-1] - P["tk"][0]) * 1440
    # --- Sun state at t0, closed-form admissible region check
    st = np.array(sp.spkez(10, t0 * 86400, "J2000", "NONE", 0)[0]); r_sun = st[:3] / S.AU_KM; v_sun = st[3:] * 86400 / S.AU_KM
    roots = admissible_roots(rho, P["A_obs"], P["robs0"], P["vobs0"], r_sun, v_sun, S.GM[0])
    dev = []
    for i in range(0, len(rho), 5):                        # numerical E=0 crossings in rho_dot from the grid
        e = E[i]; s = np.where(np.sign(e[:-1]) * np.sign(e[1:]) < 0)[0]
        xs = [rhod[k] - e[k] * (rhod[k + 1] - rhod[k]) / (e[k + 1] - e[k]) for k in s]
        for x in xs:
            if np.isfinite(roots[i]).all(): dev.append(min(abs(x - roots[i, 0]), abs(x - roots[i, 1])))
    print(f"N={N}: closed-form vs numerical E=0 (rho_dot): max |diff| = {max(dev):.2e} au/d, median {np.median(dev):.1e}")
    # --- grid products
    flags = (E < 0).astype(np.uint8) | ((dz["dmin"] < Re).astype(np.uint8) << 1) | ((dz["dmin_sym"] < Re).astype(np.uint8) << 2) | (ok.astype(np.uint8) << 3)
    rms = np.sqrt(Q / m); lgr = np.where(ok, np.log10(rms), np.nan)
    ts_row = (t0 - rho / S.C_AUD)[:, None]
    tF = (dz["tmin"] - ts_row) * 24 * 10
    x = np.log10(rho)
    def cont(z, lev):
        z = np.ma.masked_invalid(z.T); g = contourpy.contour_generator(x, rhod, z); return pl(g.lines(lev), 4)
    contours = dict(rms={str(l): cont(np.where(ok, rms, np.nan), l) for l in (0.5, 1, 2, 3, 5, 10)}, E0=cont(E, 0.0),
                    imp_fwd=cont(dz["dmin"], Re), imp_sym=cont(dz["dmin_sym"], Re))
    # --- coarse-grid products: nu, dA, track, distance curves
    ci = np.arange(1, 200, 4); tf = np.linspace(-3, span + 4, 26)
    utc0 = Time(sub.utc.iloc[0], scale="utc"); utc_f = [(utc0 + TimeDelta(mm * 60, format="sec")).isot for mm in tf]
    tk_f = S.utc_to_tdb_days(utc_f); robs_f = np.array([S.observer_state("G96", u_, t, stations)[0] for u_, t in zip(utc_f, tk_f)])
    A_ref = P["A_obs"]; dref = P["d"][0]
    def offs(tk, a, dd):
        al = A_ref[0] + A_ref[2] * (tk - t0); dl = A_ref[1] + A_ref[3] * (tk - t0)
        return ((a - al + np.pi) % (2 * np.pi) - np.pi) * np.cos(dref) / AS, (dd - dl) / AS
    nuA = np.zeros((50, 50, 2 * N)); dAA = np.zeros((50, 50, 4)); trk = np.zeros((50, 50, 2 * len(tf))); dist = np.zeros((50, 50, 81))
    kk = np.arange(-40, 41) * 0.1
    for a_, i in enumerate(ci):
        for b_, j in enumerate(ci):
            A = dz["A"][i, j]; r_, rd_ = rho[i], rhod[j]
            nu = S.residual_vec(A, r_, rd_, P["tk"], P["robs"], P["a"], P["d"], P["robs0"], P["vobs0"], t0, P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15)
            nuA[a_, b_] = nu / AS
            cdl = np.cos(dref)
            dAA[a_, b_] = [((A[0] - A_ref[0] + np.pi) % (2 * np.pi) - np.pi) * cdl / AS, (A[1] - A_ref[1]) / AS, (A[2] - A_ref[2]) * cdl / AS / 1440, (A[3] - A_ref[3]) / AS / 1440]
            y, ts = S.attributable_to_state(A, r_, rd_, P["robs0"], P["vobs0"], t0)
            af, df = S.predict(y, ts, tk_f, robs_f, P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15, r_)
            xf, yf = offs(tk_f, af, df); trk[a_, b_] = np.concatenate([xf, yf])
            for sgn in (1, -1):
                yy = y.copy(); tt = ts
                for k in range(1, 41):
                    te = ts + sgn * 0.1 * k; yy = S.integrate(yy, tt, te, P["C"], S.GM, P["T0"], P["T1"], 1e-13, 1e-15, 0.05); tt = te
                    dist[a_, b_, 40 + sgn * k] = np.linalg.norm(yy[:3] - S.body_pos(P["C"], 1, tt, P["T0"], P["T1"])) * S.AU_KM
            dist[a_, b_, 40] = np.linalg.norm(y[:3] - S.body_pos(P["C"], 1, ts, P["T0"], P["T1"])) * S.AU_KM
    # --- observations + attributable cross-check + Gauss-Newton trace
    best = cdem["models"][0]
    gn = gauss_newton_log(P, best["i"], best["j"], rho, rhod)
    A_lin, cov, chi2, dof, resid, _ = S.linear_attributable(P["tk"], P["a"], P["d"], P["sig"], t0, P["a"][0], P["d"][0])
    pv = {}
    for tag, key in (("fwd", "dmin"), ("sym", "dmin_sym")):
        for sg in ("default", "1"):
            d2 = np.load(f"sr_n{N}_sig{sg}.npz"); w = np.where(d2["converged"], np.exp(-d2["Q"] / 2) * d2["rho"][:, None], 0.0)
            w = np.where(d2["E"] < 0, w, 0.0); w /= w.sum(); pv[f"{tag}_{sg}"] = float((w * (d2[key] < Re)).sum())
    out["cases"][str(N)] = dict(
        N=N, m=int(m), t0_utc=P["utc0"], span_min=span,
        obs=dict(utc=list(sub.utc), ra=sub.ra_deg.tolist(), dec=sub.dec_deg.tolist(), stn=list(sub.station), sigma=sub.sigma_arcsec.tolist(), trk=list(sub.trkid),
                 tmin=((P["tk"] - P["tk"][0]) * 1440).tolist(), tau_min=((P["tk"] - t0) * 1440).tolist()),
        check=dict(A=A_lin.tolist(), cov=cov.tolist(), chi2=chi2, dof=dof, resid=resid.tolist()),
        admiss=dict(r_obs=P["robs0"].tolist(), v_obs=P["vobs0"].tolist(), r_sun=r_sun.tolist(), v_sun=v_sun.tolist(), GMsun=S.GM[0],
                    max_dev=float(max(dev)), med_dev=float(np.median(dev))),
        rho=np.round(rho, 8).tolist(), rhod=np.round(rhod, 8).tolist(),
        grid=dict(lgrms=b64(i16(lgr, 1000)), flags=b64(flags, "u1"), lgdf=b64(i16(np.log10(dz["dmin"] * S.AU_KM), 1000)), tf=b64(i16(tF, 1)),
                  lgds=b64(i16(np.log10(dz["dmin_sym"] * S.AU_KM), 1000))),
        contours=contours, ci=ci.tolist(), tf=np.round(tf, 3).tolist(),
        coarse=dict(nu=b64(i16(np.clip(nuA, -300, 300), 100)), dA=b64(i16(dAA, 1000)), trk=b64(i16(np.clip(trk, -300, 300), 100)), dist=b64(i16(np.log10(dist), 1000))),
        gn=gn, demo=cdem, comp=ccmp, prob=pv, minQ=float(np.nanmin(np.where(ok, Q, np.nan))))
    print(f"N={N}: done; fwd/sym probs {pv}")
open("data.js", "w").write("export default " + json.dumps(out, separators=(",", ":")) + ";\n")
import os; print("data.js size [kB]:", os.path.getsize("data.js") // 1024)
