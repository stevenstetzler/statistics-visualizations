"""Step 3: from the delta field to correlation functions.

 * Fig 8  : the geometry that turns a pair of forest pixels into (r_par, r_perp)
 * Fig 9  : DESI's released DR1 data vector (the four correlations) shown as wedges
 * Fig 10 : the Lya x Lya correlation in 2D: released (all of DR1) vs recomputed on a sky patch
 * Fig 11 : the same as wedges, with errors from subsampling over healpix pixels
 * Fig 12 : how the noise falls with area, and a z-score test of patch vs released

The patch is the 66 healpix pixels (nside 16) within 20 degrees of our example pixel; it was run
with picca v9.0.0 (15.6 min on 4 cores) and independently re-implemented in desi_corr.py, which
agrees with picca to machine precision on the 7-pixel patch.

Run:  LYA_BAO_DATA=/path/to/data python 03_correlations.py
"""
import json
import os
import numpy as np
import fitsio

import desi_io as io
import desi_corr as dc
from cache_patches import patch
from plotstyle import plt, BLUE, ORANGE, AQUA, INK, SUB

OUT = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(OUT, exist_ok=True)
VAC = os.path.join(io.DATA, "vac")
CFOUT = os.path.join(io.DATA, "cf_out")
YELLOW = "#f2a600"
MU_EDGES = np.array([0.0, 0.5, 0.8, 0.95, 1.0001])          # |mu| wedges, as in the paper
MU_LABELS = ["0 < |mu| < 0.5", "0.5 < |mu| < 0.8", "0.8 < |mu| < 0.95", "0.95 < |mu| < 1"]
MU_COLORS = [BLUE, ORANGE, AQUA, YELLOW]
R_EDGES = np.arange(0.0, 204.0, 4.0)                         # wedge r bins: 4 h^-1 Mpc
R_FID = 99.08                                                # sound horizon, h^-1 Mpc (Table I of the paper)
CORRS = [("lya_x_lya", "Ly$\\alpha$(A) $\\times$ Ly$\\alpha$(A)"), ("lya_x_lyb", "Ly$\\alpha$(A) $\\times$ Ly$\\alpha$(B)"),
         ("qso_x_lya", "Ly$\\alpha$(A) $\\times$ QSO"), ("qso_x_lyb", "Ly$\\alpha$(B) $\\times$ QSO")]


# ---------------------------------------------------------------------------- loading
def load_released(name):
    f = fitsio.FITS(os.path.join(VAC, f"cf_{name}_exp.fits"))
    d = f["COR"].read()
    return dict(xi=d["DA"].astype(float), rp=d["RP"].astype(float), rt=d["RT"].astype(float),
                z=d["Z"].astype(float), nb=d["NB"], cov=d["CO"].astype(float))


def load_picca(fn):
    f = fitsio.FITS(fn)
    att, cor = f["ATTRI"].read(), f["COR"].read()
    return dict(healpix=cor["HEALPID"], W=cor["WE"].astype(float), xi_hp=cor["DA_BLIND"].astype(float),
                rp=att["RP"].astype(float), rt=att["RT"].astype(float), z=att["Z"].astype(float), nb=att["NB"])


def wedges(A_flat, xi, cov):
    """Wedge values and 1-sigma errors for the linear map A_flat (n_cells x n_bins)."""
    val = A_flat @ xi
    err = np.sqrt(np.clip(np.einsum("ij,jk,ik->i", A_flat, cov, A_flat), 0, None))
    return val, err


# ---------------------------------------------------------------------------- Fig 8
def fig_geometry():
    cosmo = dc.Cosmo()
    z1, z2, theta = 2.38, 2.30, np.radians(0.9)
    r1, r2 = float(cosmo.r_comov(z1)), float(cosmo.r_comov(z2))
    rpar = abs((r1 - r2) * np.cos(theta / 2))
    rperp = (r1 + r2) * np.sin(theta / 2)
    # schematic (angle exaggerated): observer at the origin, mean line of sight along +x
    half = np.radians(17.0)
    d1, d2 = 1.0, 0.72
    P1 = d1 * np.array([np.cos(half), np.sin(half)])
    P2 = d2 * np.array([np.cos(half), -np.sin(half)])
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.02})
    a = ax[0]
    a.set_aspect("equal"); a.axis("off")
    a.set_xlim(-0.2, 1.8); a.set_ylim(-0.58, 0.58)
    for ang, c in ((half, BLUE), (-half, ORANGE)):
        a.plot([0, 1.22 * np.cos(ang)], [0, 1.22 * np.sin(ang)], color=c, lw=1.4)
    a.plot([0, 1.25], [0, 0], color=SUB, lw=0.9, ls="--")
    a.text(0.62, 0.012, "mean line of sight", color=SUB, fontsize=8.5, ha="center", va="bottom")
    a.plot(*P1, "o", color=BLUE, ms=8, zorder=3); a.plot(*P2, "o", color=ORANGE, ms=8, zorder=3)
    a.plot(0, 0, "o", color=INK, ms=8, zorder=3); a.text(-0.03, -0.06, "observer", ha="right", color=INK)
    a.text(P1[0] - 0.03, P1[1] + 0.05, "pixel 1, at comoving\ndistance $r_1$", color=BLUE, fontsize=9, ha="right")
    a.text(P2[0] - 0.05, P2[1] - 0.03, "pixel 2, $r_2$", color=ORANGE, fontsize=9, ha="right", va="top")
    a.plot([P1[0], P2[0]], [P1[1], P2[1]], color=INK, lw=1.3)
    # r_par: dimension line below the rays; r_perp: dimension line to the right
    y0, x0, t = -0.42, P1[0] + 0.13, 0.015
    a.plot([P2[0], P2[0]], [P2[1] - 0.02, y0], color=SUB, lw=0.8, ls=":")
    a.plot([P1[0], P1[0]], [P2[1], y0], color=SUB, lw=0.8, ls=":")
    a.plot([P2[0], P1[0]], [y0, y0], color=INK, lw=1.1)
    a.plot([P2[0], P2[0]], [y0 - t, y0 + t], color=INK, lw=1.1); a.plot([P1[0], P1[0]], [y0 - t, y0 + t], color=INK, lw=1.1)
    a.text((P1[0] + P2[0]) / 2, y0 - 0.035, "$r_\\parallel=|r_1-r_2|\\cos(\\theta/2)$", ha="center", va="top", color=INK, fontsize=9)
    a.plot([P1[0], x0 + 0.02], [P1[1], P1[1]], color=SUB, lw=0.8, ls=":")
    a.plot([P1[0], x0 + 0.02], [P2[1], P2[1]], color=SUB, lw=0.8, ls=":")
    a.plot([x0, x0], [P2[1], P1[1]], color=INK, lw=1.1)
    a.plot([x0 - t, x0 + t], [P2[1], P2[1]], color=INK, lw=1.1); a.plot([x0 - t, x0 + t], [P1[1], P1[1]], color=INK, lw=1.1)
    a.text(x0 + 0.04, (P1[1] + P2[1]) / 2, "$r_\\perp=(r_1+r_2)\\sin(\\theta/2)$", ha="left", va="center", color=INK, fontsize=9)
    arc = np.linspace(-half, half, 30)
    a.plot(0.3 * np.cos(arc), 0.3 * np.sin(arc), color=SUB, lw=0.9)
    a.text(0.33, 0.0, "$\\theta$", color=SUB, fontsize=11, va="center", ha="left")
    a.set_title("(a) one pair of forest pixels (angle exaggerated)", loc="left", fontsize=10, color=INK)
    b = ax[1]; b.axis("off")
    txt = (f"worked example, true numbers\n\n"
           f"pixel 1: $z$ = {z1:.2f}  ->  $r_1$ = {r1:,.0f} $h^{{-1}}$Mpc\n"
           f"pixel 2: $z$ = {z2:.2f}  ->  $r_2$ = {r2:,.0f} $h^{{-1}}$Mpc\n"
           f"angle between sightlines: {np.degrees(theta):.1f}$^\\circ$\n\n"
           f"$r_\\parallel$ = {rpar:.1f} $h^{{-1}}$Mpc\n"
           f"$r_\\perp$ = {rperp:.1f} $h^{{-1}}$Mpc\n\n"
           f"-> bin ({int(rpar // 4)}, {int(rperp // 4)}) of the 50 $\\times$ 50 grid\n"
           f"(4 $h^{{-1}}$Mpc bins up to 200)\n\n"
           f"The pair adds $w_1 w_2\\,\\delta_1\\delta_2$ to that bin's\n"
           f"numerator and $w_1 w_2$ to its denominator.")
    b.text(0.02, 0.97, txt, va="top", fontsize=10, color=INK, linespacing=1.5)
    fig.savefig(os.path.join(OUT, "fig08_geometry.png")); plt.close(fig)
    return dict(r1=r1, r2=r2, rpar=float(rpar), rperp=float(rperp))


# ---------------------------------------------------------------------------- Fig 9
def fig_released(rel):
    fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.0), gridspec_kw={"hspace": 0.28, "wspace": 0.22})
    info = {}
    for k, (name, title) in enumerate(CORRS):
        a = ax.flat[k]
        d = rel[name]
        w = np.where(np.diag(d["cov"]) > 0, 1.0 / np.maximum(np.diag(d["cov"]), 1e-300), 0.0)
        A, rmean = dc.wedge_matrix(d["rp"], d["rt"], w, MU_EDGES, R_EDGES)
        n_mu, n_r = A.shape[:2]
        val, err = wedges(A.reshape(n_mu * n_r, -1), d["xi"], d["cov"])
        val, err = val.reshape(n_mu, n_r), err.reshape(n_mu, n_r)
        for m in range(n_mu):
            ok = np.isfinite(rmean[m]) & (rmean[m] > 10) & (rmean[m] < 185) & (err[m] > 0)
            r = rmean[m][ok]
            s = r ** 2
            order = np.argsort(r)
            a.errorbar(r[order], (s * val[m][ok])[order], (s * err[m][ok])[order], fmt="o", ms=3.2,
                       color=MU_COLORS[m], ecolor=MU_COLORS[m], elinewidth=0.8, mec="white", mew=0.3,
                       label=MU_LABELS[m].replace("mu", "$\\mu$"))
        a.axvline(R_FID, color=SUB, lw=0.8, ls="--")
        a.set_title(title, loc="left", fontsize=10, color=INK)
        a.set_xlabel("$r$ [$h^{-1}$ Mpc]"); a.set_ylabel("$r^2\\xi(r)$ [$h^{-2}$ Mpc$^2$]")
        if k == 0:
            handles, labels = a.get_legend_handles_labels()
        a.text(R_FID + 1.5, a.get_ylim()[1] - 0.04 * (a.get_ylim()[1] - a.get_ylim()[0]), "$r_d$", color=SUB, fontsize=9, va="top")
        info[name] = dict(n_bins=int(d["xi"].size))
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.02))
    fig.savefig(os.path.join(OUT, "fig09_released_wedges.png")); plt.close(fig)
    return info


# ---------------------------------------------------------------------------- patches
def get_patches():
    p6, p12 = patch(6), patch(12)
    p20 = load_picca(os.path.join(CFOUT, "cf_r20.fits"))
    pt = {}
    for R, d in ((6, p6), (12, p12)):
        pt[R] = dict(healpix=d["healpix"], W=d["W"], xi_hp=d["xi_hp"], rp=d["rp"], rt=d["rt"], z=d["z"], nb=d["nb"])
    pt[20] = p20
    for R, d in pt.items():
        d["w_tot"] = d["W"].sum(0)
        ok = d["w_tot"] > 0
        d["xi"] = np.zeros_like(d["w_tot"]); d["xi"][ok] = (d["xi_hp"] * d["W"]).sum(0)[ok] / d["w_tot"][ok]
        d["cov"] = dc.subsample_covariance(d["xi_hp"], d["W"])
        d["n_hp"] = d["healpix"].size
        d["n_contrib"] = (d["W"] > 0).sum(0)
    return pt


def map2d(vals, shape=(50, 50)):
    return vals.reshape(shape)       # index = rt_bin + 50 * rp_bin  ->  [rp, rt]


# ---------------------------------------------------------------------------- Fig 10
def fig_maps(rel, p20):
    d = rel["lya_x_lya"]
    ok = (p20["n_contrib"] >= 30) & (p20["w_tot"] > 0)
    r2 = (np.hypot(d["rp"], d["rt"]) ** 2)
    sig = np.sqrt(np.clip(np.diag(p20["cov"]), 0, None))
    z = np.full(2500, np.nan); good = ok & (sig > 0)
    z[good] = (p20["xi"][good] - d["xi"][good]) / sig[good]
    xr = np.where(np.isfinite(r2), d["xi"] * r2, np.nan)
    xp = np.where(ok, p20["xi"] * r2, np.nan)
    edges = np.linspace(0, 200, 51)
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.3), gridspec_kw={"wspace": 0.6})
    v = 1.0
    for a, arr, title, vm, cmap in ((ax[0], xr, "(a) released DR1: all 1,028 healpix", v, "RdBu_r"),
                                    (ax[1], xp, "(b) recomputed: 66 healpix", v, "RdBu_r"),
                                    (ax[2], z, "(c) (patch $-$ released) / $\\sigma_{\\rm patch}$", 4, "RdBu_r")):
        m = a.pcolormesh(edges, edges, map2d(arr), cmap=cmap, vmin=-vm, vmax=vm, shading="flat", rasterized=True)
        a.set_xlabel("$r_\\perp$ [$h^{-1}$ Mpc]"); a.set_ylabel("$r_\\parallel$ [$h^{-1}$ Mpc]")
        a.set_title(title, loc="left", fontsize=10, color=INK); a.set_aspect("equal"); a.grid(False)
        cb = plt.colorbar(m, ax=a, fraction=0.046, pad=0.03)
        cb.set_label("$r^2\\xi$ [$h^{-2}$ Mpc$^2$]" if a is not ax[2] else "z-score")
    fig.savefig(os.path.join(OUT, "fig10_maps.png")); plt.close(fig)
    return dict(z_mean=float(np.nanmean(z)), z_std=float(np.nanstd(z)), n_bins=int(good.sum()))


# ---------------------------------------------------------------------------- Fig 11
def fig_wedge_compare(rel, pt):
    d = rel["lya_x_lya"]; p = pt[20]
    A, rmean = dc.wedge_matrix(p["rp"], p["rt"], p["w_tot"], MU_EDGES, R_EDGES)       # patch weights for both
    n_mu, n_r = A.shape[:2]
    Af = A.reshape(n_mu * n_r, -1)
    vp, ep = wedges(Af, p["xi"], p["cov"])
    vr, er = wedges(Af, d["xi"], d["cov"])
    vp, ep, vr, er = (x.reshape(n_mu, n_r) for x in (vp, ep, vr, er))
    fig, ax = plt.subplots(2, 2, figsize=(11.5, 7.6), gridspec_kw={"hspace": 0.3, "wspace": 0.24})
    chi = []
    for m in range(n_mu):
        a = ax.flat[m]
        ok = np.isfinite(rmean[m]) & (rmean[m] > 10) & (rmean[m] < 180) & (ep[m] > 0) & (er[m] > 0)
        r = rmean[m][ok]; s = r ** 2
        o = np.argsort(r)
        r, s = r[o], s[o]
        v_r, e_r, v_p, e_p = vr[m][ok][o], er[m][ok][o], vp[m][ok][o], ep[m][ok][o]
        a.fill_between(r, s * (v_r - e_r), s * (v_r + e_r), color="#b9c4d0", alpha=0.7, lw=0,
                       label="released DR1 (all pixels), $\\pm1\\sigma$")
        a.plot(r, s * v_r, color=INK, lw=1.2)
        a.errorbar(r, s * v_p, s * e_p, fmt="o", ms=3.2, color=MU_COLORS[m], ecolor=MU_COLORS[m],
                   elinewidth=0.8, mec="white", mew=0.3, label="recomputed on 66 healpix, $\\pm1\\sigma$")
        a.axhline(0, color=SUB, lw=0.5)
        a.axvline(R_FID, color=SUB, lw=0.8, ls="--")
        a.set_title(MU_LABELS[m].replace("mu", "$\\mu$"), loc="left", fontsize=10, color=INK)
        a.set_xlabel("$r$ [$h^{-1}$ Mpc]"); a.set_ylabel("$r^2\\xi(r)$ [$h^{-2}$ Mpc$^2$]")
        if m == 0:
            a.legend(frameon=False, fontsize=7.5, loc="lower left")
        zz = ((vp[m] - vr[m]) / ep[m])[ok & (rmean[m] > 20) & (rmean[m] < 160)]
        chi.append(zz)
    fig.savefig(os.path.join(OUT, "fig11_wedges_patch.png")); plt.close(fig)
    zz = np.concatenate(chi)
    return dict(n_points=int(zz.size), chi2_per_point=float(np.mean(zz ** 2)), z_mean=float(zz.mean()))


# ---------------------------------------------------------------------------- Fig 12
def fig_scaling(rel, pt):
    d = rel["lya_x_lya"]
    r = np.hypot(d["rp"], d["rt"])
    sel = (r > 20) & (r < 80)
    sig_rel = np.sqrt(np.diag(d["cov"]))
    n_full = 1028
    pts = []
    for R in (6, 12, 20):
        p = pt[R]
        sig = np.sqrt(np.clip(np.diag(p["cov"]), 0, None))
        good = sel & (p["n_contrib"] >= max(3, int(0.5 * p["n_hp"]))) & (sig > 0) & (sig_rel > 0)
        pts.append((p["n_hp"], np.median(sig[good]), np.median(sig[good] / sig_rel[good]), int(good.sum())))
    n = np.array([x[0] for x in pts]); s = np.array([x[1] for x in pts])
    s_full = float(np.median(sig_rel[sel & (sig_rel > 0)]))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"wspace": 0.3})
    a = ax[0]
    xs = np.logspace(np.log10(5), np.log10(1500), 50)
    a.plot(xs, s_full * np.sqrt(n_full / xs), color=SUB, lw=1, ls="--", label="$\\propto N^{-1/2}$, anchored at the full sample")
    a.plot(n, s, "o", color=BLUE, ms=8, mec="white", label="recomputed patches (7, 23, 66 healpix)")
    a.plot([n_full], [s_full], "s", color=ORANGE, ms=8, mec="white", label="released DR1 (1,028 healpix)")
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel("number of healpix pixels"); a.set_ylabel("median per-bin error $\\sigma_\\xi$ ($20<r<80\\ h^{-1}$Mpc)")
    a.set_title("(a) noise falls as the area grows", loc="left", fontsize=10, color=INK)
    a.legend(frameon=False, fontsize=8, loc="upper right")
    b = ax[1]
    p = pt[20]
    ok = (p["n_contrib"] >= 30) & (p["w_tot"] > 0)
    sig = np.sqrt(np.clip(np.diag(p["cov"]), 0, None))
    good = ok & (sig > 0)
    z = (p["xi"][good] - d["xi"][good]) / sig[good]
    zc = np.clip(z, -6, 6)
    b.hist(zc, bins=np.linspace(-6, 6, 61), density=True, color=BLUE)
    x = np.linspace(-6, 6, 300)
    b.plot(x, np.exp(-x ** 2 / 2) / np.sqrt(2 * np.pi), color=ORANGE, lw=1.6, label="unit Gaussian")
    b.set_xlabel("(patch $-$ released) / $\\sigma_{\\rm patch}$   (clipped at $\\pm6$)"); b.set_ylabel("probability density")
    b.set_title(f"(b) {z.size:,} bins of the 66-healpix patch", loc="left", fontsize=10, color=INK)
    b.legend(frameon=False, fontsize=8, loc="upper right")
    b.text(0.03, 0.95, f"mean {z.mean():+.2f}\nstd {z.std():.2f}", transform=b.transAxes, va="top", fontsize=9, color=INK)
    fig.savefig(os.path.join(OUT, "fig12_scaling_consistency.png")); plt.close(fig)
    return dict(points=[dict(n_hp=int(a_), sigma=float(b_), ratio_to_full=float(c_), n_bins=int(e_)) for a_, b_, c_, e_ in pts],
                sigma_full=s_full, z_mean=float(z.mean()), z_std=float(z.std()), z_frac_gt3=float(np.mean(np.abs(z) > 3)), n_z=int(z.size))


if __name__ == "__main__":
    summary = {}
    rel = {name: load_released(name) for name, _ in CORRS}
    summary["geometry"] = fig_geometry()
    summary["released"] = fig_released(rel)
    pt = get_patches()
    summary["patches"] = {R: dict(n_hp=int(d["n_hp"]), total_weight=float(d["w_tot"].sum()),
                                  n_bins_with_data=int((d["w_tot"] > 0).sum())) for R, d in pt.items()}
    # the recomputed patches use the same bins as the release: check
    r_rel = rel["lya_x_lya"]
    both = (pt[20]["w_tot"] > 0) & (r_rel["nb"] > 0)
    summary["bin_alignment_max_drp"] = float(np.abs(pt[20]["rp"][both] - r_rel["rp"][both]).max())
    summary["maps"] = fig_maps(rel, pt[20])
    summary["wedge_compare"] = fig_wedge_compare(rel, pt)
    summary["scaling"] = fig_scaling(rel, pt)
    print(json.dumps(summary, indent=1, default=float))
    json.dump(summary, open(os.path.join(OUT, "step3_summary.json"), "w"), indent=1, default=float)
