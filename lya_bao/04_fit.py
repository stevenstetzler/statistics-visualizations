"""Step 4: the BAO fit.

Vega (https://github.com/andreicuceu/vega, v1.8.1) fits the DESI DR1 baseline model to the four
released correlations (15,000 bins; 9,540 inside 10 < r < 180 h^-1 Mpc) with the released smoothed
covariance and distortion matrices.  The fit itself is run with vega_dr1/make_configs.py + run_vega.py
(see the README); this script reads its output and makes the figures.

 * Fig 13 : data vs best-fit model, as wedges, for the four correlations
 * Fig 14 : why the distortion matrix matters: the same fit with an identity matrix vs the real one
 * Fig 15 : the BAO parameters (alpha_par, alpha_perp): this fit, the published DR1 and DR2 results, eBOSS
 * Fig 16 : 1D profile likelihoods of alpha_par and alpha_perp (UNTESTED: needs the slow scans in vega_dr1, which were not completed)

Run:  LYA_BAO_DATA=/path/to/data python 04_fit.py
"""
import json
import os
import numpy as np
import fitsio
from matplotlib.patches import Ellipse

import desi_io as io
import desi_corr as dc
from plotstyle import plt, BLUE, ORANGE, AQUA, INK, SUB

HERE = os.path.dirname(os.path.abspath(__file__))
VEGA = os.path.join(HERE, "vega_dr1")
OUT = os.path.join(HERE, "figures")
VAC = os.path.join(io.DATA, "vac")
YELLOW = "#f2a600"
MU_EDGES = np.array([0.0, 0.5, 0.8, 0.95, 1.0001])
MU_LABELS = ["0 < |$\\mu$| < 0.5", "0.5 < |$\\mu$| < 0.8", "0.8 < |$\\mu$| < 0.95", "0.95 < |$\\mu$| < 1"]
MU_COLORS = [BLUE, ORANGE, AQUA, YELLOW]
R_EDGES = np.arange(0.0, 204.0, 4.0)
R_FID = 99.08
# (name, title, data size, offset of its block in the 15,000-bin global covariance, first data bin in Vega's arrays)
CORRS = [("lyaxlya", "Ly$\\alpha$(A) $\\times$ Ly$\\alpha$(A)", 2500, 0, 0),
         ("lyaxlyb", "Ly$\\alpha$(A) $\\times$ Ly$\\alpha$(B)", 2500, 2500, 0),
         ("lyaxqso", "Ly$\\alpha$(A) $\\times$ QSO", 5000, 5000, 1250),
         ("lybxqso", "Ly$\\alpha$(B) $\\times$ QSO", 5000, 10000, 1250)]
REL = {"lyaxlya": "lya_x_lya", "lyaxlyb": "lya_x_lyb", "lyaxqso": "qso_x_lya", "lybxqso": "qso_x_lyb"}

# Published results (alphas.txt of the DR2 paper's Zenodo figure data, record 15690869)
PUBLISHED = {"DESI DR1 (published)": (0.988, 0.020, 1.013, 0.023, -0.46),
             "DESI DR2 (the paper)": (1.002, 0.011, 0.995, 0.013, -0.46),
             "eBOSS DR16": (1.045, 0.021, 0.956, 0.028, -0.46)}
FID_DH, FID_DM = 8.6172, 39.1879             # fiducial D_H/r_d and D_M/r_d at z = 2.33 (Table I of the paper)


def load_fit(fn):
    f = fitsio.FITS(fn)
    out = {}
    for name, title, n, off, first in CORRS:
        d = f["MODEL_" + name.upper()].read()
        # Vega stores the data in the first n entries but the (distorted) model on a larger rp grid, so the
        # model entries belonging to the data bins start at `first` (checked: correlation 0.985, residual 1.02 sigma)
        out[name] = dict(model=d[name + "_MODEL"][first:first + n], data=d[name + "_DATA"][:n],
                         mask=d[name + "_MASK"][:n], hdr=f["MODEL_" + name.upper()].read_header())
    b = f["BESTFIT"].read()
    out["best"] = dict(names=[str(x).strip() for x in b["names"]], values=b["values"], errors=b["errors"], cov=b["covariance"],
                       hdr=f["BESTFIT"].read_header())
    return out


def released(name):
    d = fitsio.read(os.path.join(VAC, f"cf_{REL[name]}_exp.fits"), ext="COR")
    return d["RP"].astype(float), d["RT"].astype(float), d["DA"].astype(float)


def wedge_setup(name, off, n, cov):
    rp, rt, da = released(name)
    block = cov[off:off + n, off:off + n]
    d = np.diag(block)
    w = np.where(d > 0, 1.0 / np.maximum(d, 1e-300), 0.0)
    A, rmean = dc.wedge_matrix(rp, rt, w, MU_EDGES, R_EDGES)
    n_mu, n_r = A.shape[:2]
    Af = A.reshape(n_mu * n_r, -1)
    err = np.sqrt(np.clip(np.einsum("ij,jk,ik->i", Af, block, Af), 0, None)).reshape(n_mu, n_r)
    return Af, rmean, err, (n_mu, n_r), da


def draw_wedges(ax, rmean, shape, val_data, err, val_model=None, ms=3.2, rlo=12, rhi=178, models=None):
    n_mu, n_r = shape
    for m in range(n_mu):
        ok = np.isfinite(rmean[m]) & (rmean[m] > rlo) & (rmean[m] < rhi) & (err[m] > 0)
        o = np.argsort(rmean[m][ok]); r = rmean[m][ok][o]; s = r ** 2
        ax.errorbar(r, s * val_data[m][ok][o], s * err[m][ok][o], fmt="o", ms=ms, color=MU_COLORS[m], ecolor=MU_COLORS[m],
                    elinewidth=0.8, mec="white", mew=0.3, label=MU_LABELS[m])
        for style, mod in (models or {}).items():
            ax.plot(r, s * mod[m][ok][o], color=MU_COLORS[m] if style == "solid" else INK,
                    lw=1.5 if style == "solid" else 1.1, ls="-" if style == "solid" else "--")
    ax.axvline(R_FID, color=SUB, lw=0.7, ls=":")


# ---------------------------------------------------------------------------------- Fig 13
def fig_wedges(fit, cov):
    fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.0), gridspec_kw={"hspace": 0.28, "wspace": 0.22})
    stats = {}
    for k, (name, title, n, off, first) in enumerate(CORRS):
        a = ax.flat[k]
        Af, rmean, err, shape, da = wedge_setup(name, off, n, cov)
        vd = (Af @ fit[name]["data"]).reshape(shape)
        vm = (Af @ fit[name]["model"]).reshape(shape)
        draw_wedges(a, rmean, shape, vd, err, models={"solid": vm})
        h = fit[name]["hdr"]
        a.set_title(f"{title}   $\\chi^2$/N = {h['chisq']:.0f}/{h['masked_size']}", loc="left", fontsize=10, color=INK)
        a.set_xlabel("$r$ [$h^{-1}$ Mpc]"); a.set_ylabel("$r^2\\xi(r)$ [$h^{-2}$ Mpc$^2$]")
        if k == 0:
            handles, labels = a.get_legend_handles_labels()
        stats[name] = dict(chisq=float(h["chisq"]), n=int(h["masked_size"]), pte=float(h["p_value"]))
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.02))
    fig.savefig(os.path.join(OUT, "fig13_fit_wedges.png")); plt.close(fig)
    return stats


# ---------------------------------------------------------------------------------- Fig 14
def fig_identity(fit, fit_id, cov):
    name, title, n, off, first = CORRS[0]
    Af, rmean, err, shape, da = wedge_setup(name, off, n, cov)
    vd = (Af @ fit[name]["data"]).reshape(shape)
    v_ok = (Af @ fit[name]["model"]).reshape(shape)
    v_id = (Af @ fit_id[name]["model"]).reshape(shape)
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2), gridspec_kw={"wspace": 0.25})
    for a, m, t in ((ax[0], 3, "0.95 < |$\\mu$| < 1 (along the line of sight)"), (ax[1], 2, "0.8 < |$\\mu$| < 0.95")):
        ok = np.isfinite(rmean[m]) & (rmean[m] > 12) & (rmean[m] < 178) & (err[m] > 0)
        o = np.argsort(rmean[m][ok]); r = rmean[m][ok][o]; s = r ** 2
        a.errorbar(r, s * vd[m][ok][o], s * err[m][ok][o], fmt="o", ms=3.4, color=MU_COLORS[m], ecolor=MU_COLORS[m], elinewidth=0.8,
                   mec="white", mew=0.3, label="data")
        a.plot(r, s * v_id[m][ok][o], color=INK, lw=1.3, ls="--", label="best fit with an identity 'distortion matrix'")
        a.plot(r, s * v_ok[m][ok][o], color=MU_COLORS[m], lw=1.8, label="best fit with the real distortion matrix")
        a.set_title(t, loc="left", fontsize=10, color=INK); a.set_xlabel("$r$ [$h^{-1}$ Mpc]"); a.set_ylabel("$r^2\\xi(r)$ [$h^{-2}$ Mpc$^2$]")
        a.axvline(R_FID, color=SUB, lw=0.7, ls=":")
        if m == 3:
            a.legend(frameon=False, fontsize=8, loc="upper center")
    fig.savefig(os.path.join(OUT, "fig14_distortion_matrix.png")); plt.close(fig)
    return dict(chi2_identity=float(fit_id["best"]["hdr"]["FVAL"]), chi2_real=float(fit["best"]["hdr"]["FVAL"]))


# ---------------------------------------------------------------------------------- Fig 15
def ellipse(ax, mean, sig1, sig2, rho, color, ls="-", fill=False, label=None, lw=1.6, alpha=1.0):
    cov = np.array([[sig1 ** 2, rho * sig1 * sig2], [rho * sig1 * sig2, sig2 ** 2]])
    val, vec = np.linalg.eigh(cov)
    ang = np.degrees(np.arctan2(vec[1, 1], vec[0, 1]))
    for k, (dchi, a_) in enumerate(((2.30, 0.9), (6.18, 0.45))):          # 68% and 95% for 2 parameters
        w, h = 2 * np.sqrt(val[1] * dchi), 2 * np.sqrt(val[0] * dchi)
        ax.add_patch(Ellipse(mean, w, h, angle=ang, facecolor=color if fill else "none", edgecolor=color, ls=ls, lw=lw,
                             alpha=(0.35 if fill and k == 0 else 0.18 if fill else a_ * alpha), label=label if k == 0 else None))
    ax.plot(*mean, "o" if fill else "+", color=color, ms=4 if fill else 8, mew=1.4)


def fig_alpha(fit):
    b = fit["best"]
    i, j = b["names"].index("ap"), b["names"].index("at")
    mean = (b["values"][i], b["values"][j]); s1, s2 = b["errors"][i], b["errors"][j]
    rho = b["cov"][i, j] / (s1 * s2)
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    ellipse(ax, (PUBLISHED["eBOSS DR16"][0], PUBLISHED["eBOSS DR16"][2]), PUBLISHED["eBOSS DR16"][1], PUBLISHED["eBOSS DR16"][3],
            PUBLISHED["eBOSS DR16"][4], SUB, ls="--", label="eBOSS DR16")
    ellipse(ax, (PUBLISHED["DESI DR2 (the paper)"][0], PUBLISHED["DESI DR2 (the paper)"][2]), PUBLISHED["DESI DR2 (the paper)"][1],
            PUBLISHED["DESI DR2 (the paper)"][3], PUBLISHED["DESI DR2 (the paper)"][4], AQUA, fill=True, label="DESI DR2 (the paper, published)")
    ellipse(ax, mean, s1, s2, rho, BLUE, fill=True, label="DESI DR1, this fit (public data)")
    p = PUBLISHED["DESI DR1 (published)"]
    ellipse(ax, (p[0], p[2]), p[1], p[3], p[4], ORANGE, ls="--", lw=1.8, label="DESI DR1 (published)")
    ax.axvline(1, color=SUB, lw=0.6, ls=":"); ax.axhline(1, color=SUB, lw=0.6, ls=":")
    ax.set_xlim(0.9, 1.1); ax.set_ylim(0.9, 1.1)
    ax.set_xlabel("$\\alpha_\\parallel$"); ax.set_ylabel("$\\alpha_\\perp$")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_aspect("equal")
    fig.savefig(os.path.join(OUT, "fig15_alpha_plane.png")); plt.close(fig)
    dh, dm = mean[0] * FID_DH, mean[1] * FID_DM
    return dict(ap=float(mean[0]), ap_err=float(s1), at=float(mean[1]), at_err=float(s2), rho=float(rho),
                DH_rd=float(dh), DH_rd_err=float(s1 * FID_DH), DM_rd=float(dm), DM_rd_err=float(s2 * FID_DM))


# ---------------------------------------------------------------------------------- Fig 16
def read_scan(par):
    fn = os.path.join(VEGA, "results", f"scan_{par}.fits")
    if not os.path.exists(fn):
        return None
    f = fitsio.FITS(fn)
    for h in f[1:]:
        if "SCAN" in h.get_extname().upper():
            d = h.read()
            return d
    return None


def fig_profiles(fit):
    scans = {p: read_scan(p) for p in ("ap", "at")}
    if all(v is None for v in scans.values()):
        return None
    b = fit["best"]
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0), gridspec_kw={"wspace": 0.28})
    out = {}
    for a, (p, label) in zip(ax, (("ap", "$\\alpha_\\parallel$"), ("at", "$\\alpha_\\perp$"))):
        d = scans[p]
        if d is None:
            continue
        names = d.dtype.names
        x = d[p] if p in names else d[names[0]]
        y = d["chi2"] if "chi2" in names else d[names[-1]]
        y = y - y.min()
        k = b["names"].index(p)
        xs = np.linspace(x.min(), x.max(), 200)
        a.plot(xs, ((xs - b["values"][k]) / b["errors"][k]) ** 2, color=SUB, lw=1, ls="--", label="parabola from the fit's error")
        a.plot(x, y, "o-", color=BLUE, ms=5, label="profile likelihood")
        for lvl in (1, 4):
            a.axhline(lvl, color=SUB, lw=0.6, ls=":")
        a.set_xlabel(label); a.set_ylabel("$\\Delta\\chi^2$"); a.set_ylim(-0.3, 10)
        a.legend(frameon=False, fontsize=8, loc="upper center")
        # 68% interval from the profile (linear interpolation)
        xx = np.linspace(x.min(), x.max(), 4000); yy = np.interp(xx, x, y)
        below = xx[yy < 1]
        out[p] = dict(best=float(xx[np.argmin(yy)]), lo=float(below.min()), hi=float(below.max()))
    fig.savefig(os.path.join(OUT, "fig16_profiles.png")); plt.close(fig)
    return out


if __name__ == "__main__":
    summary = {}
    cov = fitsio.read(os.path.join(VAC, "full-covariance-smoothed.fits"), ext=1)["COV"]      # float64, 15000 x 15000
    fit = load_fit(os.path.join(VEGA, "results", "baseline.fits"))
    h = fit["best"]["hdr"]
    summary["fit"] = dict(chi2=float(h["FVAL"]), ndata=int(h["NDATA"]), nfit=int(h["NFITPAR"]), pte=float(h["PVALUE"]))
    summary["parameters"] = {n: dict(value=float(v), error=float(e)) for n, v, e in
                             zip(fit["best"]["names"], fit["best"]["values"], fit["best"]["errors"])}
    summary["per_correlation"] = fig_wedges(fit, cov)
    fit_id = load_fit(os.path.join(VEGA, "results_identity_dm", "baseline.fits"))
    summary["identity_dm"] = fig_identity(fit, fit_id, cov)
    summary["alpha"] = fig_alpha(fit)
    summary["profiles"] = fig_profiles(fit)
    print(json.dumps(summary, indent=1, default=float))
    json.dump(summary, open(os.path.join(OUT, "step4_summary.json"), "w"), indent=1, default=float)
