"""Step 2: from coadded spectra to the flux-transmission field delta.

Runs the picca-v9.0.0-style pipeline in desi_delta.py on every z>2.1 quasar of
DR1 healpix 10351 and checks it against DESI's published delta file for the
same sky region (RING nside-16 pixel 772).

Run:  LYA_BAO_DATA=/path/to/data python 02_deltas.py
"""
import json
import os
import numpy as np
import fitsio

import desi_io as io
import desi_delta as dd
from plotstyle import plt, BLUE, ORANGE, AQUA, INK, SUB

PIX, DELTA_FILE = 10351, "delta-772.fits.gz"
TARGET = 39632930871445796
OUT = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(OUT, exist_ok=True)
VAC = os.path.join(io.DATA, "vac")


def load_dla_catalog():
    d = fitsio.read(os.path.join(VAC, "dla_cnngp.fits"))
    # the cuts quoted in picca_delta.ini for the DR1 baseline
    keep = ((d["CNN_DLA_CONFIDENCE"] > 0.5) & (d["GP_DLA_CONFIDENCE"] > 0.5) &
            (d["GP_NHI"] > 20.3) & (d["S2N"] > 3))
    return d[keep]


def run():
    cat = io.load_qso_catalog(PIX)
    hi = cat[cat["Z"] > 2.1]
    g = dd.GlobalFunctions(VAC)
    masks = dd.Masks(VAC, cat, load_dla_catalog())
    co = io.Spectra(os.path.join(io.DATA, f"hp{PIX}", f"coadd-main-dark-{PIX}.fits"))
    rows = [co.row(t)[0] for t in hi["TARGETID"]]
    forests, rejected = dd.process(co, rows, zip(hi["TARGETID"], hi["Z"]), g, masks)
    run.window_pixels = int(sum(dd.build_forest(co, r, t, z).idx.size for r, t, z in zip(rows, hi["TARGETID"], hi["Z"])
                                if dd.build_forest(co, r, t, z) is not None))
    return cat, hi, g, masks, co, forests, rejected


def compare_with_public(forests, g):
    """Pixel-by-pixel comparison with the public delta file; returns arrays + summary."""
    pf = fitsio.FITS(os.path.join(VAC, DELTA_FILE))
    lam, meta = pf["LAMBDA"].read(), pf["METADATA"].read()
    DEL, W, C = pf["DELTA_BLIND"].read(), pf["WEIGHT"].read(), pf["CONT"].read()
    assert np.allclose(lam, dd.GRID)
    pos = {int(t): i for i, t in enumerate(meta["TARGETID"])}
    fpos = {int(l): i for i, l in enumerate(g.fit_metadata["LOS_ID"])}
    rec, px_mine, px_pub = [], [], []
    for f in forests:
        j, k = pos[f.targetid], fpos[f.targetid]
        pub_w = W[j] > 0
        mine_w = np.zeros(lam.size, bool)
        mine_w[f.idx[f.weight > 0]] = True
        both = pub_w & mine_w
        md, mw, mc = (np.zeros(lam.size) for _ in range(3))
        md[f.idx], mw[f.idx], mc[f.idx] = f.delta, f.weight, f.cont
        rec.append(dict(
            targetid=f.targetid,
            same_pixels=bool((pub_w == mine_w).all()),
            n_pub_only=int((pub_w & ~mine_w).sum()), n_mine_only=int((mine_w & ~pub_w).sum()),
            max_ddelta=float(np.abs(md[both] - DEL[j][both]).max()),
            max_rel_dw=float(np.abs(mw[both] / W[j][both] - 1).max()),
            max_rel_dc=float(np.abs(mc[both] / C[j][both] - 1).max()),
            a_mine=f.a, a_pub=float(g.fit_metadata["ZERO_POINT"][k]),
            b_mine=f.b, b_pub=float(g.fit_metadata["SLOPE"][k])))
        px_mine.append(md[both]); px_pub.append(DEL[j][both])
    return rec, np.concatenate(px_mine), np.concatenate(px_pub), (lam, meta, DEL, W, C, pos)


# ------------------------------------------------------------------ Fig 4
def fig_continuum(co, hi, g, masks, forests, pub):
    lam_g, meta, DEL, W, C, pos = pub
    z = float(hi["Z"][hi["TARGETID"] == TARGET][0])
    f = next(x for x in forests if x.targetid == TARGET)
    f0 = dd.build_forest(co, co.row(TARGET)[0], TARGET, z)         # before masking
    dd.apply_calibration(f0, g)
    kept = np.isin(f0.idx, f.idx)
    lam = f0.lam
    cont = np.full(lam.size, np.nan); cont[kept] = f.cont
    expd = np.full(lam.size, np.nan); expd[kept] = f.expected
    ivar_m = np.where(kept, f0.ivar, 0.0)
    sm = io.smooth(f0.flux, ivar_m, 12)
    delta = np.full(lam.size, np.nan); delta[kept] = f.delta
    wt = np.zeros(lam.size); wt[kept] = f.weight
    dsm = io.smooth(np.nan_to_num(delta), wt, 12)
    z_dla, nhi = masks.dla[TARGET][0]
    print(f"example: z={z:.4f}, DLA z={z_dla:.3f} logN={nhi:.2f}, a={f.a:.3f} b={f.b:.3f}, "
          f"{kept.sum()}/{kept.size} pixels kept ({(~kept).sum()} masked)")

    fig, ax = plt.subplots(2, 1, figsize=(10.5, 7.2), sharex=True, gridspec_kw={"hspace": 0.12})
    a = ax[0]
    for lo, hi_ in _runs(~kept, lam):
        for x in ax:
            x.axvspan(lo - 0.4, hi_ + 0.4, color=ORANGE, alpha=0.18, lw=0)
    a.step(lam, np.where(f0.ivar > 0, f0.flux, np.nan), where="mid", color="#c4ccd6", lw=0.6, label="coadd flux, 0.8 $\\AA$ pixels")
    a.plot(lam, sm, color=BLUE, lw=1.1, label="smoothed (10 $\\AA$)")
    a.plot(lam, cont, color=INK, lw=1.6, label="fitted model $\\bar F C_q=(a_q+b_q x)\\,\\bar C(\\lambda_{\\rm RF})$")
    a.plot(lam, expd, color=ORANGE, lw=1.6, ls="--", label="$\\times$ small observed-frame correction (stack)")
    a.set_ylim(-2.2, 7.5)
    a.set_ylabel("flux [$10^{-17}$ erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$]")
    a.legend(frameon=False, loc="upper right", fontsize=8, ncol=2)
    a.set_title(f"TARGETID {TARGET}, z = {z:.3f}: continuum fit and $\\delta$   "
                f"($a_q$ = {f.a:.2f}, $b_q$ = {f.b:.2f}; orange bands: pixels removed by the DLA mask)",
                loc="left", color=INK, fontsize=10)
    b = ax[1]
    b.axhline(0, color=SUB, lw=0.7)
    b.plot(lam[kept], delta[kept], ".", ms=3, color="#9aa6b5", label="$\\delta$ per pixel")
    b.plot(lam, np.where(wt > 0, dsm, np.nan), color=BLUE, lw=1.3, label="weighted, 10 $\\AA$ smoothing")
    b.set_ylim(-3, 3)
    b.set_xlabel("observed wavelength [$\\AA$]"); b.set_ylabel("$\\delta = f/(\\bar F C_q) - 1$")
    b.legend(frameon=False, loc="upper right", fontsize=8, ncol=2)
    sec = a.secondary_xaxis("top", functions=(lambda x: x / (1 + z), lambda x: x * (1 + z)))
    sec.set_xlabel("rest-frame wavelength [$\\AA$]", color=SUB); sec.tick_params(colors=SUB)
    a.set_xlim(lam[0] - 5, lam[-1] + 5)
    fig.savefig(os.path.join(OUT, "fig04_continuum_fit.png")); plt.close(fig)
    return dict(z=z, z_dla=z_dla, nhi=nhi, a=f.a, b=f.b, n_kept=int(kept.sum()), n_masked=int((~kept).sum()))


def _runs(mask, x):
    """Contiguous runs of True in mask -> list of (x_first, x_last)."""
    out, i, n = [], 0, len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]:
                j += 1
            out.append((x[i], x[j])); i = j + 1
        else:
            i += 1
    return out


# ------------------------------------------------------------------ Fig 5
def fig_global(g, forests):
    vac = fitsio.FITS(os.path.join(VAC, "attrs_lya.fits.gz"))
    cont, vf, st = vac["CONT"].read(), vac["VAR_FUNC"].read(), vac["STACK_DELTAS"].read()
    cal = fitsio.read(os.path.join(VAC, "attrs_ciii.fits.gz"), ext="STACK_DELTAS")
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 6.8), gridspec_kw={"hspace": 0.42, "wspace": 0.28})
    a = ax[0, 0]
    a.plot(10 ** cont["LOGLAM_REST"], cont["MEAN_CONT"], color=BLUE, lw=1.6)
    a.set_xlabel("rest-frame wavelength [$\\AA$]"); a.set_ylabel("$\\bar C(\\lambda_{\\rm RF})$ [arb. units]")
    a.set_title("(a) mean continuum shape", loc="left", fontsize=10, color=INK)
    b = ax[0, 1]
    w = st["WEIGHT"] > 0
    b.plot(10 ** st["LOGLAM"][w], st["STACK"][w], color=BLUE, lw=1.4)
    b.set_xlabel("observed wavelength [$\\AA$]"); b.set_ylabel("stack")
    b.set_title("(b) residual observed-frame correction (stack of $f/\\bar F C_q$)", loc="left", fontsize=10, color=INK)
    c = ax[1, 0]
    lam_v = 10 ** vf["LOGLAM"]
    c.plot(lam_v, np.sqrt(vf["VAR_LSS"]), color=BLUE, lw=1.6, label="$\\sigma_{\\rm LSS}$ (real fluctuation)")
    c.plot(lam_v, vf["ETA"], color=ORANGE, lw=1.6, label="$\\eta$ (pipeline-noise rescale)")
    c.set_xlabel("observed wavelength [$\\AA$]")
    c.set_title("(c) variance functions", loc="left", fontsize=10, color=INK)
    c.legend(frameon=False, fontsize=8, loc="center right")
    d = ax[1, 1]
    nz = cal["STACK"] != 0
    d.plot(10 ** cal["LOGLAM"][nz], cal["STACK"][nz], color=BLUE, lw=1.3)
    d.axhline(1, color=SUB, lw=0.7, ls=":")
    d.set_xlim(3600, 5800)
    d.set_xlabel("observed wavelength [$\\AA$]"); d.set_ylabel("calibration factor")
    d.set_title("(d) C III-region calibration correction", loc="left", fontsize=10, color=INK)
    fig.savefig(os.path.join(OUT, "fig05_global_functions.png")); plt.close(fig)
    return dict(
        cal_min=float(cal["STACK"][nz].min()), cal_max=float(cal["STACK"][nz].max()),
        fbar_min=float(st["STACK"][w].min()), fbar_max=float(st["STACK"][w].max()),
        sig_lss_lo=float(np.sqrt(vf["VAR_LSS"][0])), sig_lss_hi=float(np.sqrt(vf["VAR_LSS"][-1])),
        eta_min=float(vf["ETA"].min()), eta_max=float(vf["ETA"].max()))


# ------------------------------------------------------------------ Fig 6
CATS = [("identical", "identical to float precision"),
        ("fit", "same pixels, continuum fit differs"),
        ("pixels", "different DLA-mask pixels")]


def categorize(r):
    if not r["same_pixels"]:
        return "pixels"
    return "identical" if r["max_rel_dc"] < 1e-5 else "fit"


def fig_validation(rec, px_mine, px_pub):
    cats = np.array([categorize(r) for r in rec])
    d = px_mine - px_pub
    fig, ax = plt.subplots(1, 3, figsize=(12.8, 3.9), gridspec_kw={"wspace": 0.4})
    a = ax[0]
    m = (np.abs(px_pub) < 3) & (np.abs(px_mine) < 3)
    hb = a.hexbin(px_pub[m], px_mine[m], gridsize=70, bins="log", cmap="Blues", mincnt=1)
    a.plot([-3, 3], [-3, 3], color=ORANGE, lw=1, label="1:1")
    a.set_xlabel("$\\delta$, DESI public file"); a.set_ylabel("$\\delta$, this reimplementation")
    a.set_title(f"(a) {len(px_pub):,} pixels, {len(rec)} quasars", loc="left", fontsize=10, color=INK)
    a.legend(frameon=False, loc="upper left"); a.grid(False)
    plt.colorbar(hb, ax=a, label="pixels", pad=0.02)

    b = ax[1]
    ad = np.abs(d); ad = np.where(ad > 0, ad, 1e-12)
    b.hist(ad, bins=np.logspace(-12, 0.3, 60), color=BLUE)
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlabel("$|\\delta_{\\rm mine}-\\delta_{\\rm public}|$"); b.set_ylabel("pixels")
    b.axvline(np.median(ad), color=ORANGE, lw=1.2)
    b.text(0.97, 0.95, f"median {np.median(ad):.0e}\n99th pct {np.percentile(ad, 99):.0e}",
           transform=b.transAxes, va="top", ha="right", fontsize=8, color=INK)
    b.set_title("(b) per-pixel difference", loc="left", fontsize=10, color=INK)

    c = ax[2]
    dc = np.array([max(r["max_rel_dc"], 1e-9) for r in rec])
    bins = np.logspace(-9, 0, 28)
    cols = {"identical": BLUE, "fit": AQUA, "pixels": ORANGE}
    c.hist([dc[cats == k] for k, _ in CATS], bins=bins, stacked=True, color=[cols[k] for k, _ in CATS],
           label=[f"{lab} ({(cats == k).sum()})" for k, lab in CATS])
    c.set_xscale("log")
    c.set_xlabel("max over pixels of $|C_{\\rm mine}/C_{\\rm DESI}-1|$"); c.set_ylabel("quasars")
    c.legend(frameon=False, fontsize=7.5, loc="upper right")
    c.set_title("(c) continuum agreement per quasar", loc="left", fontsize=10, color=INK)
    fig.savefig(os.path.join(OUT, "fig06_validation.png")); plt.close(fig)
    return dict(median_abs=float(np.median(ad)), p99=float(np.percentile(ad, 99)), n_px=int(len(px_pub)),
                frac_gt_1e6=float(np.mean(ad > 1e-6)), frac_gt_1e3=float(np.mean(ad > 1e-3)),
                frac_gt_1e2=float(np.mean(ad > 1e-2)))


# ------------------------------------------------------------------ Fig 7
def fig_noise(g, forests):
    lam, sp, dl, wt = [], [], [], []
    for f in forests:
        ok = f.weight > 0
        ll = f.loglam[ok]
        lam.append(f.lam[ok]); dl.append(f.delta[ok]); wt.append(f.weight[ok])
        sp.append(np.sqrt(g.eta(ll) / f.ivar[ok] / f.expected[ok] ** 2))
    lam, sp, dl, wt = map(np.concatenate, (lam, sp, dl, wt))
    sl = np.sqrt(g.var_lss(np.log10(lam)))
    mad = 1.4826 * np.median(np.abs(dl - np.median(dl)))
    out = dict(n=int(lam.size), med_pipe=float(np.median(sp)), med_lss=float(np.median(sl)),
               frac_noise_dominated=float(np.mean(sp > sl)), mad_sigma=float(mad),
               wmean=float(np.sum(dl * wt) / wt.sum()), frac_gt2=float(np.mean(np.abs(dl) > 2)),
               frac_gt4=float(np.mean(np.abs(dl) > 4)), sig_pipe_over_lss=float(np.median(sp / sl)))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0), gridspec_kw={"wspace": 0.28})
    a = ax[0]
    hb = a.hexbin(lam, sp, gridsize=50, bins="log", cmap="Blues", mincnt=1, yscale="log", extent=(3600, 5800, np.log10(0.05), np.log10(30)))
    grid = np.linspace(3600, 5772, 100)
    a.plot(grid, np.sqrt(g.var_lss(np.log10(grid))), color=ORANGE, lw=2, label="$\\sigma_{\\rm LSS}$: the real fluctuation")
    a.set_xlabel("observed wavelength [$\\AA$]"); a.set_ylabel("per-pixel pipeline noise $\\sigma_{\\rm pipe}$ (in $\\delta$ units)")
    a.set_title(f"(a) $\\sigma_{{\\rm pipe}}>\\sigma_{{\\rm LSS}}$ in {100*out['frac_noise_dominated']:.0f}% of pixels", loc="left", fontsize=10, color=INK)
    a.legend(frameon=False, loc="lower right", fontsize=8); a.grid(False)
    plt.colorbar(hb, ax=a, label="pixels", pad=0.02)
    b = ax[1]
    bins = np.linspace(-4, 4, 121)
    b.hist(np.clip(dl, -4, 4), bins=bins, color=BLUE, density=True)
    x = np.linspace(-4, 4, 400)
    b.plot(x, np.exp(-x ** 2 / 2 / mad ** 2) / np.sqrt(2 * np.pi) / mad, color=ORANGE, lw=1.5, label=f"Gaussian with\nrobust $\\sigma$ = {mad:.2f}")
    b.set_yscale("log"); b.set_ylim(1e-4, 1)
    b.set_xlabel("$\\delta$ (clipped at $\\pm$4)"); b.set_ylabel("probability density")
    b.set_title("(b) distribution of $\\delta$", loc="left", fontsize=10, color=INK)
    b.legend(frameon=False, fontsize=8, loc="upper left")
    fig.savefig(os.path.join(OUT, "fig07_noise.png")); plt.close(fig)
    return out


if __name__ == "__main__":
    cat, hi, g, masks, co, forests, rejected = run()
    print(f"quasars z>2.1: {len(hi)}; accepted {len(forests)}; rejected {rejected}")
    rec, pm, pp, pub = compare_with_public(forests, g)
    pub_ids = set(int(t) for t in pub[1]["TARGETID"])
    mine = set(f.targetid for f in forests)
    ours = set(int(t) for t in hi["TARGETID"])
    summary = dict(n_accepted=len(forests), rejected=rejected,
                   same_forest_set=bool((pub_ids & ours) == mine))
    by = {k: [r for r in rec if categorize(r) == k] for k, _ in CATS}
    summary["categories"] = {k: dict(
        n=len(v), max_ddelta=max([r["max_ddelta"] for r in v], default=0.0),
        median_max_ddelta=float(np.median([r["max_ddelta"] for r in v])) if v else 0.0,
        max_rel_dc=max([r["max_rel_dc"] for r in v], default=0.0),
        max_rel_dw=max([r["max_rel_dw"] for r in v], default=0.0)) for k, v in by.items()}
    summary["masks_removed"] = masks.removed
    summary["window_pixels"] = run.window_pixels
    summary["n_dla_forests"] = sum(f.targetid in masks.dla for f in forests)
    summary["n_bal_forests"] = sum(f.targetid in masks.bal for f in forests)
    summary["pixels_used"] = int(sum((f.weight > 0).sum() for f in forests))
    summary["dla_pixel_forests"] = [(r["targetid"], r["n_pub_only"], r["n_mine_only"]) for r in by["pixels"]]
    summary["example"] = fig_continuum(co, hi, g, masks, forests, pub)
    summary["global"] = fig_global(g, forests)
    summary["validation"] = fig_validation(rec, pm, pp)
    summary["noise"] = fig_noise(g, forests)
    print(json.dumps(summary, indent=1, default=float))
    json.dump(summary, open(os.path.join(OUT, "step2_summary.json"), "w"), indent=1, default=float)
