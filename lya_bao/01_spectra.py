"""Step 1: from DESI spectra to a feel for the data.

Reproduces the *ideas* of paper Fig. 1 (sample / number of observations) and
Fig. 2 (a quasar spectrum with the Lya forest regions), then shows what
coadding does.  Uses DR1 (iron) healpix 10351 as a worked example.

Run:  LYA_BAO_DATA=/path/to/data python 01_spectra.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import desi_io as io

PIX = 10351
TARGET = 39632930871445796          # z=3.38, 4 exposures, forest S/N ~3.7 / pixel
OUT = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(OUT, exist_ok=True)

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, SUB = "#191919", "#666666"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": SUB, "axes.labelcolor": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6",
    "grid.linewidth": 0.6, "axes.axisbelow": True, "figure.dpi": 150,
    "savefig.dpi": 150, "savefig.bbox": "tight",
})


def hp_dir(pix):
    return os.path.join(io.DATA, f"hp{pix}")


# ----------------------------------------------------------------- Fig 1
def fig_sample():
    import healpy as hp
    cat = io.load_qso_catalog()
    z = cat["Z"]
    n_cross, n_auto = (z > 1.77).sum(), (z > 2.1).sum()
    print(f"DR1 zlya catalog: {len(cat):,} quasars; z>1.77: {n_cross:,}; z>2.1: {n_auto:,}")

    fig, ax = plt.subplots(1, 2, figsize=(12, 3.9), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.38})
    a = ax[0]
    ra, dec = cat["TARGET_RA"], cat["TARGET_DEC"]
    h = a.hist2d(ra, dec, bins=[180, 90],
                 cmap="Blues", cmin=1, norm=matplotlib.colors.LogNorm())
    th, ph = hp.pix2ang(64, PIX, nest=True)
    pra, pdec = np.degrees(ph), 90 - np.degrees(th)
    a.plot(pra, pdec, "o", ms=9, mfc="none", mec=ORANGE, mew=1.8)
    a.annotate(f"healpix {PIX}\n(our worked example)", (pra, pdec), (pra - 55, pdec + 38),
               color=INK, arrowprops=dict(arrowstyle="-", color=SUB), fontsize=9)
    a.set_xlim(360, 0); a.set_ylim(-25, 85); a.set_xlabel("R.A. [deg]"); a.set_ylabel("Dec. [deg]")
    a.set_title(f"DR1 quasars (Lya catalog): {len(cat):,}", loc="left", color=INK)
    a.grid(False)
    plt.colorbar(h[3], ax=a, label="quasars per bin", pad=0.02)

    b = ax[1]
    bins = np.arange(0.0, 4.9, 0.1)
    b.hist(z, bins=bins, color="#b9c4d0", label="$z<1.77$: unused")
    b.hist(z[z > 1.77], bins=bins, color=ORANGE, label=f"$z>1.77$ ({n_cross/1e3:.0f}k): QSO$\\times$Ly$\\alpha$")
    b.hist(z[z > 2.1], bins=bins, color=BLUE, label=f"$z>2.1$ ({n_auto/1e3:.0f}k): Ly$\\alpha\\times$Ly$\\alpha$")
    b.set_xlabel("quasar redshift"); b.set_ylabel("quasars per $\\Delta z=0.1$")
    b.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    fig.savefig(os.path.join(OUT, "fig01_sample.png")); plt.close(fig)


# ----------------------------------------------------------------- Fig 2
def fig_one_quasar(coadd, spec, cat):
    z = float(cat["Z"][cat["TARGETID"] == TARGET][0])
    rc = coadd.row(TARGET); re_ = spec.row(TARGET)
    assert len(rc) == 1
    cflux, civar = coadd.flux[rc[0]], coadd.ivar[rc[0]]
    nexp = len(re_)
    print(f"target {TARGET}: z={z:.4f}, {nexp} exposures")

    fm = spec.fibermap[re_]
    fig = plt.figure(figsize=(11, 8.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.15], hspace=0.5)
    top, bot = fig.add_subplot(gs[0]), fig.add_subplot(gs[1], sharex=None)

    # ---- individual exposures, offset vertically
    off = 0.0
    for i, r in enumerate(re_):
        f, iv = spec.flux[r], spec.ivar[r]
        s = io.smooth(f, iv, 25)                       # 20 A boxcar for display
        snr = io.forest_snr(f, iv, z)
        top.plot(io.WAVE, s + off, color=SUB, lw=0.9)
        top.text(9800, off + 4.6, f"exposure {fm['EXPID'][i]}  (night {fm['NIGHT'][i]}, tile {fm['TILEID'][i]})"
                 f"   forest S/N/pix = {snr:.1f}", ha="right", fontsize=8, color=INK)
        off += 9.0
    s = io.smooth(cflux, civar, 25)
    top.plot(io.WAVE, s + off, color=BLUE, lw=1.3)
    csnr = io.forest_snr(cflux, civar, z)
    top.text(9800, off + 4.6, f"COADD of the {nexp} exposures   forest S/N/pix = {csnr:.1f}",
             ha="right", fontsize=8, color=BLUE, weight="bold")
    top.set_xlim(3600, 9830); top.set_ylim(-3, off + 9)
    top.set_ylabel("flux [$10^{-17}$ erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$]\n(offset; 20 $\\AA$ smoothing)")
    top.set_xlabel("observed wavelength [$\\AA$]")
    top.set_title(f"TARGETID {TARGET},  z = {z:.3f}:  individual exposures vs. coadd", loc="left", color=INK)

    # ---- coadd, raw pixels + smoothed, with forest regions & lines (cf. paper Fig. 2)
    bot.step(io.WAVE, cflux, where="mid", color="#c4ccd6", lw=0.5, label="coadd, 0.8 $\\AA$ pixels")
    bot.plot(io.WAVE, io.smooth(cflux, civar, 12), color=BLUE, lw=1.0, label="coadd, 10 $\\AA$ smoothing")
    for reg, col, name in ((io.REGION_A, BLUE, "A"), (io.REGION_B, ORANGE, "B")):
        lo, hi = io.forest_window(z, reg)
        if hi > lo:
            bot.axvspan(lo, hi, color=col, alpha=0.13, lw=0)
            bot.text((lo + hi) / 2, 7.4, f"region {name}", ha="center", color=col, fontsize=9, weight="bold")
    for name, lam in io.LINES.items():
        x = lam * (1 + z)
        if x < 9800:
            bot.axvline(x, color=SUB, lw=0.7, ls="--")
            bot.text(x + 25, 7.0, name, color=INK, fontsize=9, rotation=90, va="top")
    bot.axvline(5772, color=SUB, lw=0.7, ls=":"); bot.text(5790, -3.2, "forest analysis limit\n5772 $\\AA$", fontsize=7, color=SUB)
    bot.set_xlim(3600, 9830); bot.set_ylim(-3.6, 8.2)
    bot.set_xlabel("observed wavelength [$\\AA$]"); bot.set_ylabel("flux [$10^{-17}$ erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$]")
    bot.legend(frameon=False, loc="upper right", fontsize=8, bbox_to_anchor=(1.0, 0.80))
    sec = bot.secondary_xaxis("top", functions=(lambda x: x / (1 + z), lambda x: x * (1 + z)))
    sec.set_xlabel("rest-frame wavelength [$\\AA$]", color=SUB); sec.tick_params(colors=SUB)
    fig.savefig(os.path.join(OUT, "fig02_one_quasar.png")); plt.close(fig)


# ----------------------------------------------------------------- Fig 3
def fig_coadd_checks(coadd, spec, cat):
    """(a) coadd ivar == sum of exposure ivars;  (b) forest S/N per quasar vs #exposures."""
    pos = {t: i for i, t in enumerate(coadd.targetid)}
    xs, ys, snrs, nexps, nq = [], [], [], [], 0
    for t, z in zip(cat["TARGETID"], cat["Z"]):
        rc = pos[t]; re_ = spec.row(t)
        if len(re_) > 1:
            lo, hi = io.forest_window(z)
            m = (io.WAVE > lo) & (io.WAVE < hi)
            sumiv = sum(spec.arm_ivar["B"][1][r] for r in re_)       # camera B only
            civ = coadd.arm_ivar["B"][1][rc]
            keep = m[spec.arm_ivar["B"][0]] & (civ > 0) & (sumiv > 0)
            if keep.sum() > 50:
                xs.append(sumiv[keep]); ys.append(civ[keep]); nq += 1
        if z > 2.1:
            snrs.append(io.forest_snr(coadd.flux[rc], coadd.ivar[rc], z))
            nexps.append(int(coadd.fibermap["COADD_NUMEXP"][rc]))
    x, y = np.concatenate(xs), np.concatenate(ys)
    snrs, nexps = np.array(snrs), np.array(nexps)
    r = y / x
    print(f"coadd_ivar / sum(exposure ivar) over {len(x):,} forest pixels of {nq} quasars: "
          f"median {np.median(r):.6f}, max |r-1| {np.max(np.abs(r-1)):.2e}")
    print(f"z>2.1 quasars in pixel: {len(snrs)}, forest S/N/pix median {np.nanmedian(snrs):.2f}")

    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0), gridspec_kw={"wspace": 0.3})
    a = ax[0]
    hb = a.hexbin(x, y, gridsize=60, bins="log", xscale="log", yscale="log", cmap="Blues", mincnt=1)
    lim = [x.min(), x.max()]
    a.plot(lim, lim, color=ORANGE, lw=1.2, label="1:1")
    a.set_xlabel("$\\Sigma_i$ ivar of the individual exposures"); a.set_ylabel("ivar of the coadd")
    a.set_title(f"(a) a coadd adds inverse variances\n({len(x):,} forest pixels, {nq} quasars)", loc="left", color=INK, fontsize=10)
    a.legend(frameon=False, loc="upper left"); a.grid(False)
    plt.colorbar(hb, ax=a, label="pixels", pad=0.02)

    b = ax[1]
    rng = np.random.default_rng(1)
    for n in (1, 2, 3, 4):
        s = nexps == n
        b.plot(n + rng.uniform(-0.18, 0.18, s.sum()), snrs[s], "o", ms=5, color=BLUE, alpha=0.7, mec="white", mew=0.5)
        if s.sum():
            b.hlines(np.nanmedian(snrs[s]), n - 0.3, n + 0.3, color=ORANGE, lw=2)
    b.axhline(0, color=SUB, lw=0.6)
    b.set_xticks([1, 2, 3, 4]); b.set_xlabel("number of exposures coadded")
    b.set_ylabel("mean forest S/N per 0.8 $\\AA$ pixel")
    b.set_title("(b) each forest pixel has S/N of only ~1-2\n(84 quasars with $z>2.1$ in this healpix)", loc="left", color=INK, fontsize=10)
    b.text(0.97, 0.95, "orange bars: medians", transform=b.transAxes, ha="right", va="top", fontsize=8, color=ORANGE)
    fig.savefig(os.path.join(OUT, "fig03_coadd_checks.png")); plt.close(fig)


if __name__ == "__main__":
    d = hp_dir(PIX)
    cat = io.load_qso_catalog(PIX)
    fig_sample()
    coadd = io.Spectra(os.path.join(d, f"coadd-main-dark-{PIX}.fits"))
    spec = io.Spectra(os.path.join(d, f"spectra-main-dark-{PIX}.fits"))
    fig_one_quasar(coadd, spec, cat)
    fig_coadd_checks(coadd, spec, cat)
    print("figures in", OUT)
