"""Make the figures: sky track and RMS maps (both normalisation conventions)."""
import argparse, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
import sr_core as S
from run_systematic_ranging import prepare

LEVELS = [0.5, 1, 2, 3, 5, 10]
XLIM = (1e-3, 0.5); YLIM = (-0.015, 0.027)

def sky_track(path="sky_track.png"):
    obs = S.read_obs()
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    P7 = prepare(obs, 7); P4 = prepare(obs, 4)
    t_min = (P7["tk"] - P7["tk"][0]) * 1440
    cols = {4: "#d95f02", 7: "#1b6ca8"}
    for P, n, ls in [(P4, 4, "-"), (P7, 7, "--")]:
        t0, A = P["t0"], P["A_obs"]
        tg = np.linspace(-5, 105, 50) / 1440 + P7["tk"][0]
        dec_ref = P["d"][0]
        a_fit = (A[0] + A[2] * (tg - t0)); d_fit = (A[1] + A[3] * (tg - t0))
        tm = (tg - P7["tk"][0]) * 1440
        axs[0, 0].plot(tm, np.degrees(a_fit), ls, c=cols[n], lw=1.3, label=f"linear fit, first {n} obs")
        axs[0, 1].plot(tm, np.degrees(d_fit), ls, c=cols[n], lw=1.3)
        # residuals of ALL 7 obs from this straight line (extrapolated for n=4)
        dx = ((P7["a"] - (A[0] + A[2] * (P7["tk"] - t0)) + np.pi) % (2 * np.pi) - np.pi) * np.cos(dec_ref) / S.ARCSEC
        dy = (P7["d"] - (A[1] + A[3] * (P7["tk"] - t0))) / S.ARCSEC
        off = -0.6 if n == 4 else 0.6
        for ax, r in [(axs[1, 0], dx), (axs[1, 1], dy)]:
            fit_idx = np.arange(7) < n
            ax.errorbar(t_min[fit_idx] + off, r[fit_idx], yerr=0.5, fmt="o", c=cols[n], ms=5, capsize=2, label=f"first-{n} fit: used")
            if n < 7:
                ax.errorbar(t_min[~fit_idx] + off, r[~fit_idx], yerr=0.5, fmt="o", mfc="none", c=cols[n], ms=5, capsize=2,
                            label=f"first-{n} fit: extrapolated")
    for ax, key, lab in [(axs[0, 0], "a", r"$\alpha$ [deg]"), (axs[0, 1], "d", r"$\delta$ [deg]")]:
        ax.plot(t_min, np.degrees(P7[key]), "k.", ms=9, label="MPC observations (G96)", zorder=5); ax.set_ylabel(lab)
    axs[0, 0].set_title("Observed sky position vs time"); axs[0, 1].set_title("")
    axs[1, 0].set_ylabel(r"$\alpha$ residual $\times\cos\delta$ [arcsec]"); axs[1, 1].set_ylabel(r"$\delta$ residual [arcsec]")
    axs[1, 0].set_title("Residuals from the straight line (magnified; bars = 0.5\" weights)", loc="left", fontsize=10)
    for ax in axs[1]:
        ax.axhline(0, c="0.5", lw=0.8); ax.set_xlabel("minutes since first observation")
    for ax in axs.ravel():
        ax.axvline(t_min[3] + 0.0, c="0.8", lw=0.6, zorder=0); ax.grid(alpha=0.25)
    axs[0, 0].legend(fontsize=8, loc="upper right"); axs[1, 0].legend(fontsize=7, loc="best"); axs[1, 1].legend(fontsize=7, loc="best")
    fig.suptitle("2008 TC3 discovery astrometry: nearly linear sky motion, small curvature", y=0.995)
    fig.tight_layout(); fig.savefig(path, dpi=170); plt.close(fig)

def rms_map(ax, d, conv, fill=True, sym_curve=True):
    rho, rhod = d["rho"], d["rhod"]; m = float(d["m"])
    rms = np.sqrt(d["Q"] / (m if conv == "sqrtQm" else 1.0))
    bad = ~d["converged"]
    R = np.ma.array(rms, mask=bad)
    X, Y = np.meshgrid(rho, rhod, indexing="ij")
    if fill:
        lv = [0, 0.5, 1, 2, 3, 5, 10, 20, 50, 200, 1e4]
        cs = ax.contourf(X, Y, R, levels=lv, cmap="viridis_r", norm=colors.BoundaryNorm(lv, 256), extend="neither")
    cl = ax.contour(X, Y, R, levels=LEVELS, colors="k", linewidths=0.9)
    ax.clabel(cl, fmt="%g", fontsize=7)
    ax.contour(X, Y, d["E"], levels=[0], colors="k", linestyles="--", linewidths=1.3)
    ax.contour(X, Y, d["dmin"], levels=[float(d["R_EARTH_AU"])], colors="r", linestyles="-.", linewidths=1.3)
    if sym_curve:   # time-symmetric closest approach (+/-4 d): vertical curve like the paper's
        ax.contour(X, Y, d["dmin_sym"], levels=[float(d["R_EARTH_AU"])], colors="tab:blue", linestyles="dotted", linewidths=1.1)
    if bad.any():
        ax.contourf(X, Y, bad.astype(float), levels=[0.5, 1.5], colors="none", hatches=["xxx"])
    ax.set_xscale("log"); ax.set_xlim(*XLIM); ax.set_ylim(*YLIM)
    ax.set_xlabel(r"Topocentric range $\rho$ [au]"); ax.set_ylabel(r"Range rate $\dot\rho$ [au/d]")
    return cs if fill else None

def maps(sig="default", conv="sqrtQ"):
    lab = {"sqrtQ": r"$\sqrt{Q}$", "sqrtQm": r"$\sqrt{Q/m}$"}[conv]
    figs = {}
    for n, name, desc in [(4, "first_tracklet", "first tracklet: 4 obs, 43 min"), (7, "two_tracklets", "first two tracklets: 7 obs, 99 min")]:
        d = np.load(f"sr_n{n}_sig{sig}.npz")
        fig, ax = plt.subplots(figsize=(6.2, 5))
        cs = rms_map(ax, d, conv)
        ax.set_title(f"2008 TC3 normalized RMS {lab}, {desc}, sigma={'0.5' if sig=='default' else sig}\"", fontsize=9)
        from matplotlib.lines import Line2D
        ax.legend(handles=[Line2D([], [], c="k", ls="--", label="parabolic (E=0)"),
                           Line2D([], [], c="r", ls="-.", label="grazing impact, fwd 2 d"),
                           Line2D([], [], c="tab:blue", ls=":", label="closest approach, +/-4 d")], loc="upper right", fontsize=7, framealpha=0.85)
        fig.colorbar(cs, ax=ax, label=f"normalized RMS {lab}", ticks=[0.5, 1, 2, 3, 5, 10, 20, 50, 200])
        suffix = ("" if conv == "sqrtQm" else "_sqrtQ") if sig == "default" else f"_sigma{sig}" + ("" if conv == "sqrtQm" else "_sqrtQ")
        fig.tight_layout(); fig.savefig(f"rms_{name}{suffix}.png", dpi=170); plt.close(fig)
    # side-by-side like paper Fig. 2
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, n in zip(axs, (4, 7)):
        d = np.load(f"sr_n{n}_sig{sig}.npz"); rms_map(ax, d, conv, fill=False)
        ax.set_title(f"Normalized astrometric RMS {lab}  ({n} obs)", fontsize=10)
    suffix = "" if conv == "sqrtQm" else "_sqrtQ"
    fig.tight_layout(); fig.savefig(f"fig2_paper_style_sig{sig}{suffix}.png", dpi=170); plt.close(fig)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--sig", default="default"); ap.add_argument("--what", default="all")
    a = ap.parse_args()
    if a.what in ("all", "sky"): sky_track()
    if a.what in ("all", "maps"):
        for conv in ("sqrtQ", "sqrtQm"): maps(a.sig, conv)
