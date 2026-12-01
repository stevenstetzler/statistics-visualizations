"""Write Vega configs for the DESI DR1 Lya BAO baseline, pointing at the public DR1 files.

The model setup is the one of DESI2024-IV (examples/deprecated/DESI_DR1_data in the Vega repo):
Kaiser model with bias_vs_z_std evolution, Arinyo-i-Prats small-scale correction, HCD (Rogers 2018),
metals SiII(1190, 1193, 1260), SiIII(1207), CIV(eff) with metal matrices computed by Vega, QSO
velocity dispersion and transverse proximity effect, DESI instrumental systematics, fit range
10 < r < 180 Mpc/h, smoothed global covariance, anisotropic BAO fit (ap, at).
Only the file paths and a few renamed control keys differ from the original.

Usage:  LYA_BAO_DATA=/path/to/data python make_configs.py [out_dir]
"""
import os
import sys

VEGA_SRC = os.environ.get("VEGA_SRC")      # path of the vega clone (only needed to copy the originals)
DATA = os.environ["LYA_BAO_DATA"]
VAC = os.path.join(DATA, "vac")
OUT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(__file__))
RES = os.path.join(OUT, "results")
os.makedirs(RES, exist_ok=True)

CORRS = {"lyaxlya": ("cf_lya_x_lya_exp.fits", "attrs_lya.fits.gz", "attrs_lya.fits.gz"),
         "lyaxlyb": ("cf_lya_x_lyb_exp.fits", "attrs_lya.fits.gz", "attrs_lyb.fits.gz"),
         "lyaxqso": ("cf_qso_x_lya_exp.fits", "attrs_lya.fits.gz", "../zlya_qso_cat.fits"),
         "lybxqso": ("cf_qso_x_lyb_exp.fits", "attrs_lyb.fits.gz", "../zlya_qso_cat.fits")}


DMAT = {"lyaxlya": "dmat_lya_x_lya.fits", "lyaxlyb": "dmat_lya_x_lyb.fits",
        "lyaxqso": "dmat_qso_x_lya.fits", "lybxqso": "dmat_qso_x_lyb.fits"}


def original(name):
    d = os.path.join(VEGA_SRC, "examples", "deprecated", "DESI_DR1_data")
    return open(os.path.join(d, f"{name}-baseline_combined.ini" if name != "main" else "main-baseline_combined.ini")).read()


def rewrite_corr(name):
    cf, w1, w2 = CORRS[name]
    out = []
    for line in original(name).splitlines():
        key = line.split("=")[0].strip()
        if key == "filename" and not line.startswith("filename = None"):
            line = f"filename = {os.path.join(VAC, cf)}"
        elif key == "distortion-file":
            # NB: the DM column inside the exported cf_*_exp.fits files is just the identity matrix;
            # the real distortion matrices are the separate dmat_*.fits files of the release.
            line = f"distortion-file = {os.path.join(VAC, DMAT[name])}"
        elif key == "weights-tracer1":
            line = f"weights-tracer1 = {os.path.join(VAC, w1)}"
        elif key == "weights-tracer2":
            line = f"weights-tracer2 = {os.path.normpath(os.path.join(VAC, w2))}"
        out.append(line)
    open(os.path.join(OUT, f"{name}.ini"), "w").write("\n".join(out) + "\n")


def rewrite_main(tag, scan=None):
    out, section = [], None
    for line in original("main").splitlines():
        s = line.strip()
        if s.startswith("["):
            section = s
        key = s.split("=")[0].strip()
        if section == "[data sets]" and key == "ini files":
            line = "ini files = " + " ".join(os.path.join(OUT, f"{n}.ini") for n in CORRS)
        elif section == "[data sets]" and key == "global-cov-file":
            line = f"global-cov-file = {os.path.join(VAC, 'full-covariance-smoothed.fits')}"
        elif section == "[output]" and key == "filename":
            line = f"filename = {os.path.join(RES, tag + '.fits')}\noverwrite = True"
        elif section == "[control]" or section.startswith("[Polychord") if section else False:
            continue                                    # drop the sampler settings: we run the minimizer
        out.append(line)
    out.append("\n[control]\nrun_sampler = False\n")
    if scan:
        out.append("\n[chi2 scan]\n" + "\n".join(f"{k} = {v}" for k, v in scan.items()) + "\n")
    open(os.path.join(OUT, f"main_{tag}.ini"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    for n in CORRS:
        rewrite_corr(n)
    rewrite_main("baseline")
    # 1D profile likelihoods: one BAO parameter is fixed on a grid, everything else is re-minimised
    rewrite_main("scan_ap", {"ap": "0.93 1.05 13"})
    rewrite_main("scan_at", {"at": "0.94 1.09 16"})
    print("wrote configs in", OUT)
