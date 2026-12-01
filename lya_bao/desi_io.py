"""Small helpers for reading DESI DR1 (iron) spectra and the Lya VACs.

Everything here is deliberately plain numpy + fitsio so each step can be read
and checked against the paper (DESI DR2 Lya BAO, arXiv:2503.14739, Sec. II) and
its DR1 predecessor (DESI2024-IV, arXiv:2404.03001).

Data location: set LYA_BAO_DATA, or put the files in lya_bao/data/.
"""
import os
import numpy as np
import fitsio

DATA = os.environ.get("LYA_BAO_DATA", os.path.join(os.path.dirname(__file__), "data"))

# DESI spectrographs: three cameras on a shared 0.8 A grid that starts at 3600 A.
GRID0, DW, NGRID = 3600.0, 0.8, 7781          # 3600 ... 9824 A
WAVE = GRID0 + DW * np.arange(NGRID)

# Rest-frame wavelengths [A]
LINES = {"Ly$\\beta$": 1025.72, "Ly$\\alpha$": 1215.67, "C IV": 1549.06,
         "C III]": 1908.73}
# Forest regions used in the paper (rest frame): A = Lya, B = Lya+Lyb overlap region
REGION_A = (1040.0, 1205.0)
REGION_B = (920.0, 1020.0)
OBS_FOREST = (3600.0, 5772.0)                  # observed-frame window for the forest


class Spectra:
    """Spectra of all targets in one HEALPix file, with the 3 cameras stitched.

    flux, ivar : (ntarget_or_exposure, NGRID) on the common WAVE grid.
    Pixels with any bad-pixel mask bit set get ivar = 0.  In overlap regions
    between cameras the flux is the inverse-variance weighted mean.
    """

    def __init__(self, fn):
        with fitsio.FITS(fn) as f:
            self.fibermap = f["FIBERMAP"].read()
            self.exp_fibermap = f["EXP_FIBERMAP"].read() if "EXP_FIBERMAP" in f else None
            n = len(self.fibermap)
            num = np.zeros((n, NGRID))
            den = np.zeros((n, NGRID))
            self.arm_ivar = {}
            for arm in "BRZ":
                w = f[f"{arm}_WAVELENGTH"].read()
                fl = f[f"{arm}_FLUX"].read().astype(float)
                iv = f[f"{arm}_IVAR"].read().astype(float)
                mk = f[f"{arm}_MASK"].read()
                iv = np.where(mk == 0, iv, 0.0)
                k0 = int(round((w[0] - GRID0) / DW))
                assert abs(GRID0 + DW * k0 - w[0]) < 1e-3, "camera grid not aligned"
                sl = slice(k0, k0 + len(w))
                num[:, sl] += fl * iv
                den[:, sl] += iv
                self.arm_ivar[arm] = (sl, iv)
        self.ivar = den
        self.flux = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
        self.targetid = self.fibermap["TARGETID"]

    def row(self, targetid):
        """Row indices for a TARGETID (several rows = several exposures)."""
        return np.where(self.targetid == targetid)[0]


def smooth(flux, ivar, npix):
    """Inverse-variance weighted boxcar over npix pixels (for display only)."""
    k = np.ones(npix)
    num = np.convolve(flux * ivar, k, mode="same")
    den = np.convolve(ivar, k, mode="same")
    return np.divide(num, den, out=np.full_like(num, np.nan), where=den > 0)


def forest_window(z, region=REGION_A):
    """Observed-frame wavelength window of a rest-frame region, clipped to the
    spectrograph/analysis limits used in the paper (3600-5772 A)."""
    lo = max(region[0] * (1 + z), OBS_FOREST[0])
    hi = min(region[1] * (1 + z), OBS_FOREST[1])
    return lo, hi


def forest_snr(flux, ivar, z, region=REGION_A, min_pix=50):
    """Mean per-pixel S/N (flux*sqrt(ivar)) in the forest; nan if too short."""
    lo, hi = forest_window(z, region)
    m = (WAVE > lo) & (WAVE < hi) & (ivar > 0)
    if m.sum() < min_pix:
        return np.nan
    return float(np.mean(flux[m] * np.sqrt(ivar[m])))


def load_qso_catalog(pixel=None):
    """DR1 'zlya' quasar catalog (redshifts tuned for the Lya analysis)."""
    cat = fitsio.read(os.path.join(DATA, "zlya_qso_cat.fits"))
    return cat if pixel is None else cat[cat["HPXPIXEL"] == pixel]
