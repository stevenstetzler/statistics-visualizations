"""Spectra -> flux-transmission field delta, for the DESI DR1 Lya baseline.

A compact, readable re-implementation of what picca v9.0.0 `picca_delta_extraction.py`
does with the DR1 configuration (data/vac/picca_delta.ini).  Order of operations:

  1. build the forest of each quasar on the 0.8 A grid      (build_forest)
  2. calibration correction from the C III region           (apply_calibration)
  3. mask sky/ISM lines, DLAs, BAL troughs                  (Masks)
  4. drop forests with < 150 good pixels
  5. fit each quasar's continuum  C_q = (a_q + b_q x) * Cbar(lambda_rf)   (fit_continuum)
  6. delta = f / (C_q * Fbar) - 1 and its weight            (extract_delta)

What cannot be done from a single healpix are the *global* functions: the mean
continuum Cbar, the mean transmission Fbar, and the variance functions
eta(lambda), var_lss(lambda).  They are fitted iteratively over all ~450k DR1
quasars, so we read DESI's published result (Log/delta_attributes.fits.gz).
"""
import os
import numpy as np
import fitsio
from scipy.interpolate import interp1d
from scipy.special import voigt_profile
from scipy.constants import speed_of_light
import iminuit

import desi_io as io

# ---- configuration of the DR1 baseline (picca_delta.ini) -------------------------
LAMBDA_MIN, LAMBDA_MAX, DLAMBDA = 3600.0, 5772.0, 0.8     # observed frame [A]
RF_MIN, RF_MAX = 1040.0, 1205.0                           # rest frame [A]
MIN_PIX = 150                                             # minimum good pixels
VAR_LSS_MOD = 7.5                                         # 'var lss mod'
DLA_MASK_LIMIT = 0.8                                      # picca default
FUDGE = 0.0                                               # 'fudge value' (fixed)

# grids exactly as picca builds them (np.arange with a half-pixel overshoot)
GRID = np.arange(LAMBDA_MIN, LAMBDA_MAX + DLAMBDA / 2, DLAMBDA)         # 2716 pixels
RF_GRID = np.arange(RF_MIN, RF_MAX + DLAMBDA / 2, DLAMBDA)              # 207 bins
LOG_RF_MIN, LOG_RF_MAX = np.log10(RF_GRID[0]), np.log10(RF_GRID[-1])    # 1040, 1204.8

C_KMS = speed_of_light / 1e3


class Forest:
    """One quasar's Lya forest: arrays are aligned and carry the grid index of each pixel."""
    def __init__(self, targetid, z, idx, flux, ivar):
        self.targetid, self.z = int(targetid), float(z)
        self.idx = idx                     # index into GRID (so we can put results back)
        self.flux, self.ivar = flux, ivar
        self.cont = self.delta = self.weight = None
        self.a = self.b = self.chi2 = np.nan
        self.reason = None                 # why the forest was rejected, if it was

    @property
    def lam(self):
        return GRID[self.idx]

    @property
    def loglam(self):
        return np.log10(self.lam)

    def keep(self, w):                     # remove pixels (picca 'keep pixels = False')
        self.idx, self.flux, self.ivar = self.idx[w], self.flux[w], self.ivar[w]


# ---- 1. build the forest -----------------------------------------------------------
def build_forest(spec, row, targetid, z):
    """Select the forest pixels of one coadded spectrum (rows of io.Spectra).

    Pixel window: observed 3600-5772 A and rest-frame 1040-1204.8 A.  The stitched
    spectrum already lives on the same 0.8 A grid, so no rebinning is needed.
    """
    lam = io.WAVE
    sel = ((lam >= GRID[0] - DLAMBDA / 2) & (lam < GRID[-1] + DLAMBDA / 2) &
           (lam / (1 + z) >= RF_GRID[0]) & (lam / (1 + z) < RF_GRID[-1]))
    k = np.where(sel)[0]
    if (spec.ivar[row, k] > 0).sum() == 0:
        return None
    idx = np.rint((lam[k] - GRID[0]) / DLAMBDA).astype(int)   # position on the 2716-pixel grid
    return Forest(targetid, z, idx, spec.flux[row, k].copy(), spec.ivar[row, k].copy())


# ---- global functions published by DESI --------------------------------------------
class GlobalFunctions:
    """Mean continuum, mean transmission, variance functions, calibration (read from the VAC)."""
    def __init__(self, vac_dir):
        a = fitsio.FITS(os.path.join(vac_dir, "attrs_lya.fits.gz"))
        cont = a["CONT"].read()
        # linear interpolation in log10(rest-frame wavelength), extrapolating like picca
        self.mean_cont = interp1d(cont["LOGLAM_REST"], cont["MEAN_CONT"], fill_value="extrapolate")
        vf = a["VAR_FUNC"].read()
        w = vf["NUM_PIXELS"] > 0
        mk = lambda col: interp1d(vf["LOGLAM"][w], vf[col][w], kind="cubic", fill_value="extrapolate")
        self.eta, self.var_lss = mk("ETA"), mk("VAR_LSS")
        st = a["STACK_DELTAS"].read()
        self.stack = interp1d(st["LOGLAM"], st["STACK"], kind="nearest", fill_value="extrapolate")
        c = fitsio.FITS(os.path.join(vac_dir, "attrs_ciii.fits.gz"))["STACK_DELTAS"].read()
        nz = c["STACK"] != 0
        self.calib = interp1d(c["LOGLAM"][nz], c["STACK"][nz], kind="nearest", fill_value="extrapolate")
        self.fit_metadata = a["FIT_METADATA"].read()      # DESI's own (a_q, b_q), to compare with


# ---- 2. calibration correction -------------------------------------------------------
def apply_calibration(f, g):
    """Divide the flux by the mean C III-region transmission (a small, wavelength-dependent
    spectrophotometric correction, peaking at ~5% near 3650 A) and propagate to ivar."""
    corr = g.calib(f.loglam)
    f.flux = f.flux / corr
    f.ivar = f.ivar * corr ** 2


# ---- 3. masks ---------------------------------------------------------------------------
LINE_MASK_FILE = "continuum_fitting_mask.txt"

# BAL absorption features searched in the forest: rest-frame wavelengths [A] (picca bal_mask.py)
BAL_LINES = np.array([1549, 1403, 1394, 1240.81, 1216.1, 1175, 1128, 1117, 1074, 1062,
                      1031, 1037, 1039, 1025.7, 972.5, 977.0, 989.9, 949.7])


def dla_tau(lam, z_abs, log_nhi, lam_t, f_osc, gamma):
    """Optical depth of a Voigt line (Garnett+2017 eqs. 34-36 as in picca)."""
    e, eps0, mp, me, kB = 1.6021e-19, 8.8541e-12, 1.6726e-27, 9.109e-31, 1.3806e-23
    b = np.sqrt(kB * 5e4 / mp)                                  # thermal broadening, T = 5e4 K
    v = speed_of_light * (lam / (1 + z_abs) / lam_t - 1)
    lor = 1e-10 / (4 * np.pi) * gamma * lam_t
    nhi = 10 ** log_nhi * 1e4                                   # cm^-2 -> m^-2
    pref = e ** 2 * 1e-10 / me / speed_of_light / 4 / eps0
    return pref * nhi * f_osc * lam_t * voigt_profile(v, b, lor)


def dla_transmission(lam, z_abs, log_nhi):
    return np.exp(-dla_tau(lam, z_abs, log_nhi, 1215.67, 0.41641, 6.2648e8)
                  - dla_tau(lam, z_abs, log_nhi, 1025.72, 0.079142, 1.6725e8))


class Masks:
    def __init__(self, vac_dir, qso_cat, dla_cat):
        m = np.loadtxt(os.path.join(vac_dir, LINE_MASK_FILE), dtype=str, comments="#")
        self.obs_lines = [(float(r[1]), float(r[2])) for r in m if r[3] == "OBS"]
        self.removed = {"lines": 0, "dla": 0, "bal": 0}      # pixels removed, by mask type
        self.dla = {}                      # targetid -> [(z_dla, log_nhi), ...]
        for t, z, n in zip(dla_cat["TARGETID"], dla_cat["Z_DLA"], dla_cat["NHI"]):
            self.dla.setdefault(int(t), []).append((float(z), float(n)))
        self.bal = {}                      # targetid -> (vmin[km/s], vmax[km/s]) of C IV troughs ('ai')
        for t, vmin, vmax in zip(qso_cat["TARGETID"], qso_cat["VMIN_CIV_450"], qso_cat["VMAX_CIV_450"]):
            vmin, vmax = np.atleast_1d(vmin), np.atleast_1d(vmax)
            ok = (vmin > 0) & (vmax > 0)
            if ok.any():
                self.bal[int(t)] = (vmin[ok], vmax[ok])

    def apply(self, f):
        w = np.ones(f.idx.size, bool)
        ll = f.loglam
        for lo, hi in self.obs_lines:                           # sky / ISM lines, observed frame
            i1, i2 = np.searchsorted(ll, [np.log10(lo), np.log10(hi)])
            w[i1:i2] = False
        self.removed["lines"] += int((~w).sum())
        f.keep(w)
        w = np.ones(f.idx.size, bool)
        for z_abs, nhi in self.dla.get(f.targetid, []):         # DLA cores and damping wings
            w &= dla_transmission(f.lam, z_abs, nhi) > DLA_MASK_LIMIT
        self.removed["dla"] += int((~w).sum())
        f.keep(w)
        if f.targetid in self.bal:                              # BAL troughs, at the velocities of the C IV trough
            vmin, vmax = self.bal[f.targetid]
            lo = np.log10(np.outer(BAL_LINES, 1 - vmax / C_KMS).ravel())
            hi = np.log10(np.outer(BAL_LINES, 1 - vmin / C_KMS).ravel())
            w = np.ones(f.idx.size, bool)
            rf = f.loglam - np.log10(1 + f.z)
            for i1, i2 in np.sort(np.searchsorted(rf, [lo, hi]).T, axis=1):
                w[i1:i2] = False
            self.removed["bal"] += int((~w).sum())
            f.keep(w)


# ---- 5. continuum fit --------------------------------------------------------------------
def _weights(f, cont, g):
    """Fit weights  w = 1/C^2 / (eta*var_pipe + var_lss + fudge/var_pipe),  var_pipe = 1/(ivar C^2)."""
    ll = f.loglam
    w = np.zeros(f.idx.size)
    ok = f.ivar > 0
    var_pipe = 1.0 / f.ivar[ok] / cont[ok] ** 2
    var = g.eta(ll[ok]) * var_pipe + g.var_lss(ll[ok]) + FUDGE / var_pipe
    w[ok] = 1.0 / cont[ok] ** 2 / var
    return w


def continuum_chi2(f, g):
    """Return (chi2(a, b), x, Cbar): the quantity minimised per quasar.

    chi2 = sum_i w_i (f_i - C_i)^2 - sum_i ln w_i   (the log term keeps the fit honest about the
    weights, which themselves depend on the continuum).
    """
    ll = f.loglam
    mean_cont = g.mean_cont(ll - np.log10(1 + f.z))
    llmin, llmax = LOG_RF_MIN + np.log10(1 + f.z), LOG_RF_MAX + np.log10(1 + f.z)
    x = (ll - llmin) / (llmax - llmin)

    def chi2(a, b):
        cont = (a + b * x) * mean_cont
        w = _weights(f, cont, g)
        ok = w > 0
        return ((f.flux - cont) ** 2 * w).sum() - np.log(w[ok]).sum()

    return chi2, x, mean_cont


def fit_continuum(f, g):
    """Fit C_q(lambda) = (a + b * x) * Cbar(lambda_rf), x in [0,1] across the forest (paper eq. 2)."""
    chi2, x, mean_cont = continuum_chi2(f, g)
    a0 = (f.flux * f.ivar).sum() / f.ivar.sum()
    m = iminuit.Minuit(chi2, a=a0, b=0.0)
    m.errors["a"] = a0 / 2.0
    m.errors["b"] = a0 / 2.0
    m.errordef, m.print_level = 1.0, 0
    m.migrad()
    a, b = m.values["a"], m.values["b"]
    cont = (a + b * x) * mean_cont
    if not m.valid:
        f.reason = "minuit did not converge"
    if np.any(cont < 0):
        f.reason = "negative continuum"
    if f.reason is None:
        f.cont, f.a, f.b, f.chi2 = cont, a, b, m.fval
    return f.reason is None


# ---- 6. delta ---------------------------------------------------------------------------------
def extract_delta(f, g):
    """delta = f / (C_q * Fbar) - 1, with Fbar the mean transmission stack (paper eq. 1)."""
    expected = f.cont * g.stack(f.loglam)
    w = _weights(f, expected, g)
    ok = w > 0
    # note: the pipeline weight uses var_lss * 7.5 ('var lss mod'), unlike the fit
    ww = np.zeros(f.idx.size)
    var_pipe = 1.0 / f.ivar[ok] / expected[ok] ** 2
    ll = f.loglam[ok]
    ww[ok] = 1.0 / (g.eta(ll) * var_pipe + VAR_LSS_MOD * g.var_lss(ll) + FUDGE / var_pipe)
    delta = np.zeros(f.idx.size)
    delta[ok] = f.flux[ok] / expected[ok] - 1.0
    f.delta, f.weight, f.expected = delta, ww, expected


def process(spec, rows, catalog, g, masks):
    """Run steps 1-6 for the given quasars; return (forests, rejection reasons)."""
    forests, rejected = [], {}
    for row, (tid, z) in zip(rows, catalog):
        f = build_forest(spec, row, tid, z)
        if f is None:
            rejected[int(tid)] = "no valid pixels"
            continue
        apply_calibration(f, g)
        masks.apply(f)
        if (f.ivar > 0).sum() < MIN_PIX:
            rejected[int(tid)] = "short forest"
            continue
        if not fit_continuum(f, g):
            rejected[int(tid)] = f.reason
            continue
        extract_delta(f, g)
        forests.append(f)
    return forests, rejected
