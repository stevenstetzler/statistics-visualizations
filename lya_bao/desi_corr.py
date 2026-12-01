"""Delta fields -> Lya x Lya correlation function.

A transparent re-implementation of what picca v9.0.0 `picca_cf.py` computes for the DR1
baseline (nside 16, 50x50 bins of 4 h^-1 Mpc, delta pixels rebinned by 3, continuum modes
projected out, fiducial Omega_m = 0.315, Omega_r = 7.963e-5).  Steps, in picca's order:

  1. read the forests; keep pixels with weight > 0; rebin by 3         (read_forests)
  2. pixel redshift z = lambda/1215.67 - 1, comoving distance r(z) in the fiducial cosmology
  3. weight *= ((1+z)/(1+2.25))^(2.9-1)                                 (paper eq. 7 / picca z_evol)
  4. project out each forest's mean and linear-in-log(lambda) mode      (project)
  5. find pairs of forests closer than the angle where r_perp can stay < 200 h^-1 Mpc
  6. for every pair of pixels: r_par, r_perp -> bin; accumulate w1 w2 d1 d2 and w1 w2   (pair_kernel)
  7. xi = sum(w d d) / sum(w) per bin, kept separately for each healpix, so the covariance
     can be estimated by subsampling                                    (covariance)

Everything is plain numpy/numba so each line can be compared with the paper and with picca.
"""
import numpy as np
import fitsio
import healpy as hp
import numba as nb
from scipy.spatial import cKDTree

SPEED_LIGHT = 299792.458           # km/s
LAMBDA_LYA = 1215.67               # A
Z_REF, ALPHA = 2.25, 2.9
NP = NT = 50
RP_MAX = RT_MAX = 200.0
NBINS = NP * NT
NSIDE = 16


# ---- fiducial cosmology ------------------------------------------------------------
class Cosmo:
    """Flat LCDM distances in h^-1 Mpc, tabulated and interpolated exactly as picca does."""

    def __init__(self, om=0.315, orad=7.963e-05, wl=-1.0):
        n, zmax = 10000, 10.0
        dz = zmax / n
        self.z = np.arange(n) * dz
        ol = 1.0 - om - orad
        hubble = 100.0 * np.sqrt(ol * (1 + self.z) ** (3 * (1 + wl)) + om * (1 + self.z) ** 3
                                 + orad * (1 + self.z) ** 4)
        steps = SPEED_LIGHT * (1.0 / hubble[:-1] + 1.0 / hubble[1:]) / 2.0 * dz   # trapezoid
        self.r = np.concatenate([[0.0], np.cumsum(steps)])

    def r_comov(self, z):                 # = angular-diameter comoving distance (flat)
        return np.interp(z, self.z, self.r)


# ---- 1-4: forests ----------------------------------------------------------------------
class Forests:
    """All forests of a patch, as flat arrays plus per-forest offsets."""

    def __init__(self):
        self.ra, self.dec, self.loss, self.hpix = [], [], [], []
        self._lam, self._d, self._w = [], [], []


def rebin(lam, delta, w, factor=3, dwave=0.8):
    """Combine `factor` neighbouring pixels, weighting by w (picca Delta.rebin)."""
    start = lam.min() - dwave / 2
    nb_ = np.ceil(((lam[-1] - lam[0]) / dwave + 1) / factor)
    edges = np.arange(nb_) * dwave * factor + start
    idx = np.searchsorted(edges, lam)
    bd = np.bincount(idx, weights=delta * w, minlength=edges.size + 1)[1:-1]
    bw = np.bincount(idx, weights=w, minlength=edges.size + 1)[1:-1]
    keep = bw != 0
    bd[keep] /= bw[keep]
    centres = (edges[1:] + edges[:-1]) / 2
    return centres[keep], bd[keep], bw[keep]


def project(lam, delta, w):
    """Remove the weighted mean and the weighted linear-in-log(lambda) mode of the forest.

    Continuum fitting absorbs exactly these two modes (a_q and b_q), which distorts the
    measured correlation; projecting them out of the data does the same to the model.
    """
    loglam = np.log10(lam)
    mean_d = np.average(delta, weights=w)
    x = loglam - np.average(loglam, weights=w)
    if delta.size > 1:
        res = (w * delta * x).sum() / (w * x ** 2).sum() * x
    else:
        res = delta
    return delta - (mean_d + res)


def read_forests(files, cosmo, rebin_factor=3, do_project=True):
    """Read delta files -> dict of flat per-pixel arrays and per-forest tables."""
    ra, dec, hpix, lam_l, d_l, w_l, ids = [], [], [], [], [], [], []
    for fn in files:
        f = fitsio.FITS(fn)
        lam = f["LAMBDA"].read()
        meta = f["METADATA"].read()
        delta = f["DELTA_BLIND"].read().astype(float)     # (the values are not blinded, see step 2)
        weight = f["WEIGHT"].read().astype(float)
        for k in range(len(meta)):
            sel = weight[k] > 0
            if sel.sum() == 0:
                continue
            l, d, w = rebin(lam[sel], delta[k][sel], weight[k][sel], rebin_factor)
            if l.size == 0:
                continue
            z = l / LAMBDA_LYA - 1.0
            w = w * ((1 + z) / (1 + Z_REF)) ** (ALPHA - 1)
            if do_project:
                d = project(l, d, w)
            ra.append(meta["RA"][k]); dec.append(meta["DEC"][k]); ids.append(meta["TARGETID"][k])
            lam_l.append(l); d_l.append(d); w_l.append(w)
    ra, dec = np.array(ra), np.array(dec)
    hpix = hp.ang2pix(NSIDE, np.pi / 2 - dec, ra)               # RING, like the delta files
    sizes = np.array([x.size for x in lam_l])
    offs = np.concatenate([[0], np.cumsum(sizes)])
    lam = np.concatenate(lam_l)
    z = lam / LAMBDA_LYA - 1.0
    return dict(ra=ra, dec=dec, hpix=hpix, ids=np.array(ids), offs=offs, lam=lam, z=z,
                r=cosmo.r_comov(z), delta=np.concatenate(d_l), w=np.concatenate(w_l))


# ---- 5: pairs ----------------------------------------------------------------------------
def find_pairs(forests, cosmo):
    """Pairs of forests with angle < ang_max; delta1 is the one with the larger RA (as picca)."""
    zmin = forests["z"].min()
    dm = cosmo.r_comov(zmin)
    ang_max = np.pi if 2 * dm < RT_MAX else 2 * np.arcsin(RT_MAX / (2 * dm))
    xyz = np.array([np.cos(forests["ra"]) * np.cos(forests["dec"]),
                    np.sin(forests["ra"]) * np.cos(forests["dec"]),
                    np.sin(forests["dec"])]).T
    tree = cKDTree(xyz)
    pairs = tree.query_pairs(2 * np.sin(ang_max / 2), output_type="ndarray")
    i, j = pairs[:, 0], pairs[:, 1]
    swap = forests["ra"][i] < forests["ra"][j]
    i, j = np.where(swap, j, i), np.where(swap, i, j)
    keep = forests["ra"][i] > forests["ra"][j]
    i, j = i[keep], j[keep]
    cos = np.clip((xyz[i] * xyz[j]).sum(1), -1, 1)
    ang = np.arccos(cos)
    ok = ang < ang_max
    return i[ok], j[ok], ang[ok], ang_max


# ---- 6: the kernel ------------------------------------------------------------------------
@nb.njit(parallel=True, cache=True)
def pair_kernel(i, j, ang, hrow, offs, r, w, d, z, nchunk, nrows):
    """Accumulate the pixel-pair sums of the listed forest pairs, per healpix row."""
    wsum = np.zeros((nchunk, nrows, NBINS))
    xsum = np.zeros((nchunk, nrows, NBINS))
    rpsum = np.zeros((nchunk, nrows, NBINS))
    rtsum = np.zeros((nchunk, nrows, NBINS))
    zsum = np.zeros((nchunk, nrows, NBINS))
    npairs = np.zeros((nchunk, nrows, NBINS), dtype=np.int64)
    step = (i.size + nchunk - 1) // nchunk
    for c in nb.prange(nchunk):
        for p in range(c * step, min((c + 1) * step, i.size)):
            a, b = i[p], j[p]
            cosh, sinh = np.cos(ang[p] / 2), np.sin(ang[p] / 2)
            row = hrow[p]
            for m in range(offs[a], offs[a + 1]):
                if w[m] == 0:
                    continue
                for n in range(offs[b], offs[b + 1]):
                    if w[n] == 0:
                        continue
                    rpar = abs((r[m] - r[n]) * cosh)
                    rtr = (r[m] + r[n]) * sinh              # flat: angular-diameter distance = r
                    if rpar >= RP_MAX or rtr >= RT_MAX:
                        continue
                    bin_ = int(np.floor(rtr / RT_MAX * NT)) + NT * int(np.floor(rpar / RP_MAX * NP))
                    w12 = w[m] * w[n]
                    wsum[c, row, bin_] += w12
                    xsum[c, row, bin_] += w12 * d[m] * d[n]
                    rpsum[c, row, bin_] += rpar * w12
                    rtsum[c, row, bin_] += rtr * w12
                    zsum[c, row, bin_] += 0.5 * (z[m] + z[n]) * w12
                    npairs[c, row, bin_] += 1
    return (wsum.sum(0), xsum.sum(0), rpsum.sum(0), rtsum.sum(0), zsum.sum(0), npairs.sum(0))


def correlate(files, cosmo=None, rebin_factor=3, do_project=True, nchunk=64, verbose=True):
    """Full pipeline: returns per-healpix sums and the total correlation function."""
    cosmo = cosmo or Cosmo()
    F = read_forests(files, cosmo, rebin_factor, do_project)
    i, j, ang, ang_max = find_pairs(F, cosmo)
    if verbose:
        print(f"{F['ra'].size} forests, {F['lam'].size} pixels, {i.size} forest pairs "
              f"(angle < {np.degrees(ang_max):.2f} deg)")
    rows = np.unique(F["hpix"])
    row_of = {h: k for k, h in enumerate(rows)}
    hrow = np.array([row_of[h] for h in F["hpix"][i]])      # each pair is credited to forest 1's healpix
    W, X, RP, RT, Z, NBP = pair_kernel(i, j, ang, hrow, F["offs"], F["r"], F["w"], F["delta"], F["z"],
                                       nchunk, rows.size)
    tw = W.sum(0)
    ok = tw > 0
    out = dict(healpix=rows, W=W, X=X, nb=NBP.sum(0), n_forests=F["ra"].size, n_pairs=int(i.size))
    xi_hp = np.divide(X, W, out=np.zeros_like(X), where=W > 0)
    out["xi_hp"] = xi_hp
    for name, S in (("rp", RP), ("rt", RT), ("z", Z)):
        v = np.zeros(NBINS); v[ok] = S.sum(0)[ok] / tw[ok]
        out[name] = v
    xi = np.zeros(NBINS); xi[ok] = X.sum(0)[ok] / tw[ok]
    out["xi"], out["w_tot"] = xi, tw
    return out


# ---- 7: errors and wedges --------------------------------------------------------------------
def subsample_covariance(xi_hp, w_hp):
    """Covariance by subsampling over healpix pixels (picca.utils.compute_cov)."""
    sw = w_hp.sum(0)
    mean = np.zeros_like(sw)
    ok = sw > 0
    mean[ok] = (xi_hp * w_hp).sum(0)[ok] / sw[ok]
    dev = w_hp * (xi_hp - mean)
    cov = dev.T @ dev
    sww = sw * sw[:, None]
    ok2 = sww > 0
    cov[ok2] /= sww[ok2]
    return cov


def wedge_matrix(rp, rt, weights, mu_edges, r_edges):
    """Matrix A so that wedge_values = A @ xi (picca `wedgize`): inside each (mu, r) cell the
    bins are averaged with the given weights.  Also returns the weighted mean r of each cell."""
    r = np.hypot(rp, rt)
    mu = np.divide(rp, r, out=np.zeros_like(r), where=r > 0)
    A = np.zeros((len(mu_edges) - 1, len(r_edges) - 1, rp.size))
    rmean = np.full((len(mu_edges) - 1, len(r_edges) - 1), np.nan)
    for a in range(len(mu_edges) - 1):
        in_mu = (np.abs(mu) >= mu_edges[a]) & (np.abs(mu) < mu_edges[a + 1]) & (weights > 0)
        for b in range(len(r_edges) - 1):
            m = in_mu & (r >= r_edges[b]) & (r < r_edges[b + 1])
            if m.any():
                A[a, b, m] = weights[m] / weights[m].sum()
                rmean[a, b] = (weights[m] * r[m]).sum() / weights[m].sum()
    return A, rmean
