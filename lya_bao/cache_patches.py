"""Compute (and cache) the Lya x Lya correlation of the sky patches with desi_corr.py."""
import glob, os, sys, time
import numpy as np
import desi_io as io
import desi_corr as dc

OUT = os.path.join(io.DATA, "cf_out")


def patch(radius):
    """Per-healpix weights and xi for the delta files within `radius` degrees of healpix 772."""
    fn = os.path.join(OUT, f"mine_r{radius}.npz")
    if os.path.exists(fn):
        d = np.load(fn)
        return {k: d[k] for k in d.files}
    files = sorted(glob.glob(os.path.join(io.DATA, f"patch_r{radius}", "*.fits.gz")))
    t0 = time.time()
    res = dc.correlate(files)
    print(f"R={radius}: {len(files)} files, {time.time() - t0:.0f} s")
    keep = {k: res[k] for k in ("healpix", "W", "X", "xi_hp", "rp", "rt", "z", "nb", "xi", "w_tot")}
    keep["n_forests"], keep["n_pairs"] = res["n_forests"], res["n_pairs"]
    np.savez(fn, **keep)
    return keep


if __name__ == "__main__":
    for r in [int(a) for a in sys.argv[1:]] or [6, 12]:
        patch(r)
