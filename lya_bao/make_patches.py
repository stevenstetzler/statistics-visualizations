"""Download the DR1 delta files within 20 degrees of RING nside-16 pixel 772 and group them into
nested patches (data/patch_r6, patch_r12, patch_r20) of symlinks, as used in step 3.

Run:  LYA_BAO_DATA=/path/to/data python make_patches.py
"""
import os
import re
import subprocess
import numpy as np
import healpy as hp
import desi_io as io

BASE = "https://data.desi.lbl.gov/public/dr1/vac/dr1/lya-deltas/v1.0/delta-lya-0-0/Delta/"
CENTRE, NSIDE, RADII = 772, 16, (6, 12, 20)


def main():
    listing = subprocess.run(["curl", "-sS", "-L", "-m", "60", BASE], capture_output=True, text=True).stdout
    pix = np.array(sorted(int(m) for m in re.findall(r'href="delta-(\d+)\.fits\.gz"', listing)))
    centre = np.array(hp.pix2vec(NSIDE, CENTRE))
    sep = np.degrees(np.arccos(np.clip(np.array(hp.pix2vec(NSIDE, pix)).T @ centre, -1, 1)))
    store = os.path.join(io.DATA, "deltas_all")
    os.makedirs(store, exist_ok=True)
    for p in pix[sep < max(RADII)]:
        dst = os.path.join(store, f"delta-{p}.fits.gz")
        if not os.path.exists(dst):
            subprocess.run(["curl", "-sS", "-L", "-m", "300", "-o", dst, f"{BASE}delta-{p}.fits.gz"], check=True)
    for r in RADII:
        d = os.path.join(io.DATA, f"patch_r{r}")
        os.makedirs(d, exist_ok=True)
        for p in pix[sep < r]:
            link = os.path.join(d, f"delta-{p}.fits.gz")
            if not os.path.exists(link):
                os.symlink(os.path.join(store, f"delta-{p}.fits.gz"), link)
        print(f"patch_r{r}: {len(os.listdir(d))} files")


if __name__ == "__main__":
    main()
