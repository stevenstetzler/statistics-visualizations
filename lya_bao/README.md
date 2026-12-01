# lya_bao: walking through the DESI Lyα BAO analysis with public DR1 data

A step-by-step reproduction of the ideas in *DESI DR2 results I: BAO from the Lyman-α forest*
(Karim et al., PRD 112, 083514; arXiv:2503.14739), using the **public DR1** data because DR2 is not
yet released. The DR1 analysis is DESI2024-IV (arXiv:2404.03001).

Why DR1: the DR2 spectra, catalogs and correlation products are not public (the DESI releases page
lists only EDR and DR1). The Zenodo record for the DR2 paper holds only figure-level data.

## Data (not committed; ~1.8 GB)

Everything comes from <https://data.desi.lbl.gov/public/dr1/>. Set `LYA_BAO_DATA` to the folder, or
create `lya_bao/data/` (git-ignored).

| File | Source | Size |
|---|---|---|
| `zlya_qso_cat.fits` | `vac/dr1/zlya/v1.0/qso_cat_dr1_main_dark_healpix_zlya-v0.fits` | 281 MB |
| `hp10351/coadd-main-dark-10351.fits` | `spectro/redux/iron/healpix/main/dark/103/10351/` | 796 MB |
| `hp10351/spectra-main-dark-10351.fits.gz` (gunzip it) | same directory; per-exposure spectra | 737 MB |
| `vac/delta-772.fits.gz` | `vac/dr1/lya-deltas/v1.0/delta-lya-0-0/Delta/`. The δ files are numbered in **RING** nside-16 pixels; healpix 10351 (nside 64, NESTED) lies in RING pixel 772 | 5 MB |

## Steps

| Step | Script | Status | Output |
|---|---|---|---|
| 1. Sample, individual vs coadded spectra, forest regions | `01_spectra.py` | done | `figures/fig01..03`, page: `index.html` |
| 2. Spectra → flux-transmission field δ (continuum, masks) | | next | |
| 3. δ → correlation functions, wedges | | planned | |
| 4. Fit α∥, α⊥ | | planned | |

## Notes from step 1

- The DR1 `zlya` catalog has 856,767 quasars: 709,565 at z>1.77 (used for QSO×Lyα) and 448,995 at
  z>2.1 (used for Lyα×Lyα).
- A coadd's inverse variance equals the sum of the exposures' inverse variances (median ratio
  1.000000; 0.02% of 203,571 valid camera-B pixels deviate, with the coadd 20-40% lower; cause not yet checked).
- Per-pixel forest S/N is only ~1-2 (median 1.5 for the 84 z>2.1 quasars in healpix 10351). The BAO
  signal comes from correlating hundreds of thousands of such noisy pixels.
- The public δ file lists our example quasar with MEANSNR 3.81, matching our 3.8, and contains 82 of the 84 z>2.1 quasars in the pixel.
- Public DR1 δ and correlation files carry `BLINDING = desi_y1`. See the caveat before step 4.
