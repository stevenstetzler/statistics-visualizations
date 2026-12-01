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
| `vac/attrs_lya.fits.gz`, `vac/attrs_ciii.fits.gz` | `vac/dr1/lya-deltas/v1.0/delta-{lya,ciii}-0-0/Log/delta_attributes.fits.gz` (global mean continuum, variance functions, calibration) | 13 + 34 MB |
| `vac/dla_cnngp.fits` | `vac/dr1/dla-cnn-gp/v1.0/dla_catalog_cnngp_combine_dr1.fits` | 93 MB |
| `vac/continuum_fitting_mask.txt`, `vac/picca_delta.ini` | `vac/dr1/lya-deltas/v1.0/delta-lya-0-0/` (sky-line mask and the DR1 baseline settings) | small |
| `vac/delta-772.fits.gz` | `vac/dr1/lya-deltas/v1.0/delta-lya-0-0/Delta/`. The δ files are numbered in **RING** nside-16 pixels; healpix 10351 (nside 64, NESTED) lies in RING pixel 772 | 5 MB |

## Steps

| Step | Script | Status | Output |
|---|---|---|---|
| 1. Sample, individual vs coadded spectra, forest regions | `01_spectra.py` | done | `figures/fig01..03`, page: `index.html` |
| 2. Spectra → flux-transmission field δ (continuum, masks), checked against DESI's δ file | `02_deltas.py`, `desi_delta.py` | done | `figures/fig04..07`, `figures/step2_summary.json`, page: `index.html` |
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

## Notes from step 2

- `desi_delta.py` re-implements the per-quasar part of picca v9.0.0's delta extraction with the DR1
  settings. The global functions (mean continuum, mean-transmission stack, eta, var_lss, calibration)
  are read from DESI's published attribute files, because they are fitted over all ~447k quasars.
- Against `delta-772.fits.gz`: the same 82 of 84 quasars are accepted; 71 forests match DESI's
  continuum to ~1e-6 (median per-pixel |delta diff| 3e-8); 6 forests differ in which pixels the DLA mask
  removes (all within ~5% of the 0.8 transmission cut, probably a different DLA catalog version); 5
  forests have identical pixels and inputs but a fit up to ~1 sigma away along the a_q-b_q degeneracy
  (unexplained).
- picca v9.0.0 writes delta values unmodified: `DELTA_BLIND` is only a column name. Where the DR1
  blinding enters the correlations is not yet determined.
- Per pixel the pipeline noise (median 0.64 in delta units) is about twice the real fluctuation
  (median 0.30), so step 3 must average over very many pixel pairs.
