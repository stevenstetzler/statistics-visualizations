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
| `vac/cf_{lya_x_lya,lya_x_lyb,qso_x_lya,qso_x_lyb}_exp.fits` | `vac/dr1/lya-correlations/v1.0/` (the four released correlations with covariance and distortion matrix) | 100 + 100 + 400 + 400 MB |
| `vac/dmat_{lya_x_lya,lya_x_lyb,qso_x_lya,qso_x_lyb}.fits` | `vac/dr1/lya-correlations/v1.0/` (the real distortion matrices; **not** the identity `DM` column inside `cf_*_exp.fits`) | 450 + 450 + 1800 + 1800 MB |
| `vac/full-covariance-smoothed.fits` | same directory (smoothed 15,000 x 15,000 covariance) | 1.8 GB |
| `vac/attrs_lyb.fits.gz` | `vac/dr1/lya-deltas/v1.0/delta-lyb-0-0/Log/delta_attributes.fits.gz` | 4 MB |
| `deltas_all/`, `patch_r{6,12,20}/` | 66 delta files within 20 deg of healpix pixel 772, and nested symlink patches; build with `make_patches.py` | 357 MB |
| `vac/delta-772.fits.gz` | `vac/dr1/lya-deltas/v1.0/delta-lya-0-0/Delta/`. The δ files are numbered in **RING** nside-16 pixels; healpix 10351 (nside 64, NESTED) lies in RING pixel 772 | 5 MB |

## Steps

| Step | Script | Status | Output |
|---|---|---|---|
| 1. Sample, individual vs coadded spectra, forest regions | `01_spectra.py` | done | `figures/fig01..03`, page: `index.html` |
| 2. Spectra → flux-transmission field δ (continuum, masks), checked against DESI's δ file | `02_deltas.py`, `desi_delta.py` | done | `figures/fig04..07`, `figures/step2_summary.json`, page: `index.html` |
| 3. δ → correlation functions: estimator re-implemented and checked against picca; a 66-healpix patch checked against the release | `03_correlations.py`, `desi_corr.py`, `cache_patches.py`, `make_patches.py` | done | `figures/fig08..12`, `figures/step3_summary.json`, page: `index.html` |
| 4. BAO fit with Vega (DR1 baseline model, public DR1 products) | `04_fit.py`, `vega_dr1/make_configs.py` | done | `figures/fig13..15`, `figures/step4_summary.json`, page: `index.html` |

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
- picca v9.0.0 writes delta values unmodified: `DELTA_BLIND` is only a column name.
- Per pixel the pipeline noise (median 0.64 in delta units) is about twice the real fluctuation
  (median 0.30), so step 3 must average over very many pixel pairs.

## Notes from step 3

- `desi_corr.py` re-implements `picca_cf.py` for Lya x Lya (rebin by 3, pixel redshifts and distances in
  the fiducial cosmology, redshift-evolution weight, projection, pair loop, per-healpix sums, subsampling
  covariance). On the 7-pixel patch it matches picca v9.0.0 bin by bin: weights to 3e-13, xi per
  healpix to 3e-16, identical pair counts.
- The 66-pixel patch (picca, 15.6 min on 4 cores) reproduces the released Lya x Lya correlation within
  its own errors: z-scores over 2,500 bins have mean -0.02 and std 0.99; chi2 per point 0.84 over 140
  wedge points. The error scales roughly as N^-1/2 with the number of healpix pixels (7.7, 4.9, 3.6
  times the full-release error for 7, 23, 66 pixels; N^-1/2 would give 12, 6.7, 3.9).
- Only Lya x Lya was recomputed. The other three correlations, the distortion matrices and the covariance
  are used as released. A full recomputation would take about 4 hours per correlation on 4 cores.
- Blinding: the current picca export tool lists `desi_y1` among its "not blinded" strategies (it renames
  `DA_BLIND` to `DA`, no template), and the released files carry the exported name `DA`. With the
  agreement above (which cannot exclude a few-percent shift) this suggests the public DR1 correlations
  are unblinded. Step 4 should confirm this by reproducing the published DR1 alphas
  (0.988 +/- 0.020, 1.013 +/- 0.023).

## Notes from step 4

- Fit: Vega v1.8.1 (clone of github.com/andreicuceu/vega), configs generated from the DR1 baseline of
  DESI2024-IV (`examples/deprecated/DESI_DR1_data` in the Vega repo) with only the paths changed
  (`vega_dr1/make_configs.py`). 9,540 bins (10 < r < 180 Mpc/h), 17 fitted parameters, Minuit.
- Result: alpha_par = 0.9895 +/- 0.0195, alpha_perp = 1.0132 +/- 0.0230, rho = -0.463;
  chi2 = 9630.3 for 9540 - 17 dof (1.011, PTE 0.22), no parameter at a limit. Published DR1:
  0.988 +/- 0.020, 1.013 +/- 0.023, rho -0.46. D_H/r_d = 8.53 +/- 0.17, D_M/r_d = 39.70 +/- 0.90 with the
  fiducial distances of the DR2 paper's Table I.
- Pitfall: the `DM` column in the exported `cf_*_exp.fits` is the identity matrix. Using it gave chi2/dof 1.62,
  parameters at their limits and a model that misses the high-mu wedge (Fig 14). Use the `dmat_*.fits` files.
- Vega's output stores the data in the first n entries of its arrays but the distorted model on a larger
  rp grid, so for the quasar cross-correlations the model entries matching the data start at index 1250.
- The public DR1 data are not numerically blinded: the fit reproduces the published values, and both
  picca's export tool and Vega treat `desi_y1` files as unblinded.
- Profile likelihoods: `make_configs.py` also writes `main_scan_ap.ini` / `main_scan_at.ini` (1D chi2 scans). I started
  them but stopped them after ~30 min: each grid point is a full re-minimisation (~10 min with two running), so
  13-16 points take hours. The Fig 16 code in `04_fit.py` is therefore untested.
- Memory: a Vega run needs ~5 GB; two at once plus anything that loads the covariance exceeded 15 GB once.
