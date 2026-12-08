# Release-dependent spots in the SPHEREx notebooks

Checked against `main` on 2026-12-03, after DR1 (released 2026-11-12).
Any SPHEREx notebook merged after that date is not listed here: go through it the same way and add it.
Line numbers drift; search for the quoted text instead.
Paths are relative to `tutorials/spherex/`.

## spherex_cutouts.md (TAP + IBE cutouts)

- TAP query on `spherex.artifact`/`spherex.plane`, with no release filter, so it returns every release IRSA serves (DR1 and QR3 after DR1).
  The text says "The SPHEREx metadata tables include DR1 and QR3 images."
- Cutout URL prefix `'https://irsa.ipac.caltech.edu/' || a.uri`.
- Comment listing extensions 1-6 (IMAGE, FLAGS, VARIANCE, ZODI, EPSF, WCS-WAVE); check against a new image.
- Supplement link (`SPHEREx_Expsupp.pdf`), `**Updated:**`.

## spherex_psf.md (TAP + IBE cutouts + S3)

- Same TAP query and cutout URL prefix as cutouts.
- Intro and sec. 5.2 text on which releases supersede which ("QR3 and DR1 supersede QR2").
- "primary HDU plus 6 extensions (IMAGE, FLAGS, VARIANCE, ZODI, EPSF, WCS-WAVE)"; check against a new image.
- Sec. 5.1 reads the image's own `EPSF` extension (image version >= 7.0).
  Sec. 5.2 is for QR2 images, which have no `EPSF` extension, and reads ePSF calibration files from S3 (`qr3/epsf/cal-epsf-v*-*`).
  Every sec. 5.2 cell is guarded by `if not epsf_in_image:`, so it is skipped for new images.
  The guard was added during the DR1 update, after the fallback was found overwriting a new image's own ePSF; keep it.
- Supplement link, `**Updated:**`.

## spherex_intro.md (SIA)

- Sec. 2: "This notebook uses data from SPHEREx Data Release 1 (DR1)." and the supersede sentence.
- Sec. 5 takes `results['access_url'][0]`, so which image the rest of the notebook describes depends on SIA row order (#426).
  #427 (open on 2026-12-08) pins it to `obs_id` `2025W19_1B_0166_1`, `SPHEREx-D2`; once merged, check that this image is still returned.
- Bullet list of collections (`spherex_dr1`, `spherex_dr1_deep`, `spherex_qr3`, `spherex_qr3_deep`) and `Irsa.query_sia(..., collection=['spherex_dr1', 'spherex_qr3'])`.
- Sec. 6 extension list and sec. 12 describe the `EPSF` bintable (DR1: 441 rows = 21x21 regions, 5x oversampled via `OVSMPX`/`OVSMPY`).
- Sec. 8d prints `spectral_image_header['L2 N_*']` and explains the `_NB` and `_NS` keywords.
  It cites the supplement's flag table (Table 16 in supplement v2.1).
- Sec. 9 loops over FLAGS header `MSKNnnnn` (name) / `MSKDnnnn` (description).
  QR2 used `MP_*`.
- Supplement link, `**Updated:**`.

## spherex_source_discovery/spherex_source_discovery_tool_demo.md (SIA + S3 + TAP)

- Sec. 5 "valid as of **SPHEREx Data Release 1 (DR1), November 2026**" note.
- Sec. 5 parameters: `data_release = "dr1"`, `sia_collection = [f"spherex_{data_release}", "spherex_qr3"]`, `sapm_collection = "cal-sapm-v3-2026-191"`.
  `data_release` also builds the S3 path `nasa-irsa-spherex/{data_release}/solid_angle_pixel_map/{sapm_collection}/...` (folder is `solid_angle_pixel_map/`, not `sapm/`).
- "Note that we have used the collections `spherex_dr1` and `spherex_qr3`" sentence after the SIA query.
- Sec. 6 picks the D2 and D4 images by `energy_bandpassname` (D4 through `groups.keys`).
  Check that the search still returns both detectors at the demo position.
  It takes the first D2 row and the first D4 row, and SIA row order changes as data are ingested (see decisions.md), so which images are used, and therefore `selected_ids`, can change even without a new release.
- Sec. 7 `get_s3_fpath(cloud_access)`: needs `cloud_access` filled in SIA results.
- Sec. 12.1 TAP query (`pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")`, no release filter) and cutout URL prefix.
- Sec. 12.1 `selected_ids = [65]`: a SExtractor source number from sec. 10, so it changes when the images do.
  Check it still names a real source.
- Sec. 12.2 `bad_flags`: the supplement's CONTAINS_BAD_PIXEL list (see decisions.md), and the sentence citing the flag table (Table 16).
- Acknowledgements: DOI sentence.
  As of 2026-12-08 it cites `10.26131/IRSA629` as the QR2 DOI, but that is the QR1 DOI, and the notebook loads DR1 and QR3.
  #425 (open on 2026-12-08) replaces it with the DR1 and QR3 DOIs.
- Supplement link, `**Updated:**`.
- Package `spherex_source_discovery_tool/aperture_photometry.py`: `build_phot_table` reads flag names from `MSKN*` (falls back to `MP_*`); `grab_star` skips `bad_flags` entries an image does not define.
  Check both against new FLAGS headers.

## spherex_spectrophotometry/spherex_spectrophotometry_tool.md (TAP + S3)

- TAP query on `spherex.obscore` with no release filter; each image's release comes from its `obs_collection` (`_release_of`), and the S3 path from that release prefix.
  Text and comments mention "DR1 (year 1) + QR3 (year 2)".
- Lists S3 folders with `s3fs` (L2 version folders, `<release>/epsf`, other calibration products), so the release's files must be in the public bucket; `run_release_test.py` does not redirect these reads.
- Supplement link uses the versioned file `SPHEREx_Expsupp_v2.1.pdf`; only the current version stays online (v2.0 now returns 404).
  #425 (open on 2026-12-08) switches it to `SPHEREx_Expsupp.pdf`, the link the other SPHEREx notebooks use.
- Link to the "SPHEREx Data Release 1 (DR1) Overview" page and its DOIs.
- `**Updated:**`.

## spherex_hipscube.md (HiPS)

- `hips_data_url = "https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/hips5_cube/hips_20261026"`: release and build date are in the path.
  `hips_url` (`.../data/hips/SPHEREx/spherex_allsky_cube`) has neither.

## spherex_mosaic.md

- Supplement link.
- The static `M101_irsa.fits` demo cube was not regenerated for DR1.

## spherex.md (landing page)

- Wording about Quick Releases and Data Releases ("e.g., DR1") and the supersede sentence.

## techniques-and-tools/MOST_queries.md

- Uses SPHEREx but needed no changes for DR1.
  Sec. 5 queries MOST with `catalog="spherex"` (Vesta, Aug 2025); `plot_path()` uses only MOST's output columns; the cutout cell reads `hdul[1]` and `PC1_1`/`PC1_2`.
  No release-specific code, but which release MOST returns is known only after release (see decisions.md).

## Repo files

- `deploy_to_fornax_manifest.in` and `notebook_metadata.yml` list the SPHEREx files; update them if files are added, renamed or removed (a stale manifest entry fails CI).
