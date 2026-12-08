# Decisions and gotchas from DR1

## Rules (settled; don't re-ask unless something changed)

- **Which releases to show:** decide case by case for each release.
  After DR1 the notebooks show DR1 and QR3 (`spherex_intro.md` and the SDT search both, and the TAP notebooks have no release filter).
- **DOIs:** cite the DOI of each release the notebook actually loads.
  Each release's overview page on IRSA lists its DOIs (e.g. the [QR overview](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_qr.html) and [DR1 overview](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html)); check the DOIs there rather than copying them from another notebook.
- **`bad_flags` in the Source Discovery Tool:** use the flag list that sets the supplement's CONTAINS_BAD_PIXEL warning (supplement v2.1, sec. 3.3 "Photometric Measurements", p. 45).
  This came from the SSDC developer who wrote the SDT.
  Do not use the shorter "flags for masking pixels for photometry calculations" list just above it.
  For DR1 the list was: TRANSIENT, OVERFLOW, SUR_ERROR, NONFUNC, DICHROIC, MISSING_DATA, HOT, COLD, NONLINEAR, CROSSTALK, GHOST, GHOST_FPA, GHOST_EXT, STREAK, PERSIST, BLOOM, SNOWBALL, HALO, SATELLITE_HALO.
  FULLSAMPLE is informational and was removed.
- **Supplement:** link `SPHEREx_Expsupp.pdf` (the `_QR` suffix was dropped for DR1).
  Only the current version is online, so cite sections and tables, not pages.
  For flag definitions, the online supplement is the reference, not plans for a future release.
  Cite the flag table by number (Table 16 in v2.1) and recheck the number when a new version appears.
- **No test code in the notebooks:** test against pre-release hosts with `scripts/run_release_test.py`, which changes only a copy.
- **`cloud_access`:** assume the new SIA collection fills it.
  If a pre-release collection has it empty, build the S3 path from the URI for local testing only, and don't commit that.

## Gotchas

- irsatest/irsadev are reachable only on the IRSA network or VPN.
  Cloud notebook servers get 403 or cannot resolve them.
- IRSA production TAP/SIA can return 502 for a while.
  For non-SPHEREx lookups in tests (like 2MASS), irsatest works too.
- `spherex.plane.datarelease` is a date, not a release name.
  To pick out one release in TAP, filter on the URI path (`a.uri LIKE 'ibe/data/spherex/<rel>/%'`) or `obs_publisher_did`.
- Each release has a `_cal` SIA collection listing calibration files (ePSF, SAPM) per detector.
  It is the quickest way to learn calibration version names.
- IBE mirrors the S3 paths, so `s3://nasa-irsa-spherex/<rel>/...` reads can be pointed at `https://<host>/ibe/data/spherex/<rel>/...` for testing.
- For DR1, pre-release S3 data sat in a staging bucket (`nasa-irsa-spherex-dr1-staging`) that moved to the public `nasa-irsa-spherex` on release day.
- FLAGS keywords changed between releases (`MP_*` in QR2, `MSKN*`/`MSKD*` from QR3).
  New flags can appear in the supplement before they appear in image headers (SATELLITE_HALO, bit 29, was in supplement v2.0 but not in DR1 v7.0.5 headers), so code must tolerate missing flag names.
- To look at a pre-release host by hand, set both `Irsa.sia_url = "https://irsadev.ipac.caltech.edu/SIA"` and `Irsa.tap_url = "https://irsadev.ipac.caltech.edu/TAP"`.
  `Irsa.list_collections()` uses TAP, so it lists production collections unless `tap_url` is set too.
  irsadev SIA `access_url`s point at a dev IBE host.
  IRSA may load only part of the sky, so confirm the notebook positions are covered.
- Select detectors by name, never by position.
  The SDT once took D4 as `results.group_by('energy_bandpassname').groups[3]`, which is D4 only if all six detectors have images at the position.
  DR1 at the demo position had D1, D2, D4 and D5, so it silently used D5 with every label still saying D4.
  Fixed for DR1 by matching `groups.keys` to `'SPHEREx-D4'`.
- Don't take row `[0]` of an SIA result and assume it is a particular image.
  The order of the rows changes as new data are ingested, so the first row can silently become a different image.
  After DR1 the intro's first row became a Detector 1 image while the text described Detector 2 (#426).
  Pin a specific image by `obs_id` and `energy_bandpassname` instead (#427 does this for the intro).
- The SDT's sec. 12.1 measures a hard-coded SExtractor source number (`selected_ids = [65]`).
  The numbering changes whenever the images change, so check the number on every release, including release day.
  For DR1 it was left as 65 (a real source, mid-brightness) with a release-day check.
- Production Firefly (irsa.ipac.caltech.edu/irsaviewer) can't load images from pre-release hosts: it shows "failed".
  Use the same host's viewer (`https://irsatest.ipac.caltech.edu/irsaviewer`) when testing (`run_release_test.py` does this), and check production Firefly on release day.
- For DR1, MOST on the pre-release hosts didn't index the new release, so `MOST_queries.md` couldn't be tested end to end before release.
  Check again for the next release.
  Its SPHEREx cutout cell could still be tested: take the exposures production MOST returns, find the new-release file with the same observation ID (`level2_<week>_<n>_<det>`) on the pre-release IBE, and run the cell on it.

## Release-day checklist (DR1's final shape)

For DR1, steps 2 and 3 were missed: the SDT kept its old DOI, and `spherex_cutouts.md`, `spherex_intro.md` and `spherex_psf.md` changed without their `**Updated:**` dates being bumped.
Check both carefully on release day.

1. Confirm the release is live: `scripts/check_release.sh <rel>`.
   Check the SIA collection names in the intro and SDT, and confirm production SIA rows have `cloud_access`.
2. Put in the new DOI (SDT acknowledgements).
3. Bump `**Updated:**` in every notebook that changed.
4. Run each changed notebook against production with `jupytext --to notebook --execute` in its conda env (the SDT's is `conda-spherex_sdt.yml`, which includes SExtractor).
   Check the Firefly tabs show images, and that the SDT's hard-coded `selected_ids` still gives a real spectrum.
5. `techniques-and-tools/MOST_queries.md` uses SPHEREx too.
   It needed no changes for DR1; check whether MOST serves the new release and which release it returns.
6. Recheck the supplement's flag table number.
7. Mark the draft PR ready for review (it closes the release issue).
8. Update this skill with what was learned.
