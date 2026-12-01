---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.13
    jupytext_version: 1.18.1
kernelspec:
  display_name: Python 3 (ipykernel)
  language: python
  name: python3
authors:
  - name: Deeksha Mohanty
---

# Euclid DR1 HATS Catalogs: Bulk Access to 1D Spectra

+++

This tutorial shows how to select a large number of Euclid DR1 objects and load their combined 1D spectra in bulk from the Euclid DR1 HATS catalogs.

+++

## Learning Goals

In this tutorial, we will:

- Load the spectra of many objects at once, starting from catalog values, a list of `object_id`s, a list of positions, or a region of the sky.
- Decide whether to load a result into memory or save it to disk.
- Show tens of thousands of spectra at once, and combine them into one stacked spectrum.

+++

## 1. Introduction

The combined 1D NISP spectra are stored in the HATS catalog `sir_combined_spectra`, with one spectrum per row in the nested column `spectrum`.
Because the spectra are in the catalog itself, loading many spectra is a catalog query: there is no limit on the number of spectra, and no need to download the original FITS files, each of which holds many spectra.

For an introduction to the catalogs, their paths, and the `spectrum` column, see the [Euclid DR1 HATS Catalogs introduction](1-euclid-dr1-hats-intro.md).

How we select the spectra depends on what we start from:

| Case | Starting point | Section |
|---|---|---|
| 1 | Catalog values only, no positions or IDs (e.g., high-quality galaxy spectra) | 4 |
| 2 | A list of `object_id`s | 5 |
| 3 | A list of positions (RA, Dec) | 6 |
| 4 | A region of the sky | 7 |

`sir_combined_spectra` contains only the spectra and a few identifying columns (`object_id`, `tileid`, `lrange`, `n_dith`).
Values such as redshifts and quality measurements are in the other DR1 catalogs, so Case 1 selects objects in those catalogs and then joins the selection to the spectra on `object_id`.

+++

### 1.1 Duplicate object IDs

As described in the introduction tutorial, `object_id` alone usually does not identify a unique row.
In `sir_combined_spectra`, an object can have a red grism spectrum (`lrange` = `RGS`), a blue grism spectrum (`BGS`), or both, and can have more than one spectrum with the same `lrange`.
Every method below therefore returns every spectrum of each selected object.

+++

## 2. Imports

```{code-cell} ipython3
# # Uncomment the next line to install dependencies if needed.
# %pip install astropy "lsdb>=0.8.1" matplotlib numpy pandas pyarrow s3fs
```

```{code-cell} ipython3
import time  # Time the queries

import lsdb  # Query HATS catalogs
import matplotlib.pyplot as plt  # Plot spectra
import numpy as np  # Stack spectra
import pandas as pd  # Stack spectra
```

## 3. Catalog Paths

```{code-cell} ipython3
s3_bucket = "nasa-irsa-euclid-dr1"
collections_prefix = "contributed/dr1/hats/reformatted_catalogs"


def collection_uri(catalog):
    """S3 URI of the HATS collection for a Euclid DR1 catalog."""
    return f"s3://{s3_bucket}/{collections_prefix}/{catalog}"


spectra_columns = ["object_id", "tileid", "lrange", "n_dith", "spectrum"]
spectra_catalog = lsdb.open_catalog(collection_uri("sir_combined_spectra"), columns=spectra_columns)
spectra_catalog
```

## 4. Case 1: Select by Catalog Values

+++

Here we start without positions or object IDs and select high-quality galaxy spectra from the Deep Survey, following the sample of [Euclid Collaboration: Le Brun et al. 2026](https://arxiv.org/abs/2611.17960) (Sect. 4.3), who used it to check the Euclid redshifts against the DESI survey and by visual inspection.
Their criteria are spread over three catalogs:

| Catalog | Criterion | Meaning |
|---|---|---|
| `spectro_z_spe_quality_deep` | `spe_n_dith_med >= 15`, `spe_npix >= 800` | The spectrum is complete and combines many exposures |
| `mer_catalogue_deep_survey` | `point_like_prob < 0.05`, `spurious_prob < 0.5`, `kron_radius < 50` | The object is an extended galaxy (not a star), not very large, and not a spurious detection |
| `spectro_z_spe_galaxy_candidates_deep` | `spe_rank == 0`, `0.85 < spe_z < 1.85`, `spe_z_prob > 0.94`, `spe_z_rel > 0.05` | The best redshift solution, in the range where the H$\alpha$ line is in the red grism, and reliable |

The paper also requires an H$\alpha$ flux above $1.5 \times 10^{-16}$ erg s$^{-1}$ cm$^{-2}$, from `spectro_line_features_spe_line_features_deep`.
We leave out that criterion, because that catalog is large (about 944 million rows), so our sample is larger than the paper's.

[TODO] Check whether the paper's sample also requires `spe_class == 'GALAXY'`, and whether the Deep tables cover only the Euclid Deep Field North (the paper's sample).

```{code-cell} ipython3
quality = lsdb.open_catalog(
    collection_uri("spectro_z_spe_quality_deep"), columns=["object_id", "spe_n_dith_med", "spe_npix"]
).query("spe_n_dith_med >= 15 and spe_npix >= 800")

mer = lsdb.open_catalog(
    collection_uri("mer_catalogue_deep_survey"), columns=["object_id", "point_like_prob", "spurious_prob", "kron_radius"]
).query("point_like_prob < 0.05 and spurious_prob < 0.5 and kron_radius < 50")

galaxies = lsdb.open_catalog(
    collection_uri("spectro_z_spe_galaxy_candidates_deep"), columns=["object_id", "spe_rank", "spe_z", "spe_z_prob", "spe_z_rel"]
).query("spe_rank == 0 and spe_z > 0.85 and spe_z < 1.85 and spe_z_prob > 0.94 and spe_z_rel > 0.05")
```

Every Euclid DR1 HATS catalog is partitioned on coordinates calculated from `object_id` (`ra_from_object_id`, `dec_from_object_id`), so the same `object_id` falls in the same HEALPix pixel in every catalog.
We can therefore join the catalogs on `object_id`, and LSDB joins them pixel by pixel.
We keep only the red grism spectra, which contain H$\alpha$ for this redshift range.

```{code-cell} ipython3
sample = galaxies.join(quality, left_on="object_id", right_on="object_id", suffixes=("", "_quality"))
sample = sample.join(mer, left_on="object_id", right_on="object_id", suffixes=("", "_mer"))

red_spectra = spectra_catalog.query("lrange == 'RGS'")
sample_spectra = sample.join(red_spectra, left_on="object_id", right_on="object_id", suffixes=("", "_spectra"))
sample_spectra
```

[TODO] Check for duplicate `object_id`s in each catalog before joining (Section 1.1), and count the rows of `sample_spectra`.

+++

## 5. Case 2: A List of Object IDs

+++

When we start from a list of `object_id`s (for example, from a table in a paper), we use `id_search`, which looks up the IDs in the catalog's index table on `object_id`.

[TODO] Replace this stand-in list (taken from the Case 1 sample) with a realistic example.

```{code-cell} ipython3
object_ids = galaxies.head(100)["object_id"].to_list()
id_spectra = spectra_catalog.id_search(values={"object_id": object_ids})
id_spectra
```

## 6. Case 3: A List of Positions

+++

When we start from a list of positions, we load the list into LSDB and cross match it against `sir_combined_spectra`.
The list can contain many positions (for example, a million); LSDB matches it pixel by pixel.
We use a match radius of 0.2 arcseconds, as Euclid Collaboration: Le Brun et al. (2026) did when matching Euclid to DESI (Sect. 4.1).

[TODO] Replace this stand-in table (positions from the Case 1 sample) with an external list, such as DESI DR1 positions.

```{code-cell} ipython3
positions = galaxies.head(100)[["ra_from_object_id", "dec_from_object_id"]].rename(
    columns={"ra_from_object_id": "ra", "dec_from_object_id": "dec"}
)
positions_catalog = lsdb.from_dataframe(positions, ra_column="ra", dec_column="dec")
position_spectra = positions_catalog.crossmatch(spectra_catalog, radius_arcsec=0.2, n_neighbors=10, suffixes=("_input", ""))
position_spectra
```

## 7. Case 4: A Region of the Sky

+++

For all spectra around a single position, we use a cone search.
Here we use a 30 arcminute radius around NGC 6543, in the Euclid Deep Field North.

```{code-cell} ipython3
ngc6543_ra, ngc6543_dec = 269.6394799, 66.6329765  # degrees
region_spectra = spectra_catalog.cone_search(ra=ngc6543_ra, dec=ngc6543_dec, radius_arcsec=30 * 60)
region_spectra
```

## 8. Load or Save the Results

+++

Every result above is lazy: nothing is read until we ask for it.

- **Small results** (up to tens of thousands of spectra): load them into memory with `compute()`.
- **Large results**: each spectrum takes a few kilobytes, so a million spectra take several gigabytes. Save them to a local HATS catalog with `to_hats`, which processes one partition at a time, and open it later with `lsdb.open_catalog`.

[TODO] Measure the size and run time for each case, and replace "a few kilobytes" and "several gigabytes" with the measured values.

```{code-cell} ipython3
id_spectra_loaded = id_spectra.compute()
id_spectra_loaded[["object_id", "tileid", "lrange", "n_dith"]]
```

```{code-cell} ipython3
region_spectra.to_hats("euclid_dr1_ngc6543_spectra")
```

## 9. What Many Spectra Make Possible

+++

Here we use the Case 1 sample to show what loading tens of thousands of spectra at once makes possible.

+++

### 9.1 How many spectra, and where they come from

+++

In the original Euclid data products, the spectra are packed into FITS files with one spectrum per extension, and each Euclid tile has many such files.
Collecting these spectra from the original files would mean finding which tiles they are in, downloading those files, and reading out each spectrum.
Here we count the spectra and the tiles they come from, loading only small columns.

```{code-cell} ipython3
spectra_light = lsdb.open_catalog(collection_uri("sir_combined_spectra"), columns=["object_id", "tileid", "lrange"])
sample_light = sample.join(
    spectra_light.query("lrange == 'RGS'"), left_on="object_id", right_on="object_id", suffixes=("", "_spectra")
).compute()

print(f"{len(sample_light):,} red grism spectra of {sample_light['object_id'].nunique():,} galaxies, from {sample_light['tileid'].nunique():,} Euclid tiles")
```

[TODO] Add the number of original FITS files (about 150 per tile in the COMBSPEC checks) once the count is confirmed for this sample.

+++

### 9.2 A wall of spectra

+++

Redshift stretches every wavelength of a galaxy's light by a factor of $1 + z$.
For example, hydrogen emits the H$\alpha$ line at 6563 Å, which we observe at 13,126 Å for a galaxy at $z = 1$ and at 16,408 Å for a galaxy at $z = 1.5$.
Dividing the observed wavelengths by $1 + z$ returns them to the wavelengths the galaxy emitted (the rest frame).

Here we load a few thousand spectra, sort them by redshift, and draw each one as a row of an image, first at the observed wavelengths and then in the rest frame.

```{code-cell} ipython3
wall = sample_spectra.head(2000).sort_values("spe_z")

observed_grid = np.arange(12000, 19000, 10.0)  # Angstrom
rest_grid = np.arange(4000, 10500, 5.0)  # Angstrom


def normalized_spectrum(row):
    """Observed wavelengths and median-normalized flux of the good bins of one spectrum."""
    spectrum = row["spectrum"]
    good = (spectrum["mask"] % 2 == 0) & (spectrum["mask"] < 64)
    wavelength = spectrum["wavelength"][good].to_numpy()
    flux = spectrum["signal"][good].to_numpy()
    if flux.size == 0 or np.median(flux) <= 0:
        return None, None
    return wavelength, flux / np.median(flux)


def resample(wavelength, flux, grid):
    """Flux on a wavelength grid, NaN outside the spectrum's range."""
    return np.interp(grid, wavelength, flux, left=np.nan, right=np.nan)


observed_image, rest_image, wall_z = [], [], []
for _, row in wall.iterrows():
    wavelength, flux = normalized_spectrum(row)
    if wavelength is None:
        continue
    observed_image.append(resample(wavelength, flux, observed_grid))
    rest_image.append(resample(wavelength / (1 + row["spe_z"]), flux, rest_grid))
    wall_z.append(row["spe_z"])
```

```{code-cell} ipython3
fig, axes = plt.subplots(1, 2, figsize=(12, 6))
for ax, image, grid, title in [
    (axes[0], observed_image, observed_grid, "Observed wavelength"),
    (axes[1], rest_image, rest_grid, "Rest-frame wavelength"),
]:
    ax.imshow(
        np.array(image), aspect="auto", origin="lower", vmin=0, vmax=3, cmap="gray_r",
        extent=[grid[0], grid[-1], 0, len(image)],
    )
    ax.set_xlabel(f"{title} (Angstrom)")
    ax.set_title(title)
axes[0].set_ylabel(f"Spectra sorted by redshift ({wall_z[0]:.2f} to {wall_z[-1]:.2f})")
plt.show()
```

At the observed wavelengths (left), H$\alpha$ is a bright streak that moves to longer wavelengths as the redshift increases.
In the rest frame (right), it lines up at 6563 Å in every spectrum, so the spectra can be averaged.

+++

### 9.3 Stacking: one spectrum versus the whole sample

+++

A single spectrum is noisy, so faint emission lines are hidden in the noise.
Averaging many rest-frame spectra (stacking) reduces the noise and reveals lines that no single spectrum shows ([Dobos et al. 2012](https://arxiv.org/abs/1111.1215); [Euclid Collaboration 2025](https://arxiv.org/abs/2509.16120)).

We stack every red grism spectrum of the sample: each spectrum is divided by its median flux (so that bright galaxies do not dominate), shifted to the rest frame, resampled onto a common grid, and averaged.
LSDB runs this on one partition at a time with `map_partitions`, so the spectra are never all in memory at once.

```{code-cell} ipython3
def stack_partition(partition):
    """Sum of normalized rest-frame spectra in one partition, and the number of spectra at each wavelength."""
    flux_sum = np.zeros(rest_grid.size)
    n_spectra = np.zeros(rest_grid.size)
    for _, row in partition.iterrows():
        wavelength, flux = normalized_spectrum(row)
        if wavelength is None:
            continue
        rest_flux = resample(wavelength / (1 + row["spe_z"]), flux, rest_grid)
        covered = ~np.isnan(rest_flux)
        flux_sum[covered] += rest_flux[covered]
        n_spectra[covered] += 1
    return pd.DataFrame({"wavelength": rest_grid, "flux_sum": flux_sum, "n_spectra": n_spectra})


meta = pd.DataFrame({"wavelength": pd.Series(dtype=float), "flux_sum": pd.Series(dtype=float), "n_spectra": pd.Series(dtype=float)})
start = time.perf_counter()
stack = sample_spectra.map_partitions(stack_partition, meta=meta).compute().groupby("wavelength").sum()
print(f"Stacked {len(sample_light):,} spectra in {(time.perf_counter() - start) / 60:.1f} minutes")
```

We mark some of the emission lines in this wavelength range (vacuum rest wavelengths).
Not every spectrum covers every line: H$\beta$ and [O III] are in the red grism only for the higher-redshift part of the sample.

```{code-cell} ipython3
lines = {
    r"H$\beta$": 4862.7,
    "[O III]": 5008.2,
    r"H$\alpha$": 6564.6,
    "[N II]": 6585.3,
    "[S II]": 6718.3,
    "[S III]": 9533.2,
}

single = wall.iloc[len(wall) // 2]
wavelength, flux = normalized_spectrum(single)

fig, axes = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
axes[0].plot(wavelength / (1 + single["spe_z"]), flux, lw=0.7)
axes[0].set_title(f"One galaxy (z = {single['spe_z']:.2f})")
axes[1].plot(stack.index, stack["flux_sum"] / stack["n_spectra"], lw=0.7)
axes[1].set_title(f"Stack of the whole sample (up to {int(stack['n_spectra'].max()):,} spectra at each wavelength)")
for ax in axes:
    for name, line_wavelength in lines.items():
        ax.axvline(line_wavelength, color="gray", ls=":", lw=0.8)
        ax.text(line_wavelength, 1.02, name, transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
    ax.set_ylabel("Normalized flux")
axes[1].set_xlabel("Rest-frame wavelength (Angstrom)")
axes[1].set_xlim(rest_grid[0], rest_grid[-1])
plt.tight_layout()
plt.show()
```

[TODO] Check which lines are visible in the stack but not in the single spectrum, and set the y-axis limits.

[TODO] Optional: stack two groups (for example, bright and faint galaxies) and compare them, as in Dobos et al. (2012).

+++

## References

- Dobos et al. 2012, *A High Resolution Atlas of Composite SDSS Galaxy Spectra*, [arXiv:1111.1215](https://arxiv.org/abs/1111.1215)
- Euclid Collaboration: Le Brun et al. 2026, *Euclid Data Release 1 (DR1): Performance of the redshift measurement and spectroscopic analysis*, [arXiv:2611.17960](https://arxiv.org/abs/2611.17960)
- Euclid Collaboration 2025, *Euclid preparation. Predicting star-forming galaxy scaling relations with the spectral stacking code SpectraPyle*, [arXiv:2509.16120](https://arxiv.org/abs/2509.16120)

## About this notebook

**Updated:** 2026-11-30

**Contact:** [IRSA Helpdesk](https://irsa.ipac.caltech.edu/docs/help_desk.html)
