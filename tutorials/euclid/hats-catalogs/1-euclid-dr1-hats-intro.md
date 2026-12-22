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
  - name: Troy Raen
---

# Euclid DR1 HATS Catalogs: Introduction

+++

This tutorial is an introduction to the content and format of the Euclid DR1 HATS Catalogs, a set of catalogs that IRSA created from the Euclid Data Release 1 (DR1) catalogs and spectra.

+++

## Learning Goals

In this tutorial, we will:

- Learn which Euclid DR1 catalogs are available in HATS format and how they are named and organized.
- Load the schema (column information) of a catalog and find columns of interest.
- Perform basic queries using the Python libraries PyArrow and LSDB.
- Join two catalogs on `object_id`.
- Learn about the Merged Objects catalog of the Deep Survey.
- Load and plot a combined 1D spectrum.

+++

## 1. Introduction

Euclid DR1 contains data from the first year of survey operations, covering approximately 1,900 square degrees of the Euclid Wide Survey, as well as observations of the Euclid Deep Fields, calibration fields, and Performance Verification data.
The DR1 catalogs were derived from Euclid photometry and spectroscopy, taken by the Visible Camera (VIS) and the Near-Infrared Spectrometer and Photometer (NISP), and from photometry taken by other ground-based instruments.
For descriptions of the releases, surveys, data products, and access methods, see the [Euclid Archive User Guide](https://irsa.ipac.caltech.edu/euclid-archive-documentation/).
The release is described in Euclid Collaboration: Aussel et al. (2026) and the surveys it covers in Euclid Collaboration: Tereno et al. (2026); see the [References](#references) section below.

Euclid DR1 catalog data are separated into about 25 merged-mosaic, photo-z, and spectroscopy catalogs, which are further split by survey or processing mode (e.g., deep survey), for a total of 93 individual catalogs.
IRSA is creating various [HATS](https://hats.readthedocs.io/) (Hierarchical Adaptive Tiling Scheme) products and releasing them as they become available.

Currently, IRSA provides 93 HATS catalogs corresponding to individual Euclid DR1 catalogs, plus 1 HATS catalog with DR1 spectra (in two versions; see Section 3.1).
For the Q1 release, IRSA joined most of the individual catalogs together into a single Merged Objects HATS product (see [Euclid Q1 Merged Objects HATS Catalog: Introduction](1-euclid-q1-hats-intro.md)).
For DR1, IRSA is making similar Merged Objects catalogs, starting with the Deep Survey (Section 8).

The catalogs are served from an AWS S3 cloud storage bucket.
Access is free and no credentials are required.

### 1.1 Duplicate object IDs

Most DR1 catalogs have more than one row with the same `object_id`, meaning `object_id` alone usually does not identify a unique row.
There are a few reasons for this, including:

1. Euclid object IDs are constructed from RA and dec coordinates that are truncated such that objects that are very close together on the sky ended up with the same object ID.
2. Most spectroscopy catalogs have, for example, several redshift solutions or several spectral lines per object, each stored in its own row.
3. Euclid DR1 provides red and blue grism spectra, with each spectrum in its own row, and many objects have both.

Things to expect when working with these catalogs:

- Looking up an object by its `object_id` can return more than one row.
  This includes lookups that use a catalog's index table (for example, LSDB's `id_search`), which return every row with that `object_id`.
- It's often not clear how to join two catalogs when either or both contain duplicated `object_id`s. 
  So the user must choose if they want to drop the duplicates, choose one of the possible combinations, accept all possible combinations, or make some other choice.
- When an `object_id` value appears more than once in a given catalog, those rows might belong to different Euclid objects that are close enough on the sky to end up with the same object ID, or they might belong to different measurements for the same Euclid object.
    - Non-spectroscopy catalogs generally keep data for one Euclid object on one row, so duplicates there are likely to be different Euclid objects.
    - However, most spectroscopy catalogs separate one Euclid object into multiple rows (one row per redshift solution, for example), and may also contain different Euclid objects that happen to have the same `object_id`.

+++

## 2. Imports

```{code-cell} ipython3
# # Uncomment the next line to install dependencies if needed.
# %pip install astropy "lsdb>=0.8.1" matplotlib pandas pyarrow s3fs
```

```{code-cell} ipython3
import astropy.units as u  # Angular units
import lsdb  # Cone search with HATS catalogs
import matplotlib.pyplot as plt  # Plot the spectrum
import pyarrow.compute as pc  # Filter the catalog
import pyarrow.dataset  # Load the catalog
import pyarrow.fs  # Simple S3 filesystem pointer
import pyarrow.parquet  # Load the schema
from astropy.coordinates import SkyCoord  # Distances from the target position
```

## 3. Available Catalogs

+++

The HATS catalogs currently available are from the Deep Survey, Deep Mode, Deep Visits, Deep, Wide Survey, Wide Mode, and Wide tables, plus the 1D combined spectra.
The original data products were produced by four Euclid processing functions: MER (multi-wavelength mosaics on common spatial and pixel scales), PHZ (photometric redshifts), SPE (spectroscopy), and SIR (NISP spectra).
For details, see [Data Products](https://irsa.ipac.caltech.edu/euclid-archive-documentation/data-products/) in the Euclid Archive User Guide.

The suffix in each catalog name is the suffix of the original Euclid table, and the suffixes differ between processing functions:

- MER: `_deep_survey`, `_deep_mode`, `_deep_visits`, `_wide_survey`, and `_wide_mode`
- PHZ: `_deep_survey`, `_deep_mode`, `_deep_visits`, and `_wide`
- SPE: `_deep`, `_deep_visits`, `_wide_survey`, and `_wide`

For what each survey and suffix means, see the [Euclid Archive User Guide](https://irsa.ipac.caltech.edu/euclid-archive-documentation/).

The tables below list each catalog and its number of rows.
"Not in DR1" means Euclid DR1 does not contain that table.

### 3.1 SIR combined 1D spectra
Original schema: [SIR combined spectra data product](https://euclid.esac.esa.int/dr/dr1/dpdd/sirdpd/dpcards/sir_combinedspectra.html)

| Table | Rows |
|---|---|
| `sir_combined_spectra_v2` | 309,078,775 |
| `sir_combined_spectra` | 309,078,775 |

`sir_combined_spectra_v2` is a new version of `sir_combined_spectra`, with the same spectra.
Version 1 remains available; we recommend version 2 for new work, and use it in this tutorial.
Version 2 differs from version 1 in three ways:

- The units of `signal` and `var` in the column metadata include the factors $10^{-16}$ and $10^{-32}$ by which the values are scaled, following the original schema (Section 7).
- Two new columns, `access_url` and `hdu`, locate each spectrum in its original FITS file (Section 7).
- Every column has a Unified Content Descriptor (UCD) in its metadata.

`sir_combined_spectra_v2` contains the combined 1D spectra, with one row per spectrum.
An object can have more than one spectrum, so it can appear in more than one row.
For example, an object can have both a red grism spectrum and a blue grism spectrum, which are identified by the column `lrange` (values `RGS` and `BGS`).
An object can also have more than one spectrum with the same `lrange`, so `object_id` and `lrange` together do not uniquely identify a row.
The spectrum itself is stored in a single nested column, `spectrum`.

### 3.2 MER catalogs
Original schemas: [MER final catalog data product](https://euclid.esac.esa.int/dr/dr1/dpdd/merdpd/dpcards/mer_finalcatalog.html)

| Table | `_deep_survey` | `_deep_mode` | `_deep_visits` | `_wide_survey` | `_wide_mode` |
|---|---|---|---|---|---|
| `mer_catalogue` | 51,820,952 | 4,719,299 | 252,948,682 | 888,152,165 | 58,488,372 |
| `mer_morphology` | 51,820,952 | 4,719,299 | 252,948,682 | 888,152,165 | 58,488,372 |
| `mer_cutouts` | 51,820,952 | 4,719,299 | 252,948,682 | 888,152,165 | 58,488,372 |
| `mer_catalogue_<suffix>_photometry` | 26,008,743 | 3,493,331 | Not in DR1 | Not in DR1 | Not in DR1 |

For the photometry catalogs, the suffix goes before `_photometry` (for example, `mer_catalogue_deep_survey_photometry`).

### 3.3 PHZ catalogs

Original schemas: [PHZ output catalog data product](https://euclid.esac.esa.int/dr/dr1/dpdd/phzdpd/dpcards/phz_phzpfoutputcatalog.html) (`phz_photo_z`, `phz_galaxy_sed`, `phz_star_sed`) and [PHZ output for L3 data product](https://euclid.esac.esa.int/dr/dr1/dpdd/phzdpd/dpcards/phz_phzpfoutputforl3.html) (the other PHZ catalogs)

| Table | `_deep_survey` | `_deep_mode` | `_deep_visits` | `_wide` |
|---|---|---|---|---|
| `phz_photo_z` | 51,550,740 | 37,975,552 | 246,130,852 | 847,313,811 |
| `phz_classification` | 51,550,740 | 37,975,552 | 246,130,852 | 847,313,811 |
| `phz_physical_parameters` | 51,550,740 | 37,975,552 | 246,130,852 | 847,313,811 |
| `phz_nir_physical_parameters` | 6,415,078 | 5,334,167 | 57,495,611 | 187,662,926 |
| `phz_qso_physical_parameters` | 6,154,637 | 5,586,623 | 32,975,535 | 116,564,738 |
| `phz_star_template` | 7,275,888 | 8,040,478 | 65,106,894 | 189,466,498 |
| `phz_galaxy_sed` | Not in DR1 | Not in DR1 | 246,045,322 | 846,826,349 |
| `phz_star_sed` | Not in DR1 | Not in DR1 | 4,056,084 | 12,275,216 |

### 3.4 SPE catalogs

Original schemas: [SPE output catalog data product](https://euclid.esac.esa.int/dr/dr1/dpdd/spedpd/dpcards/spe_spepfoutputcatalog.html)

| Table | `_deep` | `_deep_visits` | `_wide_survey` | `_wide` |
|---|---|---|---|---|
| `spectro_z_spe_quality` | 51,930,919 | 205,236,786 | 875,837,267 | 933,172,778 |
| `spectro_z_spe_classification` | 7,456,278 | 36,646,251 | 161,471,115 | 171,046,741 |
| `spectro_z_spe_galaxy_candidates` | 36,910,593 | 181,608,037 | 800,614,053 | 848,016,459 |
| `spectro_z_spe_star_candidates` | 13,622,726 | 63,198,099 | 277,528,395 | 293,737,969 |
| `spectro_z_spe_qso_candidates` | 36,063,712 | 167,028,816 | 735,013,630 | 778,703,735 |
| `spectro_line_features_spe_line_features` | 943,908,942 | 2,164,255,335 | 9,524,030,381 | 10,275,874,115 |
| `spectro_line_features_spe_atomic_indices` | 402,756,480 | 740,172,564 | 3,033,760,428 | 3,329,048,376 |
| `spectro_line_features_spe_molecular_indices` | 67,126,080 | 123,362,094 | 505,626,738 | 554,841,396 |
| `spectro_line_features_spe_continuum_features` | 22,375,360 | 41,120,698 | 168,542,246 | 184,947,132 |
| `spectro_model_spe_galaxy_models` | 36,936,097 | 181,608,037 | 800,701,396 | 848,103,802 |
| `spectro_model_spe_star_models` | 13,629,798 | 63,198,099 | 277,559,167 | 293,768,741 |
| `spectro_model_spe_qso_models` | 36,082,862 | 167,028,816 | 735,094,834 | 778,784,939 |

Unlike the MER and PHZ catalogs, most SPE catalogs contain multiple rows per object (identified by column `object_id`).
For example, the galaxy redshift candidate tables contain several redshift estimates per object, ranked by the column `spe_rank` (0 = best candidate).

+++

### 3.5 Catalog paths

Each catalog is stored in its own HATS collection.
A collection contains the catalog itself, plus ancillary data that some libraries (such as LSDB) use to make queries faster: a margin cache and an index table on `object_id`.
The collection for a catalog is at `hats/reformatted_catalogs/<catalog>/` and the catalog inside it is named `euclid_dr1_reformatted_catalogs_<catalog>-hats`.

The collections can be browsed [here](https://nasa-irsa-euclid-dr1.s3.us-east-1.amazonaws.com/index.html#contributed/dr1/hats/reformatted_catalogs/).

In the rest of this tutorial we use the MER catalog for the Deep Survey, `mer_catalogue_deep_survey`.

```{code-cell} ipython3
# AWS S3 paths.
s3_bucket = "nasa-irsa-euclid-dr1"
collection_prefix = "contributed/dr1/hats/reformatted_catalogs/mer_catalogue_deep_survey"
catalog_name = "euclid_dr1_reformatted_catalogs_mer_catalogue_deep_survey-hats"

collection_path = f"{s3_bucket}/{collection_prefix}"
dataset_path = f"{collection_path}/{catalog_name}/dataset"
schema_path = f"{dataset_path}/_common_metadata"

# S3 pointer. Use `anonymous=True` to access without credentials.
s3 = pyarrow.fs.S3FileSystem(anonymous=True)
```

## 4. Column Names and Added Columns

+++

First we'll load the Parquet schema (column information) of the catalog.
The Parquet schema is accessible from a few locations, all of which include the column names and types.
Here, we load it from the `_common_metadata` file because it also includes the column units and descriptions.

```{code-cell} ipython3
# Load the Parquet schema.
schema = pyarrow.parquet.read_schema(schema_path, filesystem=s3)

print(f"{len(schema)} columns in the {catalog_name} catalog")
```

The original tables' column names are mostly in all caps.
In the HATS catalogs and the catalogs available through IRSA's TAP service, all column names have been lower-cased.
In addition, the characters `-`, `.`, `(`, and `)` have been replaced with an underscore.
An example that includes both transformations is: `E(B-V)` -> `e_b_v_`.
Unlike the Q1 Merged Objects catalog, the table name is not prepended to the column names.

In the MER catalogs, three columns were renamed to match other IRSA services:

- `ra` : 'RIGHT_ASCENSION'
- `dec` : 'DECLINATION'
- `tileid` : 'TILE_INDEX', the ID of the Euclid tile the object was detected in.

Two columns were added to every catalog.
They contain the object's coordinates, calculated from its `object_id` following the [MER catalog description](https://euclid.esac.esa.int/dr/dr1/dpdd/merdpd/dpcards/mer_finalcatalog.html).
They were used to partition the catalogs spatially, including the PHZ and SPE catalogs that don't have RA and Dec columns of their own.

- `ra_from_object_id` : RA coordinate (degrees) calculated from `object_id`.
- `dec_from_object_id` : Dec coordinate (degrees) calculated from `object_id`.

**HEALPix columns:**

These HEALPix indexes correspond to the `ra_from_object_id` and `dec_from_object_id` coordinates.
They are useful for spatial queries.

- `_healpix_9` : HEALPix order 9 pixel index.
  Order 9 pixels have a resolution (square root of area) of ~400 arcseconds or ~0.1 degrees.
- `_healpix_19` : HEALPix order 19 pixel index.
  Order 19 pixels have a resolution of ~0.4 arcseconds.
- `_healpix_29` : HEALPix order 29 pixel index.
  Order 29 pixels have a resolution of ~4e-4 arcseconds.

The HEALPix columns and the added coordinate columns appear first:

```{code-cell} ipython3
schema.names[:5]
```

**HATS columns:**

These are the HATS partitioning columns.
They appear in the Parquet file names but are not included inside the files.
However, PyArrow automatically makes them available as regular columns when the dataset is loaded as demonstrated in this tutorial.

- `Norder` : (hats column) HEALPix order at which the data is partitioned.
- `Npix` : (hats column) HEALPix pixel index at order Norder.
- `Dir` : (hats column) Integer equal to 10_000 * floor[Npix / 10_000].

The HATS columns appear at the end:

```{code-cell} ipython3
schema.names[-3:]
```

### 4.1 Find columns of interest

```{code-cell} ipython3
# Access the data type using the `field` method.
schema.field("flux_y_2fwhm_aper")
```

```{code-cell} ipython3
# The column metadata includes unit and description.
# Parquet metadata is always stored as bytestrings, which are denoted by a leading 'b'.
schema.field("flux_y_2fwhm_aper").metadata
```

Euclid DR1 offers many flux measurements, both from Euclid detections and from external ground-based surveys (Euclid Collaboration: Corcho-Caballero et al. 2026).
Flux column names start with "flux_", and columns associated with external surveys include "ext" in the name.

```{code-cell} ipython3
# Find all flux columns.
flux_columns = [name for name in schema.names if name.startswith("flux_")]
print(f"{len(flux_columns)} flux columns. First four are:")
flux_columns[:4]
```

```{code-cell} ipython3
external_flux_columns = [name for name in flux_columns if "ext" in name]
print(f"{len(external_flux_columns)} flux columns from external surveys. First four are:")
external_flux_columns[:4]
```

## 5. Basic Query with PyArrow

To demonstrate a basic query, we'll search for bright, point-like objects detected in the VIS mosaic.
The columns used in this query are described in more detail in [Euclid Q1 Merged Objects HATS Catalog: Magnitudes](4-euclid-q1-hats-magnitudes.md).
PyArrow dataset filters are described at [Filtering by Expressions](https://arrow.apache.org/docs/python/compute.html#filtering-by-expressions), and the list of available functions is at [Compute Functions](https://arrow.apache.org/docs/python/api/compute.html).

```{code-cell} ipython3
dataset = pyarrow.dataset.dataset(dataset_path, partitioning="hive", filesystem=s3, schema=schema)

columns = ["object_id", "ra", "dec", "flux_vis_psf", "point_like_prob"]
bright_point_sources = (
    (pc.field("vis_det") == 1)  # detected in the VIS mosaic
    & (pc.field("spurious_flag") == 0)  # not flagged as spurious
    & (pc.field("point_like_prob") > 0.99)  # point-like
    & (pc.field("flux_vis_psf") > 1_000)  # brighter than 1 mJy in VIS
)

bright_objects = dataset.to_table(columns=columns, filter=bright_point_sources).to_pandas()
bright_objects
```

## 6. Cone Search with LSDB

[LSDB](https://docs.lsdb.io/) is a Python library built for HATS catalogs.
It is especially good for spatial searches and cross matches.
We can pass it the collection path and it will find the catalog inside it and use the ancillary data (such as the margin cache) when needed.
We prefix the path with `s3://` to indicate that it is an S3 path.

LSDB loads data lazily.
Here we open the catalog with only the columns we need and set up a cone search with a 2 arcminute radius around the planetary nebula NGC 6543, which is in the Euclid Deep Field North.

```{code-cell} ipython3
mer_deep = lsdb.open_catalog(
    f"s3://{collection_path}",
    columns=["object_id", "ra", "dec", "flux_vis_psf", "point_like_prob"],
)

ngc6543_ra, ngc6543_dec = 269.6394799, 66.6329765  # degrees
ngc6543_cone = mer_deep.cone_search(ra=ngc6543_ra, dec=ngc6543_dec, radius_arcsec=120)
ngc6543_cone
```

The cone search is not run until we call `compute()`, which loads the result into a NestedFrame (a pandas DataFrame with support for nested columns).
LSDB always loads the columns that the catalog was partitioned on, so `ra_from_object_id` and `dec_from_object_id` are included even though we didn't ask for them.
The cone search uses these columns.

```{code-cell} ipython3
ngc6543_objects = ngc6543_cone.compute()
ngc6543_objects
```

### 6.1 Join with another catalog

The individual catalogs share the column `object_id`, so we can join them to combine their columns.
Here we add the photometric redshifts of the objects in the cone, from `phz_photo_z_deep_survey`.

```{code-cell} ipython3
photoz_collection_path = f"{s3_bucket}/contributed/dr1/hats/reformatted_catalogs/phz_photo_z_deep_survey"
photoz_deep = lsdb.open_catalog(
    f"s3://{photoz_collection_path}",
    columns=["object_id", "phz_median", "phz_classification"],
)
```

We apply the same cone search to the photo-z catalog, so that LSDB reads only its files near NGC 6543, and join the two catalogs on `object_id`.
Both catalogs have the columns `object_id`, `ra_from_object_id`, and `dec_from_object_id`, so we add the suffix `_phz` to the photo-z catalog's copies.
The join keeps only the objects that are in both catalogs.

```{code-cell} ipython3
ngc6543_photoz = ngc6543_cone.join(
    photoz_deep.cone_search(ra=ngc6543_ra, dec=ngc6543_dec, radius_arcsec=120),
    left_on="object_id",
    right_on="object_id",
    suffixes=("", "_phz"),
    suffix_method="overlapping_columns",
)
ngc6543_photoz.compute()
```

The MER and PHZ catalogs almost always have one row per `object_id`, so the join gives about one row per object.
Most SPE catalogs have several rows per object, for example one per redshift solution, or one per line in the line features catalog, so a join with them gives several rows per object.
To keep fewer, filter the SPE catalog first, for example on `spe_rank == 0` for the best redshift solution (see Section 1.1).

## 7. Load and Plot a Spectrum

`sir_combined_spectra_v2` contains the combined 1D NISP spectra (Section 3.1).
Here we find the spectra of EX Dra, an eclipsing cataclysmic variable in the Euclid Deep Field North, with a cone search of 1 arcsecond around its position.

```{code-cell} ipython3
# TODO(v2): sir_combined_spectra_v2 is not on S3 yet; run this section once it is released.
spectra_collection_path = f"{s3_bucket}/contributed/dr1/hats/reformatted_catalogs/sir_combined_spectra_v2"
spectra_catalog = lsdb.open_catalog(
    f"s3://{spectra_collection_path}",
    columns=["object_id", "tileid", "lrange", "n_dith", "access_url", "hdu", "spectrum"],
)

exdra = SkyCoord(ra=271.05936903 * u.deg, dec=67.90340938 * u.deg)
exdra_spectra = spectra_catalog.cone_search(ra=exdra.ra.deg, dec=exdra.dec.deg, radius_arcsec=1).compute()
exdra_spectra[["object_id", "tileid", "lrange", "n_dith"]]
```

Each row is one spectrum, so the same `object_id` can appear more than once (see Section 1.1), for example once for the red grism (`RGS`) and once for the blue grism (`BGS`).
The cone search also returns several `object_id`s within a fraction of an arcsecond of each other, from two Euclid tiles.
The column `n_dith` is the number of exposures (dithers) combined into each spectrum, so we keep the spectra of the object observed with the most dithers, choosing the one nearest EX Dra's position if more than one has the same number.

```{code-cell} ipython3
spectra_coords = SkyCoord(
    ra=exdra_spectra["ra_from_object_id"].to_numpy() * u.deg, dec=exdra_spectra["dec_from_object_id"].to_numpy() * u.deg
)
offset_arcsec = exdra.separation(spectra_coords).arcsec
best = exdra_spectra.assign(offset_arcsec=offset_arcsec).sort_values(["n_dith", "offset_arcsec"], ascending=[False, True])
exdra_object = exdra_spectra[exdra_spectra["object_id"] == best["object_id"].iloc[0]]
exdra_object[["object_id", "tileid", "lrange", "n_dith"]]
```

The HATS catalog holds the combined spectrum of each object, but the original FITS files also hold the spectra from the individual dithers.
The columns `access_url` and `hdu` give the FITS file that each spectrum comes from and the HDU where its combined spectrum is.
The spectra from the individual dithers are in the HDUs immediately following that one; see the [SIR combined spectra data product](https://euclid.esac.esa.int/dr/dr1/dpdd/sirdpd/dpcards/sir_combinedspectra.html) for the layout of the file.

```{code-cell} ipython3
exdra_object[["lrange", "access_url", "hdu"]]
```

LSDB returns query results as a [nested-pandas](https://nested-pandas.readthedocs.io/) NestedFrame, and `spectrum` is a nested column.
Nested-pandas provides methods for querying and operating on nested columns without unpacking them; see its documentation for details.
In each row, `spectrum` holds a small table with one row per wavelength bin and these columns:

- `wavelength` : wavelength (Angstrom)
- `signal` : flux, in units of $10^{-16}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$
- `var` : variance of the flux, in units of $10^{-32}$ erg$^2$ s$^{-2}$ cm$^{-4}$ Å$^{-2}$
- `mask` : pixel mask
- `quality` : pixel quality flag
- `ndith` : number of spectra used in the combination

```{code-cell} ipython3
# The spectrum in the first row, as a pandas DataFrame.
exdra_object.iloc[0]["spectrum"]
```

Following the [Euclid Q1 1D spectra tutorial](../3_Euclid_intro_1D_spectra.md), we don't use wavelength bins with an odd `mask` value or a `mask` value of 64 or more.
Those bins are left as gaps in the plot.

The `signal` values are stored scaled, as in the original FITS files, and the unit in the column metadata includes the scale factor (`10**-16 erg/s/cm2/Angstrom`).
In version 1 of the catalog, the unit metadata (`erg/s/cm2/Angstrom`) is missing this factor.
We multiply by the factor to plot the flux in erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$.

```{code-cell} ipython3
# signal is stored in units of 1e-16 erg/s/cm2/Angstrom (the original FITS files' FSCALE keyword).
FSCALE = 1e-16

fig, ax = plt.subplots(figsize=(10, 4))
for _, row in exdra_object.iterrows():
    spectrum = row["spectrum"]
    bad = (spectrum["mask"] % 2 == 1) | (spectrum["mask"] >= 64)
    flux = spectrum["signal"] * FSCALE
    ax.plot(spectrum["wavelength"] / 1e4, flux.where(~bad), label=f"{row['lrange']} (n_dith {row['n_dith']})")

ax.set_xlabel("Wavelength (micron)")
ax.set_ylabel("Flux (erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)")
ax.set_title("EX Dra")
ax.legend()
plt.show()
```

To get the spectra of many objects at once, see [Euclid DR1 HATS Catalogs: Bulk Access to 1D Spectra](2-euclid-dr1-hats-bulk-spectra.md).

## 8. Merged Objects Catalog: Deep Survey

So far, each kind of information has been in its own catalog: positions and fluxes in the MER catalogs, photometric redshifts in the PHZ catalogs, spectroscopic redshifts and line measurements in the SPE catalogs, and spectra in `sir_combined_spectra_v2`.
To use them together, we have to open each catalog, decide which of an object's rows to keep (Section 1.1), and join the catalogs on `object_id` (Section 6.1), one catalog at a time.

To make this easier, IRSA joined the individual Deep Survey catalogs into a single catalog, the Deep Survey Merged Objects catalog, with one row per object of `mer_catalogue_deep_survey` (51,820,952 rows).
With it, we can select objects by their photometry, photometric redshifts, and spectroscopic measurements together, and get their spectra, in a single query.

It contains the columns of these Deep Survey catalogs:

| Processing function | Catalogs |
|---|---|
| MER | `mer_catalogue_deep_survey`, `mer_catalogue_deep_survey_photometry`, `mer_morphology_deep_survey`, `mer_cutouts_deep_survey` |
| PHZ | `phz_photo_z_deep_survey`, `phz_classification_deep_survey`, `phz_physical_parameters_deep_survey`, `phz_nir_physical_parameters_deep_survey`, `phz_qso_physical_parameters_deep_survey`, `phz_star_template_deep_survey` |
| SPE | `spectro_z_spe_quality_deep`, `spectro_z_spe_classification_deep`, the galaxy, star, and QSO candidates and models, the line features, the atomic and molecular indices, and the continuum features (all `_deep`) |
| SIR | `sir_combined_spectra_v2`, for the objects in the Deep Survey |

To keep one row per object, rows that are separate in the individual catalogs become separate columns:

- From the SPE catalogs with several redshift solutions per object, only the best solution (`spe_rank` 0) is kept.
- Spectral lines have one set of columns for each line and grism (blue, red, or both combined), for 11 lines: H$\alpha$, Ly$\alpha$, [O II] 3727, H$\beta$, [O III] 5008, [N II] 6585, [S II] 6718, [S III] 9068, [S III] 9530, Pa$\gamma$, and Pa$\beta$.
  The atomic and molecular indices and the continuum features have one set of columns for each index or feature.
- The spectra are in two columns, one for the blue grism spectrum and one for the red grism spectrum, and another column gives the grisms the object has a spectrum for.
- An object that is not in one of the individual catalogs has empty (null) values in that catalog's columns.

For an example, Section 8 of [Euclid DR1 HATS Catalogs: Bulk Access to 1D Spectra](2-euclid-dr1-hats-bulk-spectra.md) selects galaxies from this catalog by their redshift and H$\alpha$ line, gets their spectra, and stacks them.

TODO(merged): S3 path of the collection, catalog name, and a short example of its column names, once the catalog is released.

IRSA will add Merged Objects catalogs for the other DR1 surveys incrementally, as they become available.

## References

- Euclid Collaboration: Aussel et al. 2026, *Euclid Data Release 1 (DR1): Data release overview*, [arXiv:2611.16510](https://arxiv.org/abs/2611.16510)
- Euclid Collaboration: Tereno et al. 2026, *Euclid Data Release 1 (DR1): The Euclid surveys at DR1*, [arXiv:2611.17040](https://arxiv.org/abs/2611.17040)
- Euclid Collaboration: Corcho-Caballero et al. 2026, *Euclid Data Release 1 (DR1): Colouring Euclid with external ground-based imaging data*, [arXiv:2611.16533](https://arxiv.org/abs/2611.16533)

## About this notebook

**Updated:** 2026-12-22

**Contact:** [IRSA Helpdesk](https://irsa.ipac.caltech.edu/docs/help_desk.html)