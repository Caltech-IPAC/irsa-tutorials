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

## Learning Goals

By the end of this tutorial, you will:

- know how to get the spectra of thousands to millions of Euclid DR1 objects in one query;
- know how to start from catalog values, a list of positions, a list of object IDs, or a region of the sky;
- know how long these queries take and how much disk space they use;
- stack thousands of spectra to reveal faint emission lines.

+++

## 1. Introduction

Euclid Data Release 1 (DR1) provides more than 170 million validated 1D spectra from the Near-Infrared Spectrometer and Photometer (NISP), taken with its red grism and its blue grism ([Euclid Collaboration: Fumana et al. 2026](https://arxiv.org/abs/2611.17305)).
Many science cases need the spectra of a large number of objects at once, for example to stack them, to train machine-learning models, or to study a published list of objects.

Getting many spectra from the original data products is difficult:
the spectra are packed into FITS (Flexible Image Transport System) files with one spectrum per extension and many spectra per file, and the services that return individual spectra are limited to about 1,000 spectra per query.

[TODO] Check the 1,000-spectra limit for the DR1 services (it was reported for Q1).

IRSA provides the Euclid DR1 combined 1D spectra as a HATS catalog, `sir_combined_spectra`, with one spectrum per row.
HATS (Hierarchical Adaptive Tiling Scheme) is a format that splits a catalog into Parquet files by position on the sky.
The Euclid DR1 HATS catalogs are stored in the cloud, on Amazon Web Services (AWS) S3, and can be read in parallel with the Python library LSDB (Large Survey DataBase).
Getting many spectra is therefore a catalog query, and the spectra can be joined to the other DR1 catalogs on `object_id`.
For an introduction to the catalogs and the `spectrum` column, see the [Euclid DR1 HATS Catalogs introduction](1-euclid-dr1-hats-intro.md).
This notebook uses only IRSA data, because IRSA is the NASA archive for Euclid.

How we select the spectra depends on what we start from.
This notebook covers four cases, each with a science case from a Euclid DR1 paper:

| Case | Starting point | Science case | Section |
|---|---|---|---|
| 1 | Catalog values only | The high-quality galaxy sample of Euclid Collaboration: Le Brun et al. (2026), in the Deep Survey and the Wide Survey | 4, 5 |
| 2 | A list of positions | The strong lens candidates of Euclid Collaboration: Lines et al. (2026) | 6 |
| 3 | A list of object IDs | The same lens candidates, by their Euclid object ID | 7 |
| 4 | A region of the sky | All spectra in a large region | 8 |

In Section 9, we use the spectra from Section 4 to make a stacked spectrum like Figure 4 of Euclid Collaboration: Le Brun et al. (2026).

+++

### 1.1 Duplicate Object IDs

As described in the introduction tutorial, `object_id` alone usually does not identify a unique row.
In `sir_combined_spectra`, an object can have a red grism spectrum (`lrange` = `RGS`), a blue grism spectrum (`BGS`), or both, and can have more than one spectrum with the same `lrange`.
The methods in Sections 4, 5, 7, and 8 return every spectrum of each selected object.
The cross match in Section 6 is different: it returns the spectra of all objects near each position, up to a maximum number per position.

+++

### 1.2 Runtime

Several cells in this notebook read large parts of the catalogs, and can take several minutes to run.
They are marked in the text above them, with the time they took on Fornax.
This notebook also saves catalogs of spectra to local disk, up to [TODO] GB in total.

[TODO] Give the Fornax server size used for the timings.

+++

## 2. Imports

```{code-cell} ipython3
# # Uncomment the next line to install dependencies if needed.
# %pip install "lsdb>=0.8.1" "dask[distributed]" matplotlib numpy pandas s3fs
```

```{code-cell} ipython3
import io  # Read the lens catalog from Zenodo
import logging
import os  # Number of CPUs for the Dask workers
import urllib.request  # Download the lens catalog from Zenodo
import zipfile  # Read the lens catalog from Zenodo
from pathlib import Path  # Size of the saved catalogs

import lsdb  # Query HATS catalogs
import matplotlib.pyplot as plt  # Plot spectra
import numpy as np  # Stack spectra
import pandas as pd  # Read the lens catalog
from dask.distributed import Client  # Run LSDB queries in parallel
from distributed.system import MEMORY_LIMIT  # Memory available to the Dask workers
from IPython.display import HTML, display
```

We use a color-blind friendly color cycle for all the plots in this notebook.

```{code-cell} ipython3
plt.style.use("tableau-colorblind10")
```

## 3. Catalog Paths and Helper Functions

+++

Each Euclid DR1 HATS catalog is stored in its own collection on AWS S3.
The function below returns the path of a collection, and we open the spectra catalog with only the columns we need.

```{code-cell} ipython3
s3_bucket = "nasa-irsa-euclid-dr1"
collections_prefix = "contributed/dr1/hats/reformatted_catalogs"


def collection_uri(catalog):
    """S3 URI of the HATS collection for a Euclid DR1 catalog."""
    return f"s3://{s3_bucket}/{collections_prefix}/{catalog}"


spectra_catalog = lsdb.open_catalog(
    collection_uri("sir_combined_spectra"), columns=["object_id", "lrange", "spectrum"]
)
```

The helper functions below do four things:

- Join two catalogs on `object_id`. LSDB adds a suffix to the names of the columns that are in both catalogs (here, `object_id` and the position columns); we add it only to the second catalog's columns.
- Keep one row per object.
- Load a query result into memory, or save it to a local HATS catalog, using a Dask client to run the work in parallel on a few workers, with the memory of the machine shared between them. A link to the Dask dashboard, where you can follow the progress, is printed when the client starts.
- Find the usable wavelength bins of a spectrum.
  The `mask` column of a spectrum is a set of quality flags for each bin.
  As in the [Euclid DR1 SIR 1D spectra tutorial](../3_Euclid_intro_1D_spectra.md), we consider a bin unusable if its `mask` value is odd (flag `NOT_USE`: invalid flux) or is 64 or more (flag `ABS_FLUX`: suspicious flux calibration); the other flags are warnings.
- Report the size of a saved catalog on disk.

Click on the cell to expand it.

```{code-cell} ipython3
---
jupyter:
  source_hidden: true
tags: [hide-cell]
---
# Hide the harmless error that the Dask dashboard prints when it closes while open in a browser.
logging.getLogger("tornado.application").setLevel(logging.CRITICAL)


def join_on_object_id(left, right, suffix):
    """Join two catalogs on object_id, adding `suffix` to overlapping right-catalog columns."""
    return left.join(
        right,
        left_on="object_id",
        right_on="object_id",
        suffixes=("", suffix),
        suffix_method="overlapping_columns",
    )


def one_row_per_object(catalog):
    """Keep the first row of each object_id. All rows of an object_id are in the same partition."""
    return catalog.map_partitions(lambda partition: partition.drop_duplicates("object_id"))


def dask_client(catalog, max_workers=2):
    """A Dask client with a few single-threaded workers, sharing the memory equally."""
    n_workers = min(max_workers, os.cpu_count(), catalog.npartitions + 1)
    # Split all the available memory between the workers. With memory_limit="auto", each worker
    # would only get the share of the memory that matches its share of the CPUs.
    memory_limit = MEMORY_LIMIT // n_workers
    client = Client(n_workers=n_workers, threads_per_worker=1, memory_limit=memory_limit)
    # On Fornax the link is relative to the Fornax address; as an HTML link, the browser completes it.
    link = f'<a href="{client.dashboard_link}" target="_blank">Dask dashboard</a>'
    display(HTML(f"Monitor progress in the {link}."))
    return client


def load(catalog):
    """Load a catalog query into memory."""
    with dask_client(catalog):
        return catalog.compute()


def save(catalog, path):
    """Save a catalog query to a local HATS catalog."""
    with dask_client(catalog):
        catalog.write_catalog(path, overwrite=True)


def good_bins(spectrum):
    """True for usable bins: flags NOT_USE (odd mask) and ABS_FLUX (mask >= 64) not set."""
    return (spectrum["mask"] % 2 == 0) & (spectrum["mask"] < 64)


def disk_size_gb(path):
    """Total size of the files in a directory, in GB."""
    return sum(file.stat().st_size for file in Path(path).rglob("*") if file.is_file()) / 1e9
```

## 4. Case 1: Select by Catalog Values (Deep Survey)

+++

When we don't start with positions or object IDs, but only know what kind of objects we want, we filter the DR1 catalogs on their columns and then join the objects that pass to their spectra.

As an example, we select the high-quality galaxy sample of [Euclid Collaboration: Le Brun et al. (2026)](https://arxiv.org/abs/2611.17960), Sect. 4.3: 76,002 galaxies in the Euclid Deep Field North (EDF-N), which the paper uses to evaluate the performance of the redshift measurement.
The paper uses EDF-N because, with seven red grism and three blue grism visits, it has the most complete spectral coverage of the three Euclid Deep Fields.

### 4.1 The Selection Criteria

Each criterion is a filter (a "cut") on a column of one of the DR1 catalogs.
The catalogs come from three Euclid processing functions: MER (multi-wavelength mosaics and the catalog of the objects detected in them), SPE (spectroscopic measurements, such as redshifts and emission lines), and SIR (the NISP spectra).
The table below lists the criteria of Sect. 4.3 of the paper, with the paper's reason for each.
The two criteria marked "this notebook" are not stated in Sect. 4.3; they are how we implement the paper's selection.

| Catalog | Criterion | Reason |
|---|---|---|
| `spectro_z_spe_quality_deep` | `spe_n_dith_med >= 15`, `spe_npix >= 800` | "To ensure complete spectra built from a sufficient number of individual visits" |
| `mer_catalogue_deep_survey` | `point_like_prob < 0.05`, `spurious_prob < 0.5`, `kron_radius < 50` | Criteria of the Galaxy Clustering Science Working Group, to exclude point-like objects (mainly stars), large objects ("for which the redshift is unlikely to be actually greater than 0.85"), and objects "whose reality is uncertain". `kron_radius` is in pixels ([MER catalog description](https://euclid.esac.esa.int/dr/dr1/dpdd/merdpd/dpcards/mer_finalcatalog.html)). |
| `spectro_z_spe_galaxy_candidates_deep` | `spe_rank == 0` (this notebook) | The pipeline's best redshift solution for each galaxy, as in the paper's example query (Appendix C) |
| | `0.85 <= spe_z <= 1.85` | "To ensure that the H$\alpha$ line is detected in the RGS [red grism] spectrum" |
| | `spe_z_prob > 0.94`, `spe_z_rel > 0.05` | "To further improve the results"; excluding small values of `spe_z_rel` "allows the exclusion of a small fraction of wrong redshifts without losing the correct ones" |
| `spectro_line_features_spe_line_features_deep` | H$\alpha$ line, `spe_rank == 0` (this notebook) | The H$\alpha$ measurement for the same (best) redshift solution |
| | `spe_line_flux_gf > 1.5e-16` | An H$\alpha$ flux above $1.5 \times 10^{-16}$ erg s$^{-1}$ cm$^{-2}$, "to ensure completeness at the level of $2 \times 10^{-16}$" |
| | `spe_line_snr_gf > 0` | To discard "low-quality flux measurements" |
| | Last digit of `spe_line_qual_gf` is 2 or 3 | "Measurements made on either the RGS or combined between the two grisms" |

The lines catalog has one row per line, redshift solution, and grism.
The quality flag `spe_line_qual_gf` has three digits, defined in Appendix D of the paper: the first gives the fitting method, the second the quality of the measurement, and the last the grism (1: blue, 2: red, 3: both combined).
The paper selects on the grism and on `spe_line_snr_gf > 0`, not on the quality digit; see the [Euclid DR1 SPE tutorial](../5_Euclid_intro_SPE_catalog.md) for more on this flag.

[TODO] Test whether also requiring a good second digit (1 or 5) brings the number of galaxies closer to the paper's.

+++

### 4.2 Open the Catalogs with the Criteria

We pass the criteria to `lsdb.open_catalog` as `filters`, a list of `[column, operator, value]` conditions that must all be true.
LSDB then applies them while it reads the Parquet files, so it reads and keeps only the rows that pass, instead of loading every row and filtering afterwards.
We also read only the part of the sky around EDF-N, with a cone of 3 degrees around its center, which covers almost all of the field.
The center comes from Table 1 of the [Euclid archive user guide at IRSA (PDF, 0.3 MB)](https://irsa.ipac.caltech.edu/data/Euclid/docs/euclid_archive_at_irsa_user_guide.pdf), as in the [IRSA HATS catalogs with LSDB tutorial](../../techniques-and-tools/irsa-hats-with-lsdb.md).

```{code-cell} ipython3
# EDF-N: center 17h58m55.9s +66d01m03.7s, and a radius that covers almost all of the field.
edfn_ra, edfn_dec = 269.732917, 66.017694  # degrees
edfn = lsdb.ConeSearch(ra=edfn_ra, dec=edfn_dec, radius_arcsec=3 * 3600)

# Spectrum quality: many exposures, few missing pixels.
quality = lsdb.open_catalog(
    collection_uri("spectro_z_spe_quality_deep"),
    columns=["object_id"],
    search_filter=edfn,
    filters=[["spe_n_dith_med", ">=", 15], ["spe_npix", ">=", 800]],
)

# Object properties: extended, real, and not very large.
mer = lsdb.open_catalog(
    collection_uri("mer_catalogue_deep_survey"),
    columns=["object_id"],
    search_filter=edfn,
    filters=[["point_like_prob", "<", 0.05], ["spurious_prob", "<", 0.5], ["kron_radius", "<", 50]],
)

# Redshift: the best solution, in the H-alpha range, with high probability and reliability.
galaxies = lsdb.open_catalog(
    collection_uri("spectro_z_spe_galaxy_candidates_deep"),
    columns=["object_id", "spe_z"],
    search_filter=edfn,
    filters=[
        ["spe_rank", "==", 0],
        ["spe_z", ">=", 0.85],
        ["spe_z", "<=", 1.85],
        ["spe_z_prob", ">", 0.94],
        ["spe_z_rel", ">", 0.05],
    ],
)

# H-alpha line: bright, detected, and measured in the red grism (last flag digit 2)
# or in both grisms combined (last flag digit 3).
red_or_combined_flags = [flag for flag in range(100, 400) if flag % 10 in (2, 3)]
halpha_filters = [
    ["spe_rank", "==", 0],
    ["spe_line_name", "==", "Halpha"],
    ["spe_line_flux_gf", ">", 1.5e-16],
    ["spe_line_snr_gf", ">", 0],
    ["spe_line_qual_gf", "in", red_or_combined_flags],
]
halpha = lsdb.open_catalog(
    collection_uri("spectro_line_features_spe_line_features_deep"),
    columns=["object_id"],
    search_filter=edfn,
    filters=halpha_filters,
)
```

These cells run quickly, because LSDB does not read any data yet: it only records the queries.

+++

### 4.3 Combine the Criteria

Every Euclid DR1 HATS catalog is partitioned using coordinates calculated from `object_id`, so an object falls in the same part of the sky in every catalog, and LSDB can join the catalogs partition by partition.

The lines catalog can have more than one H$\alpha$ row for the same galaxy that passes the criteria: for example, one for the measurement in the red grism alone, and one for the measurement that combines both grisms.
The join would then return that galaxy twice, and in the next step it would get its spectra twice.
So after joining the H$\alpha$ rows, we keep only one row per galaxy.
Then we join the galaxies to their spectra.

```{code-cell} ipython3
deep_sample = join_on_object_id(galaxies, quality, "_quality")
deep_sample = join_on_object_id(deep_sample, mer, "_mer")
deep_sample = one_row_per_object(join_on_object_id(deep_sample, halpha, "_halpha"))
deep_spectra = join_on_object_id(deep_sample, spectra_catalog, "_spectra")
```

For each join, LSDB prints a table of the columns it renamed because they are in both catalogs (`object_id` and the two position columns); this is expected.

### 4.4 Count the Galaxies

First we load only the sample itself, without the spectra, to compare it with the paper.
This reads only small catalog columns, so it is much faster than loading the spectra: it takes about 2 minutes on a Fornax server with 61 GiB of memory.

```{code-cell} ipython3
%%time
deep_sample_table = load(deep_sample)
print(f"{len(deep_sample_table):,} galaxies (Euclid Collaboration: Le Brun et al. 2026: 76,002)")
```

We find 80,432 galaxies, about 6% more than the paper's 76,002.
The paper does not give every detail of its selection (for example, the exact data version), so a small difference is expected.

These galaxies have 159,720 spectra (about two per galaxy: red grism and blue grism), which take 0.7 GB on disk.
Loading all of them takes about 40 minutes on a Fornax server with 61 GiB of memory, because each file of the spectra catalog holds tens of thousands of spectra and is read whole, even when only a few of them belong to the sample.
In Section 9 we therefore load the spectra of only part of the sample.

+++

## 5. Case 1 at Scale: The Wide Survey

+++

The Wide Survey covers about 1,900 square degrees in DR1 ([Pérez-Couto et al. 2026](https://arxiv.org/abs/2611.36036)), and its galaxies at $0.85 \le z \le 1.85$ with a bright H$\alpha$ line are the cosmology target sample of Euclid (Euclid Collaboration: Le Brun et al. 2026, Sect. 4.3).
In Sect. 5.1, the paper builds a high-quality sample with "the same criteria on all parameters but `spe_z_prob`" as in Section 4, but requiring only 300 valid pixels and a median of more than three dithers.
The paper applies these criteria to single visits of the EDF-N, which have the same exposure setup as the Wide Survey; here we apply them to the Wide Survey catalogs.

To keep the run time reasonable, we read only a region of the Wide Survey, with a cone search.
As in Section 4, we pass the criteria to `lsdb.open_catalog` as `filters`.

[TODO] Choose the center and radius so that the region contains about one million spectra.

```{code-cell} ipython3
# [TODO] Center and radius of the Wide Survey region.
wide_region = lsdb.ConeSearch(ra=69.316, dec=-47.252, radius_arcsec=5 * 3600)


def open_wide(name, columns, filters):
    """Open a Wide Survey catalog in the region, with the given columns and filters."""
    return lsdb.open_catalog(
        collection_uri(name), columns=columns, search_filter=wide_region, filters=filters
    )


# Redshift: the best solution, in the H-alpha range, with high reliability
# (no spe_z_prob criterion).
wide_galaxies = open_wide(
    "spectro_z_spe_galaxy_candidates_wide_survey",
    ["object_id", "spe_z"],
    [["spe_rank", "==", 0], ["spe_z", ">=", 0.85], ["spe_z", "<=", 1.85], ["spe_z_rel", ">", 0.05]],
)
# Spectrum quality, relaxed for the Wide Survey.
wide_quality = open_wide(
    "spectro_z_spe_quality_wide_survey",
    ["object_id"],
    [["spe_n_dith_med", ">", 3], ["spe_npix", ">=", 300]],
)
# Object properties, as in Section 4.
wide_mer = open_wide(
    "mer_catalogue_wide_survey",
    ["object_id"],
    [["point_like_prob", "<", 0.05], ["spurious_prob", "<", 0.5], ["kron_radius", "<", 50]],
)
# H-alpha line, as in Section 4.
wide_halpha = open_wide(
    "spectro_line_features_spe_line_features_wide_survey", ["object_id"], halpha_filters
)

wide_sample = join_on_object_id(wide_galaxies, wide_quality, "_quality")
wide_sample = join_on_object_id(wide_sample, wide_mer, "_mer")
wide_sample = one_row_per_object(join_on_object_id(wide_sample, wide_halpha, "_halpha"))
wide_spectra = join_on_object_id(wide_sample, spectra_catalog, "_spectra")
```

We count the galaxies in the region, without their spectra, as in Section 4.4.
This cell takes about 4 minutes to run on a Fornax server with 61 GiB of memory.

```{code-cell} ipython3
%%time
wide_sample_table = load(wide_sample)
print(f"{len(wide_sample_table):,} galaxies in the region")
```

The region contains 221,140 galaxies of the high-quality sample.
Their spectra are the query `wide_spectra` defined above.
We do not load them here: their spectra are spread over about 400 files of the spectra catalog, and in Section 4.4, loading spectra from 440 files took about 40 minutes.
To load or save them, run `load(wide_spectra)` or `save(wide_spectra, "euclid_dr1_wide_galaxy_spectra")`; Section 8 shows how to save spectra to disk on a smaller region.

+++

## 6. Case 2: A List of Positions (Strong Lens Candidates)

+++

In this case, we start from a published list of positions.
[Euclid Collaboration: Lines et al. (2026)](https://arxiv.org/abs/2611.15883) found 26,662 strong gravitational lens candidates in Euclid DR1 by visual inspection, and published them on Zenodo.
A strong lens is a massive galaxy (the deflector) that bends the light of a more distant galaxy behind it into arcs or multiple images, typically within about 1 arcsecond of the deflector.
Measuring the redshifts of the deflector and of the lensed source needs their spectra; [Euclid Collaboration: Bergamini et al. (2026)](https://arxiv.org/abs/2611.15891) show that this is possible with the Euclid NISP spectra.

We download the catalog (about 4 MB, a zip file with the catalog and a README) and keep the grade A ("sure lens") and grade B ("probable lens") candidates.

```{code-cell} ipython3
lens_url = "https://zenodo.org/api/records/19654904/files/ECLIPSE_object_catalogue.zip/content"
with urllib.request.urlopen(lens_url) as response:
    with zipfile.ZipFile(io.BytesIO(response.read())) as lens_zip:
        # Read MER_object_id as integers that can be missing ("Int64"); as floating-point numbers,
        # the 19-digit IDs would lose their last digits.
        lenses = pd.read_csv(
            lens_zip.open("ECLIPSE_object_catalogue/ECLIPSE_object_catalogue.csv"),
            dtype={"MER_object_id": "Int64"},
        )

lenses = lenses[lenses["Expert_Grade"].isin(["A", "B"])]
print(f"{len(lenses):,} grade A and B lens candidates")
lenses[["Unique_Identifier", "RA_obj", "DEC_obj", "Expert_Grade", "MER_object_id"]].head()
```

The lens candidates are spread over the whole DR1 area.
To find their spectra, LSDB has to read every file of the spectra catalog that contains a lens candidate, and each file holds tens of thousands of spectra.
For all 15,072 candidates, that is about 2,500 files, which would take hours.
Here we keep the candidates within 3 degrees of a position in the Wide Survey with many of them; the same code works for the whole list, given more time.

We load the positions into LSDB, keep those in the region, and cross match them against `sir_combined_spectra`.
We use a radius of 2 arcseconds and allow up to 10 spectra per lens.
This returns the spectra of the deflector, and of any nearby objects that the MER catalog detected separately, which can include lensed images; arcs that were not detected as separate objects have no spectrum of their own.

```{code-cell} ipython3
lens_positions = lsdb.from_dataframe(
    lenses[["Unique_Identifier", "RA_obj", "DEC_obj", "Expert_Grade", "MER_object_id"]],
    ra_column="RA_obj",
    dec_column="DEC_obj",
)
lens_region = lens_positions.cone_search(ra=40.37, dec=-59.83, radius_arcsec=3 * 3600)
lens_region_table = lens_region.compute()  # The positions only; this does not read the spectra.
lens_spectra = lens_region.crossmatch(
    spectra_catalog, radius_arcsec=2, n_neighbors=10, suffixes=("_lens", "")
)
```

This cell takes about 4 minutes to run on a Fornax server with 61 GiB of memory.

```{code-cell} ipython3
%%time
lens_spectra_table = load(lens_spectra)
n_lenses_found = lens_spectra_table["Unique_Identifier_lens"].nunique()
print(
    f"{len(lens_spectra_table):,} spectra within 2 arcsec of"
    f" {n_lenses_found:,} of the {len(lens_region_table):,} lens candidates in the region"
)
```

We find 317 spectra within 2 arcseconds of 275 of the 276 lens candidates in the region.

Not every spectrum has usable data.
Using the `good_bins` function from Section 3, we count the spectra that have no usable wavelength bins at all.

```{code-cell} ipython3
n_good_bins = [good_bins(row["spectrum"]).sum() for _, row in lens_spectra_table.iterrows()]
n_empty = sum(n == 0 for n in n_good_bins)
print(f"{n_empty:,} of the {len(lens_spectra_table):,} spectra have no usable bins")
```

[TODO] Give the number of spectra with no usable bins.

In Section 7.1, we look at the spectrum of one of these lens candidates that was studied in detail in a Euclid DR1 paper.

+++

## 7. Case 3: A List of Object IDs

+++

When the list contains Euclid object IDs, we can look them up directly, without a cross match.
The lens catalog gives the Euclid MER `object_id` (column `MER_object_id`) of most candidates.
`id_search` looks up the IDs in the index table that comes with the catalog collection, which records which file holds each `object_id`, and reads only those files.

We look up the candidates in the same region as in Section 6.

```{code-cell} ipython3
lens_object_ids = lens_region_table["MER_object_id"].dropna().astype("int64").to_list()
print(f"{len(lens_object_ids):,} lens candidates in the region with a MER object_id")
```

This cell takes [TODO] minutes to run.

```{code-cell} ipython3
%%time
id_spectra_table = load(spectra_catalog.id_search(values={"object_id": lens_object_ids}))
n_ids_found = id_spectra_table["object_id"].nunique()
print(f"{len(id_spectra_table):,} spectra of {n_ids_found:,} lens candidates")
```

Unlike the cross match in Section 6, `id_search` returns only the spectra of the objects themselves, not of their neighbors.

[TODO] Compare the time with Section 6.

### 7.1 A Known Lens: PS1J1821+7130

[Euclid Collaboration: Bergamini et al. (2026)](https://arxiv.org/abs/2611.15891) studied four strong lenses in detail with the Euclid NISP spectra.
One of them, PS1J1821+7130 (their Sect. 2.4), is a galaxy at redshift 0.235 surrounded by an Einstein ring: the image of a more distant galaxy, stretched into a ring by the lens.
From the Euclid spectra, they measure a redshift of 1.366 for the galaxy in the ring, from its H$\alpha$ emission line (their Table 1 and Figure 4).
At this redshift, the H$\alpha$ line (rest-frame vacuum wavelength 6,564.6 Å) is observed at $6564.6 \times (1 + 1.366) \approx 15{,}532$ Å, in the red grism.

This lens is also in the lens catalog of Section 6, as `EUCL-DR1-L015763`, with its Euclid `object_id`.

```{code-cell} ipython3
known_lens = lenses[lenses["Unique_Identifier"] == "EUCL-DR1-L015763"]
lens_columns = ["Unique_Identifier", "RA_obj", "DEC_obj", "Expert_Grade", "MER_object_id"]
known_lens[lens_columns + ["desi_deflector_specz"]]
```

The column `desi_deflector_specz` is the redshift of the lens galaxy measured by the DESI survey, 0.235, the same as in Bergamini et al. (2026).
We look up the spectra of the lens galaxy by its `object_id`.

```{code-cell} ipython3
known_lens_id = int(known_lens["MER_object_id"].iloc[0])
known_lens_spectra = spectra_catalog.id_search(values={"object_id": [known_lens_id]})
known_lens_spectra = known_lens_spectra.compute()
known_lens_spectra[["object_id", "lrange"]]
```

We plot the spectra, with the flux multiplied by the scale factor $10^{-16}$ (FITS keyword `FSCALE`), which the catalog's unit metadata omits, and mark the wavelength at which Bergamini et al. (2026) detect the H$\alpha$ line of the ring.

```{code-cell} ipython3
FSCALE = 1e-16
ring_halpha = 6564.6 * (1 + 1.366)  # Angstrom

fig, ax = plt.subplots(figsize=(10, 4))
for _, row in known_lens_spectra.iterrows():
    spectrum = row["spectrum"]
    flux = (spectrum["signal"] * FSCALE).where(good_bins(spectrum))
    ax.plot(spectrum["wavelength"], flux, lw=0.7, label=row["lrange"])
ax.axvline(ring_halpha, color="gray", ls="--", label=r"Ring H$\alpha$ (Bergamini et al. 2026)")
ax.set_xlabel("Wavelength (Angstrom)")
ax.set_ylabel("Flux (erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)")
ax.set_title("PS1J1821+7130 (EUCL-DR1-L015763)")
ax.legend()
plt.show()
```

The spectrum of the lens galaxy shows a strong emission line at the marked wavelength, where Bergamini et al. (2026) detect the H$\alpha$ emission of the ring in their own extraction of the Euclid data.
The ring is close to the lens galaxy, so its light is likely included in the lens galaxy's spectrum in this catalog.

[TODO] Check this description against the plot.

[TODO] Alternative science case: the 13,122 white dwarfs of Pérez-Couto et al. (2026), whose catalog at the CDS includes the Euclid `object_id`, once it is available.

+++

## 8. Case 4: A Region of the Sky

+++

For all spectra in a region around one position, we use a cone search.
Here we take every spectrum within 0.1 degrees of the planetary nebula NGC 6543, in EDF-N, and save them to disk.

```{code-cell} ipython3
ngc6543_ra, ngc6543_dec = 269.6394799, 66.6329765  # degrees
region_spectra = spectra_catalog.cone_search(
    ra=ngc6543_ra, dec=ngc6543_dec, radius_arcsec=0.1 * 3600
)
```

This cell takes [TODO] minutes to run.

```{code-cell} ipython3
%%time
save(region_spectra, "euclid_dr1_ngc6543_spectra")
```

```{code-cell} ipython3
saved_region_ids = lsdb.open_catalog("euclid_dr1_ngc6543_spectra", columns=["object_id"])
region_ids = saved_region_ids.compute()["object_id"]
print(f"{len(region_ids):,} spectra, {disk_size_gb('euclid_dr1_ngc6543_spectra'):.1f} GB on disk")
```

## 9. A Stacked Spectrum Like Figure 4 of Euclid Collaboration: Le Brun et al. (2026)

+++

A single spectrum is noisy, so faint emission lines are hidden in the noise.
Averaging many spectra of similar galaxies (stacking) reduces the noise and reveals lines that no single spectrum shows.

Figure 4 of Euclid Collaboration: Le Brun et al. (2026) shows stacked spectra of 4,000 randomly chosen galaxies from their sample (Section 4), made with the Euclid stacking code SpectraPyle ([Euclid Collaboration: Quai et al. 2026](https://arxiv.org/abs/2509.16120)).
The paper splits the 4,000 galaxies into four groups by how confident volunteers were in each redshift after looking at the spectra.
Those grades are not public, so here we make a single stack of 4,000 galaxies from our sample.

As explained in Section 4.4, loading the spectra of the whole sample takes a long time.
A stack does not need galaxies from the whole field, so we take the galaxies of the sample in a small part of EDF-N, whose spectra are in only a few files of the spectra catalog, and choose 4,000 of them at random.

We follow the paper's recipe:

1. Treat the red and blue grism spectra as separate spectra.
2. Shift each spectrum to the rest frame, the wavelengths that the galaxy emitted, by dividing the observed wavelengths by $1 + z$.
3. Divide each spectrum by its median flux, so that bright galaxies do not dominate.
4. Resample onto a common wavelength grid with 5 Å pixels.
5. At each wavelength, take the median of all spectra.

First we load the spectra of the sample galaxies within 0.6 degrees of the center of EDF-N.
This region contains 4,399 galaxies of the sample, whose spectra are in 33 files of the spectra catalog (compared with 440 files for the whole sample).
This cell takes about 4 minutes to run on a Fornax server with 61 GiB of memory.

```{code-cell} ipython3
%%time
stack_region = deep_spectra.cone_search(ra=edfn_ra, dec=edfn_dec, radius_arcsec=0.6 * 3600)
region_spectra_table = load(stack_region)
print(f"{region_spectra_table['object_id'].nunique():,} galaxies in the region")
```

Then we choose 4,000 of these galaxies at random, and keep their spectra.

```{code-cell} ipython3
rng = np.random.default_rng(seed=0)
region_ids = region_spectra_table["object_id"].unique()
stack_ids = rng.choice(region_ids, size=min(4000, len(region_ids)), replace=False)
stack_spectra = region_spectra_table[region_spectra_table["object_id"].isin(stack_ids)]
print(f"{len(stack_spectra):,} spectra of {stack_spectra['object_id'].nunique():,} galaxies")
```

The helper functions below normalize one spectrum and resample it; click on the cell to expand it.

```{code-cell} ipython3
---
jupyter:
  source_hidden: true
tags: [hide-cell]
---
def normalized_spectrum(spectrum):
    """Wavelengths and median-normalized flux of the good bins of one spectrum."""
    good = good_bins(spectrum)
    wavelength = spectrum["wavelength"][good].to_numpy()
    flux = spectrum["signal"][good].to_numpy()
    median = np.median(flux) if flux.size else 0
    if median <= 0:
        return None, None
    return wavelength, flux / median


def resample(wavelength, flux, grid):
    """Flux on a wavelength grid, NaN outside the spectrum's range."""
    return np.interp(grid, wavelength, flux, left=np.nan, right=np.nan)
```

We resample every spectrum onto the rest-frame grid and take the median at each wavelength.

```{code-cell} ipython3
rest_grid = np.arange(3000, 10500, 5.0)  # Angstrom
resampled = np.full((len(stack_spectra), rest_grid.size), np.nan, dtype=np.float32)
for i, (_, row) in enumerate(stack_spectra.iterrows()):
    wavelength, flux = normalized_spectrum(row["spectrum"])
    if wavelength is not None:
        resampled[i] = resample(wavelength / (1 + row["spe_z"]), flux, rest_grid)

stack = np.nanmedian(resampled, axis=0)
n_contributing = np.sum(~np.isnan(resampled), axis=0)
```

As in the paper's figure, the top panel shows how many spectra contribute at each wavelength, and the bottom panel shows the stacked spectrum, with the emission lines that the paper identifies in its stacks.

```{code-cell} ipython3
# Approximate rest-frame vacuum wavelengths, in Angstrom, as labeled in Figure 4 of the paper.
lines = {
    "[O II]": 3727,
    "[Ne III]": 3870,
    r"H$\beta$": 4863,
    "[O III]": 5008,
    "He I": 5877,
    "[O I]": 6302,
    r"H$\alpha$+[N II]": 6565,
    "[S II]": 6725,
    "[Ar III]": 7138,
    "[S III] 9071": 9071,
    "[S III] 9533": 9533,
}

fig, (ax_n, ax_stack) = plt.subplots(
    2, 1, figsize=(12, 7), sharex=True, gridspec_kw={"height_ratios": [1, 3]}
)
ax_n.plot(rest_grid, n_contributing)
ax_n.set_ylabel("Number of spectra")
ax_stack.plot(rest_grid, stack, lw=0.8)
for name, line_wavelength in lines.items():
    ax_stack.axvline(line_wavelength, color="gray", ls=":", lw=0.8)
    ax_stack.text(
        line_wavelength, 1.01, name, transform=ax_stack.get_xaxis_transform(),
        ha="center", va="bottom", fontsize=8, rotation=90,
    )
ax_stack.set_xlabel("Rest-frame wavelength (Angstrom)")
ax_stack.set_ylabel("Normalized flux")
plt.tight_layout()
plt.show()
```

The top panel shows that most spectra cover rest-frame wavelengths between about 4,000 and 9,000 Å; near the edges of the plot, only a few spectra contribute, so the stack is noisy there.

In the stack, emission lines appear as peaks at the wavelengths marked by the dotted lines, which we placed at the known wavelengths of the lines; nothing was fitted to the data.
The brightest is the H$\alpha$+[N II] complex, as expected for a sample selected for its bright H$\alpha$ line, followed by [O II], H$\beta$, the [O III] doublet, [S II], and the two [S III] lines.
The weaker lines [Ne III], He I, and [O I] are also visible.
These are the lines that the paper identifies in its stacks of galaxies with reliable redshifts (Figure 4).

The paper (Sect. 4.3) warns that stacking galaxies with wrong redshifts can also produce features at the expected wavelengths, because the noise that misled the redshift measurement gets lined up.
From its visual inspection, the paper finds that about 80% of the redshifts in its sample are correct (Sect. 4.3).

+++

## 10. Summary

+++

[TODO] Fill in from the timings above.

| Case | Starting point | Spectra | Time | Size on disk |
|---|---|---|---|---|
| 1 | Catalog values, Deep Survey (Section 4) | | | |
| 1 | Catalog values, Wide Survey region (Section 5) | | | |
| 2 | List of positions (Section 6) | | | |
| 3 | List of object IDs (Section 7) | | | |
| 4 | Region of the sky (Section 8) | | | |

+++

## References

- Euclid Collaboration: Fumana et al. 2026, *Euclid Data Release 1 (DR1): SIR spectroscopic calibration*, [arXiv:2611.17305](https://arxiv.org/abs/2611.17305)
- Euclid Collaboration: Le Brun et al. 2026, *Euclid Data Release 1 (DR1): Performance of the redshift measurement and spectroscopic analysis*, [arXiv:2611.17960](https://arxiv.org/abs/2611.17960)
- Euclid Collaboration: Lines et al. 2026, *Euclid Data Release 1 (DR1). Euclid Lens Identification Pipeline and Scientific Exploration (ECLIPSE) A: Strong lens catalogue overview*, [arXiv:2611.15883](https://arxiv.org/abs/2611.15883); catalog on [Zenodo](https://doi.org/10.5281/zenodo.19654904)
- Euclid Collaboration: Bergamini et al. 2026, *Euclid Data Release 1 (DR1). NISP spectroscopy of gravitational arcs and multiple images*, [arXiv:2611.15891](https://arxiv.org/abs/2611.15891)
- Euclid Collaboration: Quai et al. 2026, *Euclid preparation. Predicting star-forming galaxy scaling relations with the spectral stacking code SpectraPyle*, [arXiv:2509.16120](https://arxiv.org/abs/2509.16120)
- Pérez-Couto et al. 2026, *Euclid: Data Release 1 (DR1) -- A deep near-infrared search for low-mass and substellar companions to white dwarfs*, [arXiv:2611.36036](https://arxiv.org/abs/2611.36036)

## About This Notebook

**Updated:** 2026-12-01

**Contact:** [IRSA Helpdesk](https://irsa.ipac.caltech.edu/docs/help_desk.html)

**Runtime:** [TODO] As of the date above, this notebook takes about N minutes to run to completion on Fornax (server size, environment).

**AI Acknowledgement:** This tutorial was developed with the assistance of AI tools.
