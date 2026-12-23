---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.13
    jupytext_version: 1.18.1
kernelspec:
  display_name: irsa-tutorials
  language: python
  name: python3
authors:
  - name: Deeksha Mohanty
  - name: Troy Raen
  - name: Jessica Krick
  - name: Vandana Desai
---

# Euclid DR1 HATS Catalogs: Bulk Access to 1D Spectra

+++

## Learning Goals

In this tutorial, we will:

- Learn how to find Euclid DR1 spectra in the HATS catalog.
- Demonstrate how to load a large number of spectra efficiently, with examples for four cases: a sky region, a list of coordinates, a list of object IDs, and selection criteria.
- Stack thousands of spectra to reveal faint emission lines and make a figure.

+++

## 1. Introduction

Euclid Data Release 1 (DR1) provides more than 170 million validated 1D spectra from the Near-Infrared Spectrometer and Photometer (NISP), taken with its red grism and its blue grism ([Euclid Collaboration: Fumana et al. 2026](https://arxiv.org/abs/2611.17305)).
Many science cases need the spectra of a large number of objects at once, for example to stack them, to train machine-learning models, or to study a published list of objects.

Getting many spectra from the original data products is difficult:
the spectra are packed into FITS (Flexible Image Transport System) files with one spectrum per extension and many spectra per file.
IRSA's spectrumDM service, used in the [Euclid DR1 SIR 1D spectra tutorial](../3_Euclid_intro_1D_spectra.md), reads one spectrum from these files per request, so getting many spectra means making many requests.

IRSA provides the Euclid DR1 combined 1D spectra as a HATS catalog, `sir_combined_spectra`, with one spectrum per row.
[HATS](https://hats.readthedocs.io/) (Hierarchical Adaptive Tiling Scheme) is a format that splits a catalog into Parquet files by position on the sky.
The Euclid DR1 HATS catalogs are stored in the cloud, on Amazon Web Services (AWS) S3, and can be read in parallel with the Python library [LSDB](https://docs.lsdb.io/) (Large Survey DataBase).
Getting many spectra is therefore a catalog query, and the spectra can be joined to the other DR1 catalogs on `object_id`.
LSDB reads the files directly from AWS S3, so there is no limit on the number of spectra that a query can return; the limits are the time to read the files, and the memory for the result.
For an introduction to the catalogs and the `spectrum` column, see the [Euclid DR1 HATS Catalogs introduction](1-euclid-dr1-hats-intro.md).
To plot a single spectrum, see the [Euclid DR1 SIR 1D spectra tutorial](../3_Euclid_intro_1D_spectra.md).
All the Euclid data in this notebook come from IRSA, the NASA archive for Euclid.

How we select the spectra depends on what we start from.
This notebook covers four starting points:

| Case | Starting point | Example | Section |
|---|---|---|---|
| 1 | Sky region | All spectra around the planetary nebula NGC 6543 | 5 |
| 2 | List of coordinates | RA and declination of the strong lens candidates from Euclid Collaboration: Lines et al. (2026) | 6 |
| 3 | List of object IDs | Euclid object ID of the strong lens candidates | 7 |
| 4 | Selection criteria | High-quality galaxies with a bright H$\alpha$ line, following Euclid Collaboration: Le Brun et al. (2026) | 8 |

Section 4 compares the HATS catalog with spectrumDM, and Section 10 compares their times for every case.
In Section 9, we use the spectra from Section 8 to make a stacked spectrum like Figure 4 of Euclid Collaboration: Le Brun et al. (2026).

+++

### 1.1 Duplicate object IDs

An object can have more than one spectrum, for example a red grism and a blue grism spectrum, and the queries of the spectra catalog in Sections 5 to 7 return all of them, one spectrum per row (see Section 1.1 of the [introduction tutorial](1-euclid-dr1-hats-intro.md)).
The Merged Objects catalog in Section 8 instead has one row per object, with its red and blue grism spectra in two columns.

+++

### 1.2 Runtime

We ran this notebook on [Fornax](https://docs.fornax.sciencecloud.nasa.gov/), NASA Astrophysics' cloud-based science platform; to get started, see the [Fornax Quick Start Guide](https://docs.fornax.sciencecloud.nasa.gov/quick-start/).
This notebook takes about 7 minutes to run on Fornax, using Server Type: 'Large' (64 GB RAM, 16 CPUs) and the `irsa-tutorials` environment.
On a server with less memory, the Dask workers can run out of memory.

Most of the time goes into reading the files of the spectra catalog.
Each file holds tens of thousands of spectra and is read whole, so the time depends mostly on how many files a query reads, rather than on how many spectra it returns.

+++

## 2. Imports

+++

On Fornax, use the `irsa-tutorials` kernel, which has all the libraries this notebook needs.
Elsewhere, you can install them with the commented line below.

```{code-cell} ipython3
# Uncomment the next line to install dependencies if needed.
# %pip install astropy "dask[distributed]" "lsdb>=0.8.1" matplotlib numpy pandas s3fs
```

```{code-cell} ipython3
import os  # Number of CPUs for the Dask workers
import zipfile  # Read the lens catalog from Zenodo

import lsdb  # Query HATS catalogs
import matplotlib.pyplot as plt  # Plot the stacked spectrum
import numpy as np  # Stack spectra
import pandas as pd  # Read the lens catalog
from astropy.utils.data import download_file  # Download the lens catalog from Zenodo
from dask.distributed import Client  # Run LSDB queries in parallel
from IPython.display import display  # Show the Dask client, with its dashboard link
```

## 3. Catalog Paths and Helper Functions

+++

Each Euclid DR1 HATS catalog is stored in its own collection on AWS S3.
The function below returns the path of a collection, and we open the spectra catalog with only the columns we need.

```{code-cell} ipython3
s3_bucket = "nasa-irsa-euclid-dr1"
collections_prefix = "contributed/dr1/hats/reformatted_catalogs"


def collection_uri(catalog):
    """Return the S3 URI of the HATS collection for a Euclid DR1 catalog.

    Parameters
    ----------
    catalog : str
        Name of the catalog, such as ``"sir_combined_spectra"``.

    Returns
    -------
    str
        S3 URI of the catalog's HATS collection.
    """
    return f"s3://{s3_bucket}/{collections_prefix}/{catalog}"


# TODO(v2): switch to "sir_combined_spectra_v2" once it is released, and rerun the notebook to update its numbers.
spectra_catalog = lsdb.open_catalog(
    collection_uri("sir_combined_spectra"), columns=["object_id", "lrange", "spectrum"]
)
```

The function below loads a catalog query into memory, running it in parallel with Dask workers.

```{code-cell} ipython3
def load(catalog):
    """Load a catalog query into memory, with single-threaded Dask workers on two thirds of the CPUs."""
    # No more workers than files to read (but at least one).
    n_workers = max(min(os.cpu_count() // 3 * 2, catalog.npartitions), 1)
    # memory_limit=None: no memory limit per worker, so that a worker with a large file is not stopped.
    with Client(n_workers=n_workers, threads_per_worker=1, memory_limit=None) as client:
        display(client)  # Link to the Dask dashboard, to follow the progress
        return catalog.compute()
```

## 4. HATS Compared with spectrumDM

+++

IRSA's spectrumDM service also serves the Euclid DR1 spectra, and the [Euclid DR1 SIR 1D spectra tutorial](../3_Euclid_intro_1D_spectra.md) shows how to use it.
The two work differently: spectrumDM returns one spectrum per request, while LSDB reads whole files of the HATS catalog, each with tens of thousands of spectra.

We compared the two while writing this notebook.
LSDB took about 2 to 3 seconds per file, so a file of 111,262 spectra took about 30 seconds.
spectrumDM took about 0.35 to 1.5 seconds per spectrum one request at a time, and about 0.04 to 0.17 seconds per spectrum with 16 requests at a time; the times varied from test to test.
For the same 111,262 spectra, that is about 11 to 45 hours one request at a time, or about 1 to 5 hours with 16 requests at a time.

We recommend:

- **HATS** for many spectra from the same part of the sky (Case 1), for thousands of spectra or more, and for selecting objects by their properties (Case 4), which spectrumDM can't do.
- **spectrumDM** for a few spectra, or for tens to hundreds of spectra spread over the sky, such as a short list of positions or object IDs (Cases 2 and 3); with parallel requests, it can be faster than reading a whole file of the HATS catalog for each spectrum.

## 5. Case 1: Spectra in a Region of the Sky

+++

When we start from a position on the sky and want the spectra of all the objects around it, we use a cone search.
Here we take every spectrum within 0.1 degrees of the planetary nebula NGC 6543, in the Euclid Deep Field North (EDF-N), and load them into memory.

```{code-cell} ipython3
ngc6543_ra, ngc6543_dec = 269.6394799, 66.6329765  # degrees
region_spectra = spectra_catalog.cone_search(
    ra=ngc6543_ra, dec=ngc6543_dec, radius_arcsec=0.1 * 3600  # 0.1 degrees
)
```

```{code-cell} ipython3
%%time
region_spectra_table = load(region_spectra)
print(f"{len(region_spectra_table):,} spectra")
```

Each row is one spectrum, and the `spectrum` column holds the spectrum itself as a nested table (see the introduction tutorial).

```{code-cell} ipython3
region_spectra_table.head()
```

The region contains 32,890 spectra.

This query is fast because the spectra of a small region are in only a few files of the catalog (2 here), so LSDB keeps many spectra from each file it reads.

The same code works for a larger region; the time grows with the number of files that the query covers, which LSDB knows before reading any data:

```{code-cell} ipython3
for radius_deg in (0.1, 1, 3):
    cone = spectra_catalog.cone_search(ra=ngc6543_ra, dec=ngc6543_dec, radius_arcsec=radius_deg * 3600)
    print(f"Radius of {radius_deg} degrees: {cone.npartitions} files")
print(f"Whole catalog: {spectra_catalog.npartitions:,} files")
```

When we ran this notebook, the queries that load spectra took about 2 to 3 seconds for each file they read, so a radius of 3 degrees (414 files) would take about 15 to 20 minutes, and a query that reads every file, such as a list of a million positions spread over the whole DR1 area, about 2 to 3 hours; these are rough estimates, not measurements.
For a result too large for memory, LSDB's `write_catalog` can instead write it to disk file by file.

+++

## 6. Case 2: Spectra for a List of Positions

+++

When we start from a list of positions, for example a published catalog of objects, we cross match the list with the spectra catalog.

Our example is the catalog of strong gravitational lens candidates in Euclid DR1 of [Euclid Collaboration: Lines et al. (2026)](https://arxiv.org/abs/2611.15883): massive galaxies whose gravity bends the light of a more distant galaxy into arcs or multiple images.
Experts graded each candidate A (sure lens), B (probable lens), C (possible lens), or X (not a lens).
We download the catalog from Zenodo (about 4 MB); `download_file` caches it, so it is downloaded only once.

```{code-cell} ipython3
lens_url = "https://zenodo.org/api/records/19654904/files/ECLIPSE_object_catalogue.zip/content"
lens_zip_path = download_file(lens_url, cache=True, timeout=120)  # Zenodo can be slow to respond
```

We read the catalog and keep the grade A and B candidates.

```{code-cell} ipython3
with zipfile.ZipFile(lens_zip_path) as lens_zip:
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

The 15,072 candidates are spread over the whole DR1 area, so a cross match with all of them would read many more files of the spectra catalog.
To keep this notebook short, we use only the candidates within 1.5 degrees of one position in the Wide Survey; to use the whole list, use the commented-out line below instead, and Section 5 estimates the time for much longer lists.

First we make an LSDB catalog of the lens positions.

```{code-cell} ipython3
lens_positions = lsdb.from_dataframe(
    lenses[["Unique_Identifier", "RA_obj", "DEC_obj", "Expert_Grade", "MER_object_id"]],
    ra_column="RA_obj",
    dec_column="DEC_obj",
)
```

Then we keep the candidates in the region, and load their positions; this does not read the spectra.

```{code-cell} ipython3
lens_region = lens_positions.cone_search(ra=40.37, dec=-59.83, radius_arcsec=1.5 * 3600)  # 1.5 degrees: 86 candidates, for this notebook
# lens_region = lens_positions  # all 15,072 grade A and B candidates in the paper; Sections 6 and 7 then read many more files (see Section 5)
lens_region_table = lens_region.compute()
print(f"{len(lens_region_table):,} lens candidates in the region")
```

We cross match the lens positions with `sir_combined_spectra`, keeping the nearest object within 1 arcsecond of each position (`n_neighbors=1`), so that each lens candidate is matched to its own spectrum.
`n_neighbors` counts spectra, not objects: an object with both a red and a blue grism spectrum has two rows at the same position.
That is fine here, because the region is in the Wide Survey, where DR1 provides only red grism spectra (Euclid Collaboration: Le Brun et al. 2026, Sect. 2.3); where objects can have more than one spectrum, use a larger `n_neighbors` to get all of them.

```{code-cell} ipython3
lens_spectra = lens_region.crossmatch(
    spectra_catalog,
    radius_arcsec=1,
    n_neighbors=1,
    suffixes=("_lens", ""),
    suffix_method="overlapping_columns",
)
```

```{code-cell} ipython3
%%time
lens_spectra_table = load(lens_spectra)
n_lenses_found = lens_spectra_table["Unique_Identifier"].nunique()
print(
    f"Found spectra for {n_lenses_found:,} of the {len(lens_region_table):,} lens candidates"
    f" ({len(lens_spectra_table):,} spectra in total)"
)
```

We find spectra for 85 of the 86 lens candidates in the region.
Each row is one spectrum, with the lens candidate it was matched to (`Unique_Identifier`) and its distance from the candidate's position, in arcseconds (`_dist_arcsec`).

```{code-cell} ipython3
lens_spectra_table[["Unique_Identifier", "object_id", "lrange", "_dist_arcsec", "spectrum"]].head()
```

## 7. Case 3: Spectra for a List of Object IDs

+++

When we start from a list of Euclid object IDs, we can look them up directly with LSDB's [`id_search`](https://docs.lsdb.io/en/latest/reference/api/lsdb.Catalog.id_search.html) method.
Each catalog collection comes with an index table on `object_id` (see Section 4.5 of the introduction tutorial), which records which file of the catalog holds each `object_id`, so `id_search` reads only those files.

The lens catalog of Section 6 also gives the Euclid MER `object_id` of most candidates (column `MER_object_id`; according to the catalog's README, it is missing where the lens position was refined after the inspection).

We look up the candidates in the same region as in Section 6.

```{code-cell} ipython3
lens_object_ids = lens_region_table["MER_object_id"].dropna().astype("int64").to_list()
print(f"{len(lens_object_ids):,} lens candidates in the region with a MER object_id")
```

We build the query; `id_search` prints the list of IDs it searches for, which we hide with `%%capture`.
In this cell, `id_search` looks up the IDs in the index table to find the files that hold them.

```{code-cell} ipython3
%%capture --no-stderr
lens_id_search = spectra_catalog.id_search(values={"object_id": lens_object_ids})
```

```{code-cell} ipython3
print(f"The query reads {lens_id_search.npartitions} files of the spectra catalog")
```

Then we run it.
LSDB also prints a warning about the estimated size of the files it reads; the result itself is small.

```{code-cell} ipython3
%%time
id_spectra_table = load(lens_id_search)
n_ids_found = id_spectra_table["object_id"].nunique()
print(
    f"Found spectra for {n_ids_found:,} of the {len(lens_object_ids):,} lens candidates"
    f" ({len(id_spectra_table):,} spectra in total)"
)
```

All 81 lens candidates with a MER `object_id` have a spectrum, one each.

```{code-cell} ipython3
id_spectra_table[["object_id", "lrange", "spectrum"]].head()
```

Sections 6 and 7 find the spectra of the same lens candidates in two ways: the cross match by position, and `id_search` by `object_id`.
The cross match also works for the candidates without a MER `object_id`, so it finds spectra for 85 of the 86 candidates, against 81 of 81 for `id_search`.
`id_search` is not faster here than the cross match (about 2.5 minutes in all, against about 40 seconds), because it first looks up the IDs in the index table and then also reads whole files (14 here, to keep 81 spectra).

+++

## 8. Case 4: Spectra of Objects Selected by Their Properties

+++

When we don't start with positions or object IDs, but only know what kind of objects we want, we select the objects by their properties and get their spectra.
In DR1, the properties are spread over many catalogs (positions and fluxes in the MER catalogs, photometric redshifts in the PHZ catalogs, spectroscopic redshifts and line measurements in the SPE catalogs), and the spectra are in yet another one, so a selection on several of them means opening each catalog and joining them all on `object_id`.

To make this easier, IRSA has joined the Deep Survey catalogs and their spectra into a single catalog, the Merged Objects catalog of the Deep Survey, with one row per object (see Section 3 of the [introduction tutorial](1-euclid-dr1-hats-intro.md)).
IRSA will make Merged Objects catalogs of the other DR1 surveys available incrementally.
We use the Deep Survey catalog here: it holds every property we select on and the spectra, so we select the galaxies and get their spectra from one catalog, without any joins.
To combine catalogs that are not in a Merged Objects catalog yet, join the individual catalogs on `object_id`, as in Section 7.1 of the introduction tutorial.

As an example, we select galaxies with good spectra and a bright H$\alpha$ line in EDF-N, with the criteria of the high-quality sample of [Euclid Collaboration: Le Brun et al. (2026)](https://arxiv.org/abs/2611.17960), Sect. 4.3.
EDF-N has the most complete spectral coverage of the three Euclid Deep Fields (Sects. 1 and 4.3 of the paper).

### 8.1 The selection criteria

Each criterion is a filter on a column of the Merged Objects catalog.
The column names start with the catalog they come from: `mer_` (MER catalog), `zquality_` (SPE spectrum quality), `zgalaxy_` (SPE galaxy redshifts), and `lines_` (SPE line features).
The redshift and line columns are for the best redshift solution of each object (`_rank0`), as in the paper's example query (Appendix C); this is not in Sect. 4.3 of the paper, but it gives each galaxy one redshift.

| Criterion | Reason |
|---|---|
| `zquality_spe_n_dith_med >= 15`, `zquality_spe_npix >= 800` | Complete spectra, built from enough visits |
| `mer_point_like_prob < 0.05`, `mer_spurious_prob < 0.5`, `mer_kron_radius < 50` | Exclude point-like objects (mainly stars), objects that may not be real, and large objects (`kron_radius` in pixels), which are unlikely to be at redshift above 0.85 |
| `0.85 <= zgalaxy_spe_z_rank0 <= 1.85` | The H$\alpha$ line falls in the red grism spectrum |
| `zgalaxy_spe_z_prob_rank0 > 0.94`, `zgalaxy_spe_z_rel_rank0 > 0.05` | Exclude unreliable redshifts |
| `lines_spe_line_flux_gf_rank0_halpha_* > 1.5e-16` | A bright H$\alpha$ line, above $1.5 \times 10^{-16}$ erg s$^{-1}$ cm$^{-2}$ |
| `lines_spe_line_snr_gf_rank0_halpha_* > 0` | Exclude low-quality flux measurements |
| Last digit of `lines_spe_line_qual_gf_rank0_halpha_*` is 2 or 3 | Measured in the red grism, or in both grisms combined |

The `*` stands for the grism of the H$\alpha$ measurement (Section 8.2).
The last digit of the quality flag `spe_line_qual_gf` gives the grism (1: blue, 2: red, 3: both combined; Appendix D of the paper); see the [Euclid DR1 SPE tutorial](../5_Euclid_intro_SPE_catalog.md) for more on this flag.
This is not the same as `lrange` (`combspec_lrange` in the Merged Objects catalog), which gives the grisms that an object has a spectrum for: an object can have both a red and a blue grism spectrum, but its H$\alpha$ line measured in only one of them.

+++

### 8.2 Open the catalog with the criteria

We pass the criteria to `lsdb.open_catalog` as `filters`, a list of `[column, operator, value]` conditions that must all be true, which LSDB applies while it reads the Parquet files.
EDF-N has a radius of 3 degrees around its center, from Table 1 of the [Euclid archive user guide at IRSA (PDF)](https://irsa.ipac.caltech.edu/data/Euclid/docs/euclid_archive_at_irsa_user_guide.pdf).
To keep this notebook short, we read only the sky within 0.4 degrees of the center, which is enough for the stack in Section 9.
To select the galaxies in the whole field, use the commented-out line instead; the query then reads many more files, and takes much longer (see Section 5).

The catalog has one set of H$\alpha$ columns for each grism, with the suffix `_rgs` (red), `_bgs` (blue), or `_bgsrgs` (both combined), assigned from the last digit of the flag `spe_line_qual_di`, or of `spe_line_qual_gf` where `spe_line_qual_di` gives no grism.
Our criteria use `spe_line_qual_gf` instead, so we apply them to each set, and keep a galaxy if any set passes.
For this, `filters` can also be a list of lists of conditions: a row passes if all the conditions of at least one inner list are true.

```{code-cell} ipython3
# EDF-N: center 17h58m55.9s +66d01m03.7s, and a radius of 3 degrees.
edfn_ra, edfn_dec = 269.732917, 66.017694  # degrees
edfn = lsdb.ConeSearch(ra=edfn_ra, dec=edfn_dec, radius_arcsec=0.4 * 3600)  # 0.4 degrees, for this notebook
# edfn = lsdb.ConeSearch(ra=edfn_ra, dec=edfn_dec, radius_arcsec=3 * 3600)  # 3 degrees: the whole field

# The Merged Objects catalog of the Deep Survey.
merged_deep_uri = "s3://nasa-irsa-euclid-dr1/contributed/dr1/hats/merged_catalogs/deep_survey"

galaxy_criteria = [
    # Spectrum quality: many exposures, few missing pixels.
    ["zquality_spe_n_dith_med", ">=", 15],
    ["zquality_spe_npix", ">=", 800],
    # Object properties: extended, real, and not very large.
    ["mer_point_like_prob", "<", 0.05],
    ["mer_spurious_prob", "<", 0.5],
    ["mer_kron_radius", "<", 50],
    # Redshift of the best solution: in the H-alpha range, with high probability and reliability.
    ["zgalaxy_spe_z_rank0", ">=", 0.85],
    ["zgalaxy_spe_z_rank0", "<=", 1.85],
    ["zgalaxy_spe_z_prob_rank0", ">", 0.94],
    ["zgalaxy_spe_z_rel_rank0", ">", 0.05],
]

# H-alpha line: bright, detected, and measured in the red grism (last flag digit 2)
# or in both grisms combined (last flag digit 3), in any of the three sets of H-alpha columns.
red_or_combined_flags = [flag for flag in range(100, 400) if flag % 10 in (2, 3)]
filters = [
    galaxy_criteria
    + [
        [f"lines_spe_line_flux_gf_rank0_halpha_{grisms}", ">", 1.5e-16],
        [f"lines_spe_line_snr_gf_rank0_halpha_{grisms}", ">", 0],
        [f"lines_spe_line_qual_gf_rank0_halpha_{grisms}", "in", red_or_combined_flags],
    ]
    for grisms in ("rgs", "bgsrgs", "bgs")
]

# The galaxies, with their redshift; and the same galaxies, with their red and blue grism spectra.
deep_sample = lsdb.open_catalog(
    merged_deep_uri, columns=["object_id", "zgalaxy_spe_z_rank0"], search_filter=edfn, filters=filters
)
deep_spectra = lsdb.open_catalog(
    merged_deep_uri,
    columns=["object_id", "zgalaxy_spe_z_rank0", "combspec_rgs_spectrum", "combspec_bgs_spectrum"],
    search_filter=edfn,
    filters=filters,
)
```

This cell runs quickly, because LSDB does not read any data yet: it only records the queries.

+++

### 8.3 Count the galaxies

First we load only the sample itself, without the spectra.
This reads only small catalog columns, so it is much faster than loading the spectra.

```{code-cell} ipython3
%%time
deep_sample_table = load(deep_sample)
print(f"{len(deep_sample_table):,} galaxies")
print(f"The query reads {deep_sample.npartitions} files of the Merged Objects catalog")
```

Each row is one galaxy, with its redshift `zgalaxy_spe_z_rank0`:

```{code-cell} ipython3
deep_sample_table.head()
```

### 8.4 Get the spectra

Then we load the spectra of the sample galaxies.
```{code-cell} ipython3
%%time
deep_spectra_table = load(deep_spectra)

# One entry per spectrum, with the redshift of its galaxy.
# A galaxy without a spectrum in one of the grisms has no spectrum in that column.
stack_spectra = [
    (row[column], row["zgalaxy_spe_z_rank0"])
    for _, row in deep_spectra_table.iterrows()
    for column in ("combspec_rgs_spectrum", "combspec_bgs_spectrum")
    if isinstance(row[column], pd.DataFrame) and len(row[column]) > 0
]
print(f"{len(stack_spectra):,} spectra of {len(deep_spectra_table):,} galaxies")
```

Each row of the table is one galaxy, with its red grism spectrum (`combspec_rgs_spectrum`) and its blue grism spectrum (`combspec_bgs_spectrum`); for the stack, we collect them in a list, one entry per spectrum.

+++

## 9. Stack and Plot Spectra

+++

A single spectrum is noisy, so faint emission lines are hidden in the noise.
Averaging many spectra of similar galaxies (stacking) reduces the noise and reveals lines that are hard to see in a single spectrum.

Like Figure 4 of Euclid Collaboration: Le Brun et al. (2026), which stacks 4,000 galaxies, we stack the 3,787 spectra of 1,893 galaxies loaded in Section 8.4.
We follow the paper's recipe, treating the red and blue grism spectra as separate spectra: we shift each spectrum to the rest frame by dividing its wavelengths by $1 + z$, divide it by its median flux so that bright galaxies do not dominate, resample it onto a common grid with 5 Å pixels, and take the median of all spectra at each wavelength.
The unusable bins are set to NaN before resampling, so that gaps in a spectrum stay out of the stack instead of being filled in.

```{code-cell} ipython3
rest_grid = np.arange(3000, 10500, 5.0)  # Angstrom
resampled = np.full((len(stack_spectra), rest_grid.size), np.nan, dtype=np.float32)
for i, (spectrum, z) in enumerate(stack_spectra):
    # As in the Euclid DR1 SIR 1D spectra tutorial, a bin is unusable if its mask value is odd (invalid flux) or 64 or more (suspicious flux calibration).
    good = ((spectrum["mask"] % 2 == 0) & (spectrum["mask"] < 64)).to_numpy()
    if not good.any():
        continue  # No usable bins
    flux = np.where(good, spectrum["signal"].to_numpy(), np.nan)
    median = np.nanmedian(flux)
    if median > 0:  # Skip spectra with a median flux that is not positive
        wavelength = spectrum["wavelength"].to_numpy() / (1 + z)
        # NaN outside the spectrum's wavelength range, and next to unusable bins, so those don't count in the median.
        resampled[i] = np.interp(rest_grid, wavelength, flux / median, left=np.nan, right=np.nan)

# Take the median only at wavelengths covered by at least one spectrum.
covered = ~np.isnan(resampled).all(axis=0)
stack = np.full(rest_grid.size, np.nan)
stack[covered] = np.nanmedian(resampled[:, covered], axis=0)
```

We plot the stack, with some of the emission lines that the paper identifies.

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
    "[S III]": 9533,
}

fig, ax = plt.subplots(figsize=(12, 5))
ax.plot(rest_grid, stack, lw=0.8)
for name, line_wavelength in lines.items():
    ax.axvline(line_wavelength, color="gray", ls=":", lw=0.8)
    ax.text(
        line_wavelength, 1.01, name, transform=ax.get_xaxis_transform(),
        ha="center", va="bottom", fontsize=8, rotation=90,
    )
ax.set_xlabel("Rest-frame wavelength (Angstrom)")
ax.set_ylabel("Normalized flux")
plt.tight_layout()
plt.show()
```

H$\alpha$+[N II] is the strongest line, as expected for a sample selected for its bright H$\alpha$ line, and weaker lines such as [Ne III], He I, and [O I], which are hard to see in a single spectrum, are also visible.

+++

## 10. Summary

+++

The table below summarizes the queries of this notebook, with their approximate run times with LSDB, and the times that spectrumDM would take for the same spectra at the rates stated in Section 4.

| Case | Starting point | Result | LSDB (10 Dask workers) | spectrumDM: 1 request at a time / 16 at a time |
|---|---|---|---|---|
| 1 | Region of 0.1 degrees in radius (Section 5) | 32,890 spectra | about 1 minute | 3 to 13 hours / 20 to 90 minutes |
| 2 | List of 86 positions (Section 6) | 85 spectra | about 40 seconds | 30 seconds to 2 minutes / 3 to 15 seconds |
| 3 | List of 81 object IDs (Section 7) | 81 spectra | about 2.5 minutes | 30 seconds to 2 minutes / 3 to 15 seconds |
| 4 | Object properties, within 0.4 degrees of the center of EDF-N (Section 8.3) | 1,893 galaxies, without their spectra | less than a minute | n/a: spectrumDM can't select by properties |
| 4 (stack) | The spectra of the same galaxies (Sections 8.4 and 9) | 3,787 spectra of 1,893 galaxies | about 1 minute | 20 minutes to 1.5 hours / 2.5 to 11 minutes |

Whichever case you start from, these make a query faster:

- Open the catalog with only the columns you need (`columns`), and filter the rows when you open it (`search_filter`, `filters`), so that LSDB reads less from each file.
- Before loading, check how many files the query reads (`npartitions`): the time grows with the number of files, rather than the number of spectra (Section 5).
- For a result too large for memory, write it to disk with `write_catalog` instead of loading it (Section 5).
- For only a few spectra, spectrumDM can be quicker than reading whole files of the HATS catalog (Section 4).

+++

## References

- Euclid Collaboration: Fumana et al. 2026, *Euclid Data Release 1 (DR1): SIR spectroscopic calibration*, [arXiv:2611.17305](https://arxiv.org/abs/2611.17305)
- Euclid Collaboration: Le Brun et al. 2026, *Euclid Data Release 1 (DR1): Performance of the redshift measurement and spectroscopic analysis*, [arXiv:2611.17960](https://arxiv.org/abs/2611.17960)
- Euclid Collaboration: Lines et al. 2026, *Euclid Data Release 1 (DR1). Euclid Lens Identification Pipeline and Scientific Exploration (ECLIPSE) A: Strong lens catalogue overview*, [arXiv:2611.15883](https://arxiv.org/abs/2611.15883); catalog on [Zenodo](https://doi.org/10.5281/zenodo.19654904)

## About this notebook

**Updated:** 2026-12-22

**Contact:** [IRSA Helpdesk](https://irsa.ipac.caltech.edu/docs/help_desk.html)

**Runtime:** As of the date above, this notebook takes about 7 minutes to run to completion on Fornax using Server Type: 'Large' (64 GB RAM, 16 CPUs) and the `irsa-tutorials` environment.

**AI Acknowledgement:** This tutorial was developed with the assistance of AI tools.
