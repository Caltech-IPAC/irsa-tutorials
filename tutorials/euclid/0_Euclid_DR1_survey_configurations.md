---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.13
    jupytext_version: 1.16.7
kernelspec:
  display_name: Python 3 (ipykernel)
  language: python
  name: python3
authors:
  - name: Zahra Sattari
  - name: ENSCI team
---

# Euclid DR1: Guide to the Wide and Deep Catalog Tables

+++

## Learning Goals

+++

By the end of this tutorial, you will:
- Understand what the wide, deep, survey, mode, and visits suffixes of the Euclid DR1 catalog table names mean.
- Know which table to use for your science case.
- Find out which MER tables cover a given position on the sky.
- Know how to match sources between tables, and which PHZ and SPE tables go with which MER table.

+++

## Introduction

+++

Euclid launched in July 2023 as a European Space Agency (ESA) mission with involvement by NASA.
The primary science goals of Euclid are to better understand the composition and evolution of the dark Universe.
The Euclid mission is providing space-based imaging and spectroscopy as well as supporting ground-based imaging to achieve these primary goals.
These data are archived by multiple global repositories, including IRSA, where they will support transformational work in many areas of astrophysics.

Euclid Data Release 1 (DR1) is not a single homogeneous data set.
Besides about 1900 sq deg of the Euclid Wide Survey (EWS), it contains the Euclid Deep Survey (EDS) in the three Euclid Deep Fields (North, South, and Fornax), the Euclid auxiliary fields (COSMOS, CDFS, and AEGIS), and several calibration fields and fields observed before the start of the nominal survey.
These data sets differ in depth and in the way they were processed, and some areas of the sky were processed more than once.
For this reason the DR1 catalogs of the MER, PHZ, and SPE processing functions are each split into several tables, one for each *survey configuration*; the suffix at the end of a table name identifies the configuration (Le Brun et al. 2026).

This notebook explains what the survey configurations are and shows, with small queries, how they differ and how to choose among them.
It is the place to start: the other Euclid DR1 notebooks each work with one or two of these tables, and describe their content.

| For... | See |
|---|---|
| The MER mosaics, and the wide and deep tiles they are made on | [MER mosaics](1_Euclid_intro_MER_images.md) |
| The columns of the MER catalog, and how `object_id` is built | [MER catalogs](2_Euclid_intro_MER_catalog.md) |
| The spectra, and the red and blue grisms | [SIR 1D spectra](3_Euclid_intro_1D_spectra.md) |
| The photometric redshifts and classifications | [PHZ catalogs](4_Euclid_intro_PHZ_catalog.md) |
| The spectroscopic redshifts and line measurements | [SPE catalogs](5_Euclid_intro_SPE_catalog.md) |
| These catalogs as HATS Parquet files in the cloud, including the survey configurations that IRSA serves only in that format | [DR1 HATS catalogs](hats-catalogs/1-euclid-dr1-hats-intro.md) |

Further information about Euclid DR1 can be found at https://euclid.caltech.edu/page/euclid-dr1 and in the release overview paper, Euclid Collaboration: Aussel et al. (2026), see the [References](#references) section below.
If you have questions about this notebook, please contact the [IRSA helpdesk](https://irsa.ipac.caltech.edu/docs/help_desk.html).

+++

## The survey configurations at a glance

+++

The table names combine two independent ideas:

* **How the data were processed** (*wide* or *deep*).
  In the *wide* processing, the observations of a field are not stacked to full depth: each pass of Euclid over the field (or, in some calibration fields, each small group of observations) is processed on its own, on the wide MER tiles (tile IDs starting with `102`).
  In the *deep* processing, all of the passes over a field are stacked, on the smaller deep MER tiles (tile IDs starting with `101`); the photometric redshifts come from a dedicated deep pipeline, and the spectroscopic measurements use both the blue and the red grism where available.
  The two tilings and their mosaics are described in the [MER mosaics notebook](1_Euclid_intro_MER_images.md#wide-and-deep-mer-tiles).
* **Which data set the field belongs to** (*survey*, *mode*, or *visits*).
  `survey` means that the table contains one of the two official Euclid surveys, the Wide Survey or the Deep Survey.
  `mode` means that the data were processed in that mode, but are not part of the corresponding survey.
  `visits` is used for the individual passes over the Euclid Deep Fields, each processed on its own in the wide processing.

| Table suffix | What it contains | At IRSA |
|---|---|---|
| `wide_survey` | The Euclid Wide Survey, at its standard depth. | TAP and HATS |
| `deep_survey` | The deep stacks of the Euclid Deep Fields North, South, and Fornax. | TAP and HATS |
| `deep_mode` | Deep stacks of the auxiliary fields COSMOS, CDFS, and AEGIS, which are not part of the Deep Survey. CDFS lies inside the Euclid Deep Field Fornax on the sky, but is stacked separately. | TAP and HATS |
| `wide_mode` | Wide processing of fields outside the Wide Survey: calibration fields and fields observed before the survey started. | TAP and HATS |
| `deep_visits` | Wide processing of each individual pass over the three Euclid Deep Fields (11, 10, and 2 passes over the Deep Fields North, South, and Fornax in DR1). Each pass has the depth of a Wide Survey observation, and a source has one entry per pass. | HATS only |

The PHZ and SPE tables follow the MER configurations, but not with the same suffixes: see [section 6](#euclid-dr1-configs-phz-spe).

Three rules will keep you out of trouble, and the rest of this notebook demonstrates each of them:

1. **Do not concatenate tables of different survey configurations.** Some areas of the sky are in two of them, and you would count their sources twice.
2. **Do not match sources between survey configurations with `object_id`.** The same galaxy has a different `object_id` in each configuration. Match by position instead.
3. **Join the PHZ and SPE tables only to the MER table of the same survey configuration.**

```{note}
This notebook queries IRSA's TAP service, which has the first four survey configurations, and demonstrates those.
The fifth, `deep_visits`, is served by IRSA as HATS Parquet catalogs only, together with a few PHZ and SPE tables that are not in TAP ([section 6](#euclid-dr1-configs-phz-spe)).
The [DR1 HATS catalogs notebook](hats-catalogs/1-euclid-dr1-hats-intro.md) lists them and shows how to read them.
```

+++

## Imports

```{important}
We rely on ``astroquery`` features that have been recently added, so please make sure you have version v0.4.10 or newer installed.
```

```{code-cell} ipython3
# Uncomment the next line to install dependencies if needed
# !pip install numpy matplotlib scipy astropy 'astroquery>=0.4.10' 'mocpy[plots]'
```

```{code-cell} ipython3
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.utils.data import download_file
from astropy.wcs import WCS
from astroquery.ipac.irsa import Irsa
from mocpy import MOC
```

## 1. List the DR1 catalog tables at IRSA and group them by survey configuration

+++

We ask IRSA's TAP service for the names of all of the Euclid DR1 catalog tables, and sort them by processing function (MER, PHZ, or SPE) and by the survey configuration at the end of their names.

```{code-cell} ipython3
tables = Irsa.query_tap("SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE 'euclid_dr1_%'").to_table()
table_names = sorted(str(name) for name in tables['table_name'])
print(f"{len(table_names)} Euclid DR1 catalog tables")

# The survey configurations, in the order in which we print them
configs = ['wide_survey', 'wide_mode', 'deep_survey', 'deep_mode', 'wide', 'deep']


def get_config(table_name):
    """Return the survey configuration at the end of a DR1 table name."""
    name = table_name.removesuffix('_photometry')
    for config in configs:
        if name.endswith('_' + config):
            return config
    return 'other'


for function, label in [('_mer_', 'MER'), ('_phz_', 'PHZ'), ('_spectro_', 'SPE')]:
    print(label)
    for config in configs:
        names = [name for name in table_names if function in name and get_config(name) == config]
        if names:
            print(f"  {config}")
            for name in names:
                print(f"    {name}")
```

MER has four survey configurations in TAP.
The two deep configurations each come with a companion `_photometry` table, which holds the additional external bands that are only available in the deep and auxiliary fields (for example Spitzer/IRAC, GALEX, VISTA, and the Subaru intermediate bands); the wide configurations have no such companion.
PHZ has only two, `wide` and `deep_survey`, and SPE has `wide_survey` and `deep`.
We will see in [section 6](#euclid-dr1-configs-phz-spe) what these contain.

```{tip}
The four MER tables have the same columns, so a query written for one of them runs on the others.
The same is true for the SPE tables.
The PHZ tables differ, because the `wide` and `deep_survey` ones are made by different pipelines.
```

+++

(euclid-dr1-configs-sky)=
## 2. Where on the sky is each survey configuration?

+++

IRSA provides the sky coverage of each of the four MER tables as a Multi-Order Coverage map (MOC).
A MOC describes an area of the sky as a list of HEALPix cells, and the `mocpy` package can compute areas and overlaps and test whether a position is covered.
We read the four MOCs from IRSA's cloud bucket.

```{note}
Everything in this section is for the MER tables only: the areas, the overlaps, the maps, and the position look-up.
There are no such coverage maps for the individual PHZ and SPE tables.
A PHZ or SPE table only has entries for sources of the MER tables it is joined to ([section 6](#euclid-dr1-configs-phz-spe)), so it has none where those MER tables have no coverage.
```

```{code-cell} ipython3
mer_configs = ['wide_survey', 'wide_mode', 'deep_survey', 'deep_mode']
moc_url = 'https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/MOC/euclid_dr1_mer_catalogue_{}.moc.fits'

mocs = {config: MOC.from_fits(download_file(moc_url.format(config), cache=True)) for config in mer_configs}
```

### Area of each survey configuration

```{code-cell} ipython3
full_sky = 4 * np.pi * u.sr


def moc_area(moc):
    """Area of a MOC in square degrees."""
    return (moc.sky_fraction * full_sky).to_value(u.deg**2)


for config in mer_configs:
    print(f"{config:12s} {moc_area(mocs[config]):8.1f} sq deg")
```

The `wide_survey` table covers about 2020 sq deg, more than the approximately 1900 sq deg usually quoted for the Wide Survey in DR1, because the quoted area depends on the data product (Table 3 of Aussel et al. 2026).

### Overlaps between the survey configurations

The survey configurations are not disjoint. We compute the area shared by each pair of tables.

```{code-cell} ipython3
for i, config1 in enumerate(mer_configs):
    for config2 in mer_configs[i + 1:]:
        overlap = moc_area(mocs[config1].intersection(mocs[config2]))
        if overlap > 0:
            print(f"{config1:12s} and {config2:12s} share {overlap:6.2f} sq deg")
```

About half of the Deep Survey area is also in the Wide Survey table: this is mostly the Euclid Deep Field South, which lies inside the Wide Survey footprint.
The Euclid Deep Fields North and Fornax have no Wide Survey catalog in DR1, except along their edges.
The smaller overlaps are the self-calibration field inside the Euclid Deep Field North (`wide_mode` and `deep_survey`) and the CDFS inside the Euclid Deep Field Fornax (`deep_survey` and `deep_mode`).
These are the areas where concatenating two tables counts the sources twice.

### The fields in the smaller tables

The `deep_survey`, `deep_mode`, and `wide_mode` tables each consist of a few separate fields.
We split their MOCs into connected pieces and print the position and area of the larger ones.

```{code-cell} ipython3
for config in ['deep_survey', 'deep_mode', 'wide_mode']:
    print(config)
    for piece in mocs[config].split(include_indirect_neighbours=True):
        area = moc_area(piece)
        if area > 0.5:
            center = piece.barycenter()
            print(f"  RA = {center.ra.deg:6.2f}, Dec = {center.dec.deg:6.2f}: {area:5.1f} sq deg")
```

The three `deep_survey` fields are the Euclid Deep Fields North, South, and Fornax, and the three `deep_mode` fields are AEGIS, COSMOS, and CDFS.

The six `wide_mode` fields are calibration fields and fields observed before the nominal survey started:

| RA, Dec (deg) | Field | What it is |
|---|---|---|
| 268.8, +65.2 | SELFCAL | The self-calibration field, inside the Euclid Deep Field North. The calibration block F-014 was observed at the center of the same field. |
| 14.0, -70.3 | PN | The field of the planetary nebula SMC-SMP-20, used for the wavelength calibration. |
| 355.8, -31.2 | ILS-WAVES-S | The field of the Independent Legacy Scientists, in the area of the WAVES-South survey. |
| 9.9, +4.3 | SSO-ECLIPTIC | The Euclid Ecliptic Survey, a field on the ecliptic for Solar System objects. |
| 214.9, +43.7 | EMDS-HSC-HL-3 | A field of the Euclid Medium-Deep Survey. |
| 230.2, +43.5 | EMDS-HSC-HL-4 | A field of the Euclid Medium-Deep Survey. |

The last four were observed during the thermal stabilization periods of the phase diversity calibration campaign, between December 2023 and February 2024.
The field names are those of Table 5 of Kümmel et al. (2026); their positions are given in Tables 2 and 5 of Tereno et al. (2026).

### Map of the survey configurations

We draw the four MOCs on the whole sky, and then zoom in on the three Euclid Deep Fields, where the configurations overlap.

```{code-cell} ipython3
colors = {'wide_survey': 'lightgray', 'wide_mode': 'tab:orange', 'deep_survey': 'tab:blue', 'deep_mode': 'tab:red'}
# Draw the small tables last, so that they are not hidden by the large ones
draw_order = ['wide_survey', 'deep_survey', 'wide_mode', 'deep_mode']
legend_handles = [Patch(color=colors[config], alpha=0.8, label=config) for config in mer_configs]


def make_wcs(center, fov, projection='TAN', npix=600):
    """Return a WCS for a square image of width fov (in deg) around a position."""
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = [f'RA---{projection}', f'DEC--{projection}']
    wcs.wcs.crval = [center.ra.deg, center.dec.deg]
    wcs.wcs.crpix = [npix / 2 + 0.5, npix / 2 + 0.5]
    wcs.wcs.cdelt = [-fov / npix, fov / npix]
    wcs.pixel_shape = (npix, npix)
    return wcs


def draw_mocs(ax, wcs, npix=600):
    """Fill the four MER MOCs on a WCSAxes."""
    for config in draw_order:
        mocs[config].fill(ax=ax, wcs=wcs, color=colors[config], alpha=0.7, linewidth=0)
    ax.set_xlim(0, npix)
    ax.set_ylim(0, npix)
    ax.grid(color='gray', alpha=0.3)
    ax.set_xlabel('RA')
    ax.set_ylabel('Dec')
```

```{code-cell} ipython3
wcs_sky = make_wcs(SkyCoord(ra=0, dec=0, unit='deg'), fov=340, projection='AIT', npix=1200)

fig = plt.figure(figsize=(12, 6))
ax = fig.add_subplot(1, 1, 1, projection=wcs_sky)
for config in draw_order:
    mocs[config].fill(ax=ax, wcs=wcs_sky, color=colors[config], alpha=0.8, linewidth=0)
ax.set_xlim(0, 1200)
ax.set_ylim(300, 900)
ax.coords[0].set_ticks(spacing=30 * u.deg)
ax.coords[1].set_ticks(spacing=30 * u.deg)
ax.grid(color='gray', alpha=0.3)

# The frame of an all-sky map has no tick labels, so we write the coordinates on the grid lines
world = ax.get_transform('world')
for ra in range(0, 360, 30):
    ax.text(ra, -1, f'{ra}°', transform=world, ha='center', va='top', fontsize=9, color='dimgray')
for dec in [-60, -30, 30, 60]:
    ax.text(179.9, dec, f'{dec:+d}° ', transform=world, ha='right', va='center', fontsize=9, color='dimgray')

ax.set_xlabel('RA')
ax.set_ylabel('Dec')
ax.legend(handles=legend_handles, loc='lower right')
ax.set_title('Sky coverage of the four Euclid DR1 MER catalog tables')
plt.show()
```

The Wide Survey table dominates the map; the other three tables are small patches.
Now the three Euclid Deep Fields:

```{code-cell} ipython3
deep_fields = {'Euclid Deep Field North': SkyCoord(ra=269.73, dec=66.02, unit='deg'),
               'Euclid Deep Field South': SkyCoord(ra=61.24, dec=-48.42, unit='deg'),
               'Euclid Deep Field Fornax': SkyCoord(ra=52.93, dec=-28.09, unit='deg')}

fig = plt.figure(figsize=(15, 5))
for i, (name, center) in enumerate(deep_fields.items()):
    wcs_field = make_wcs(center, fov=9)
    ax = fig.add_subplot(1, 3, i + 1, projection=wcs_field)
    draw_mocs(ax, wcs_field)
    ax.set_title(name)
    if i == 0:
        ax.legend(handles=legend_handles, loc='lower left', fontsize=8)
plt.tight_layout()
plt.show()
```

The panels show the overlaps computed above: the `wide_mode` self-calibration field inside the Deep Field North, the Wide Survey over the Deep Field South, and the `deep_mode` field CDFS inside the Deep Field Fornax.

### Which MER tables cover my position?

The MOCs answer this question without querying the catalogs.
The examples include the Euclid Deep Fields, the auxiliary fields, and a field of the Rubin Observatory Data Preview 2 (DP2).

```{code-cell} ipython3
def which_configs(coord):
    """Return the MER survey configurations that cover a position."""
    coords = SkyCoord([coord.ra], [coord.dec])
    return [config for config in mer_configs if mocs[config].contains_skycoords(coords)[0]]


positions = {'A Wide Survey position': SkyCoord(ra=90.7299, dec=-45.3529, unit='deg'),
             'NGC 6505 (Deep Field North)': SkyCoord(ra=267.78, dec=65.53, unit='deg'),
             'Deep Field South': SkyCoord(ra=61.24, dec=-48.42, unit='deg'),
             'CDFS (in Deep Field Fornax)': SkyCoord(ra=53.12, dec=-27.80, unit='deg'),
             'COSMOS': SkyCoord(ra=150.12, dec=2.21, unit='deg'),
             'AEGIS': SkyCoord(ra=214.83, dec=52.83, unit='deg'),
             'Rubin DP2 deep drilling field EDFS a': SkyCoord(ra=59.2, dec=-49.2, unit='deg'),
             'M31 (not in DR1)': SkyCoord(ra=10.685, dec=41.269, unit='deg')}

for name, coord in positions.items():
    print(f"{name:38s} {', '.join(which_configs(coord)) or 'none'}")
```

The Rubin position is the center of one of the two pointings with which Rubin covers the Euclid Deep Field South as a deep drilling field ([Rubin DP2 observations](https://dp2.lsst.io/overview/observations.html)); it is in both the Wide Survey and the Deep Survey tables.

Whether a position also has photometric redshifts or spectroscopic measurements depends on the survey configuration: see [section 6](#euclid-dr1-configs-phz-spe).

```{tip}
A cone search of the `wide_survey` table returns nothing in most of the Euclid Deep Fields North and Fornax, because these two fields have no Wide Survey catalog in DR1.
Their catalogs at the depth of the Wide Survey are the `deep_visits` tables, which IRSA serves as HATS catalogs.
```

+++

## 3. The same sky at two depths: the Wide Survey and the Deep Survey

+++

The Euclid Deep Field South is in both the `wide_survey` and the `deep_survey` tables.
We search the two MER tables around the same position, with the same query.
We run the cone searches asynchronously (`async_job=True`), so that they do not time out when the IRSA services are busy.

```{code-cell} ipython3
columns = ['object_id', 'ra', 'dec', 'tileid', 'patch_id_list', 'calblock_id_list',
           'flux_vis_2fwhm_aper', 'fluxerr_vis_2fwhm_aper']


def search_cone(config, coord, radius):
    """Search one of the MER tables around a position."""
    adql = (f"SELECT {', '.join(columns)} "
            f"FROM euclid_dr1_mer_catalogue_{config} "
            "WHERE CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {coord.ra.deg}, {coord.dec.deg}, {radius.to_value(u.deg)})) = 1")
    result = Irsa.query_tap(adql, async_job=True).to_table()

    # VIS aperture magnitude and signal-to-noise ratio; fluxes are in microJansky
    flux = np.ma.filled(result['flux_vis_2fwhm_aper'].astype(float), np.nan)
    flux_err = np.ma.filled(result['fluxerr_vis_2fwhm_aper'].astype(float), np.nan)
    with np.errstate(invalid='ignore', divide='ignore'):
        result['mag_vis'] = np.where(flux > 0, -2.5 * np.log10(flux) + 23.9, np.nan)
        result['snr_vis'] = flux / flux_err
    return result


coord_edfs = SkyCoord(ra=61.24, dec=-48.42, unit='deg')
radius = 0.05 * u.deg

wide = search_cone('wide_survey', coord_edfs, radius)
deep = search_cone('deep_survey', coord_edfs, radius)
print(f"wide_survey: {len(wide)} sources, in tile(s) {np.unique(wide['tileid']).tolist()}")
print(f"deep_survey: {len(deep)} sources, in tile(s) {np.unique(deep['tileid']).tolist()}")
```

The deep table has almost twice as many sources in the same area, and its tile IDs start with `101` instead of `102`.

We compare the number counts of the two catalogs.

```{code-cell} ipython3
bins = np.arange(18, 29.01, 0.25)
fig, ax = plt.subplots(figsize=(7, 5))
ax.hist(wide['mag_vis'], bins=bins, histtype='step', color='gray', linewidth=2, label='wide_survey')
ax.hist(deep['mag_vis'], bins=bins, histtype='step', color='tab:blue', linewidth=2, label='deep_survey')
ax.set_yscale('log')
ax.set_xlabel('VIS magnitude in a 2 FWHM aperture (AB)')
ax.set_ylabel('Number of sources per bin')
ax.set_title('Same area of the Euclid Deep Field South')
ax.legend(loc='upper left')
plt.show()
```

The two catalogs agree at bright magnitudes, and the deep one continues about one magnitude fainter.
The Deep Field South has been observed 10 times in DR1, out of the 45 passes planned in total.
The Deep Fields North and Fornax are at 11 of 40 and 2 of 52 passes (Table 1 of Tereno et al. 2026), so the Deep Survey will become much deeper in later releases.

+++

## 4. `object_id` is not shared between survey configurations

+++

It is tempting to match the wide and deep catalogs with `object_id`. Let's try.

```{code-cell} ipython3
common_ids = np.intersect1d(np.array(wide['object_id']), np.array(deep['object_id']))
print(f"object_id values in both catalogs: {len(common_ids)}")
```

None of the identifiers are shared, although the two catalogs contain the same galaxies.
The MER `object_id` is built from the position measured in each processing (see the [MER catalogs notebook](2_Euclid_intro_MER_catalog.md)), which differs slightly from one processing to the next.
To match sources between survey configurations, we therefore match by position:

```{code-cell} ipython3
coords_wide = SkyCoord(ra=wide['ra'], dec=wide['dec'], unit='deg')
coords_deep = SkyCoord(ra=deep['ra'], dec=deep['dec'], unit='deg')

index, separation, _ = coords_wide.match_to_catalog_sky(coords_deep)
matched = separation < 0.5 * u.arcsec
print(f"{np.sum(matched)} of the {len(wide)} wide sources have a deep counterpart within 0.5 arcsec")
print(f"Median separation: {np.median(separation[matched]).to_value(u.arcsec):.3f} arcsec")

same_id = wide['object_id'][matched] == deep['object_id'][index[matched]]
print(f"Matched pairs with the same object_id: {np.sum(same_id)}")
```

Most of the wide sources have a deep counterpart within a few hundredths of an arcsecond, and not a single pair has the same `object_id`.
We compare the two measurements of the matched sources:

```{code-cell} ipython3
mag_wide = wide['mag_vis'][matched]
mag_deep = deep['mag_vis'][index[matched]]
snr_ratio = deep['snr_vis'][index[matched]] / wide['snr_vis'][matched]

fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
axes[0].scatter(mag_deep, mag_wide - mag_deep, s=3, color='k', alpha=0.4)
axes[0].axhline(0, color='tab:blue')
axes[0].set_xlim(16, 29)
axes[0].set_ylim(-1, 1)
axes[0].set_xlabel('VIS magnitude in the deep catalog')
axes[0].set_ylabel('Wide - deep magnitude')

axes[1].scatter(mag_deep, snr_ratio, s=3, color='k', alpha=0.4)
axes[1].axhline(np.nanmedian(snr_ratio), color='tab:blue',
                label=f"Median = {np.nanmedian(snr_ratio):.1f}")
axes[1].set_xlim(16, 29)
axes[1].set_ylim(0, 8)
axes[1].set_xlabel('VIS magnitude in the deep catalog')
axes[1].set_ylabel('Deep / wide signal-to-noise ratio')
axes[1].legend()
plt.show()
```

The magnitudes of the two catalogs agree, and the deep measurement of the same source has a higher signal-to-noise ratio.

```{warning}
A join on `object_id` between tables of different survey configurations returns nothing, or, rarely, a chance coincidence with a different source.
```

+++

## 5. Repeated observations: the `wide_mode` table

+++

In the `wide_survey` and `deep_survey` tables each source appears once (apart from a very small number of duplicates at the tile borders; see the release notes of the DR1 Explanatory Supplement).
This is not the case everywhere in `wide_mode`: the data of the self-calibration field, which Euclid observes repeatedly, were divided into 16 parts covering the same field, and each part was processed and cataloged on its own (Table 5 of Kümmel et al. 2026), so that the field has many entries for each source.
The `deep_visits` tables behave in the same way, with one entry per pass over a Euclid Deep Field.
Repeated `object_id` values in the other DR1 catalogs are discussed in the [DR1 HATS catalogs notebook](hats-catalogs/1-euclid-dr1-hats-intro.md).

We search the `wide_mode` table around the galaxy NGC 6505, which lies in the self-calibration field inside the Euclid Deep Field North, with a small radius.

```{code-cell} ipython3
coord_ngc6505 = SkyCoord(ra=267.78, dec=65.53, unit='deg')
radius_small = 0.03 * u.deg

wide_mode = search_cone('wide_mode', coord_ngc6505, radius_small)
deep_edfn = search_cone('deep_survey', coord_ngc6505, radius_small)
print(f"wide_mode:   {len(wide_mode)} rows")
print(f"deep_survey: {len(deep_edfn)} rows")
```

The `wide_mode` table has about fifteen times more rows than the Deep Survey table in the same area.
The column `patch_id_list` identifies the part of the data (the survey *patch* or the observation) that a row comes from:

```{code-cell} ipython3
patches = np.array(wide_mode['patch_id_list']).astype(str)
patch_values, patch_counts = np.unique(patches, return_counts=True)
print(f"{len(patch_values)} different values:")
for value, count in zip(patch_values, patch_counts):
    print(f"  patch_id_list = {value:10s} {count} rows")
```

The same area has been cataloged 16 times.
As between survey configurations, the same source has a different `object_id` each time:

```{code-cell} ipython3
first = wide_mode[patches == patch_values[0]]
second = wide_mode[patches == patch_values[1]]

coords_first = SkyCoord(ra=first['ra'], dec=first['dec'], unit='deg')
coords_second = SkyCoord(ra=second['ra'], dec=second['dec'], unit='deg')
index2, separation2, _ = coords_first.match_to_catalog_sky(coords_second)
matched2 = separation2 < 0.5 * u.arcsec

print(f"{np.sum(matched2)} sources of the first part are also in the second one")
same_id2 = first['object_id'][matched2] == second['object_id'][index2[matched2]]
print(f"Matched pairs with the same object_id: {np.sum(same_id2)}")
```

The sources of one part that have no counterpart in the other are mostly uncertain detections, with a higher `spurious_prob` than the matched ones, and the match is worst close to NGC 6505 itself.
To work with the `wide_mode` table in the self-calibration field, select a single value of `patch_id_list`, so that each source appears once:

```{code-cell} ipython3
single = wide_mode[patches == patch_values[0]]
print(f"One value of patch_id_list: {len(single)} rows, {len(np.unique(np.array(single['object_id'])))} different object_id values")
```

The other five `wide_mode` fields (see [section 2](#the-fields-in-the-smaller-tables)) do not show this at the positions tested for this notebook.
There each source has one entry, and no selection is needed: `patch_id_list` has a single value in the PN field, and is empty in the four fields of the phase diversity calibration campaign.
Most of the `wide_mode` fields are deeper than the Wide Survey; only the PN field is at the same depth (Table 5 of Kümmel et al. 2026).

```{warning}
In the `wide_mode` table, `object_id` alone does not identify a row uniquely over the whole table; the pair (`object_id`, `patch_id_list`) does.
```

### The same can happen in `deep_mode`: COSMOS

The `deep_mode` table is not free of this either.
We repeat the test in COSMOS:

```{code-cell} ipython3
cosmos = search_cone('deep_mode', positions['COSMOS'], radius_small)
cosmos_patches = np.array(cosmos['patch_id_list']).astype(str)
cosmos_calblocks = np.array(cosmos['calblock_id_list']).astype(str)
cosmos_values = np.unique(cosmos_patches)
print(f"deep_mode in COSMOS: {len(cosmos)} rows")
for value in cosmos_values:
    selected = cosmos_patches == value
    print(f"  patch_id_list = {value:8s} calblock_id_list = {cosmos_calblocks[selected][0]:18s} {np.sum(selected)} rows, "
          f"median VIS flux error {np.ma.median(cosmos['fluxerr_vis_2fwhm_aper'][selected]):.4f} microJansky")

# Match the rows of the first value of patch_id_list to those of the second one
coords_a = SkyCoord(cosmos['ra'], cosmos['dec'], unit='deg')[cosmos_patches == cosmos_values[0]]
coords_b = SkyCoord(cosmos['ra'], cosmos['dec'], unit='deg')[cosmos_patches == cosmos_values[-1]]
_, sep_cosmos, _ = coords_a.match_to_catalog_sky(coords_b)
print(f"{np.sum(sep_cosmos < 0.5 * u.arcsec)} of the {len(coords_a)} rows of the first one have a counterpart in the second one")
```

In DR1, COSMOS has two deep stacks, made from observations of two different epochs, so most of its sources appear twice in `deep_mode`.
The column `calblock_id_list` tells them apart: `CALBLOCK-PV-005` is the observation of COSMOS made during the performance verification phase, before the survey started (observation 65879 in Table 1 of Aussel et al. 2026), and `CALBLOCK-F-005` is the calibration block observed during the survey.
The two are independent catalogs of the same field, on the same deep tiles and with the same bands, and they differ slightly in depth.
As in the self-calibration field, select one of them, with either `patch_id_list` or `calblock_id_list`.
The other two `deep_mode` fields, CDFS and AEGIS, have a single value of `patch_id_list` and of `calblock_id_list` at the positions tested for this notebook, and each source appears once.

+++

(euclid-dr1-configs-phz-spe)=
## 6. Which PHZ and SPE tables go with which MER table?

+++

The PHZ (photometric redshift) and SPE (spectroscopic) tables are joined to the MER catalog on `object_id`.
Since `object_id` values are specific to a survey configuration, a PHZ or SPE table only matches the MER table of the same processing.
The suffixes of the PHZ and SPE tables do not tell which one that is, so we test it:
for a small area in each MER configuration, we count how many of the MER sources are found in each of the PHZ and SPE tables, with one query per area.

```{code-cell} ipython3
companions = {'PHZ wide': 'euclid_dr1_phz_photo_z_wide',
              'PHZ deep_survey': 'euclid_dr1_phz_photo_z_deep_survey',
              'SPE wide_survey': 'euclid_dr1_spectro_z_spe_quality_wide_survey',
              'SPE deep': 'euclid_dr1_spectro_z_spe_quality_deep'}

test_areas = [('wide_survey', 'Deep Field South', coord_edfs),
              ('deep_survey', 'Deep Field South', coord_edfs),
              ('wide_mode', 'Deep Field North', coord_ngc6505),
              ('deep_mode', 'CDFS', positions['CDFS (in Deep Field Fornax)']),
              ('deep_mode', 'COSMOS', positions['COSMOS']),
              ('deep_mode', 'AEGIS', positions['AEGIS'])]
radius_test = 0.02 * u.deg


def count_sources(config, coord, radius):
    """Count the MER sources in a cone, and those that are also in each companion table."""
    # One query per MER table: a LEFT JOIN keeps all of the MER sources,
    # and COUNT only counts those that have an entry in the companion table
    counts = ["COUNT(DISTINCT mer.object_id) AS n_mer"]
    joins = []
    for i, companion in enumerate(companions.values()):
        counts.append(f"COUNT(DISTINCT t{i}.object_id) AS n{i}")
        joins.append(f"LEFT JOIN {companion} AS t{i} ON mer.object_id = t{i}.object_id")
    adql = (f"SELECT {', '.join(counts)} "
            f"FROM euclid_dr1_mer_catalogue_{config} AS mer {' '.join(joins)} "
            "WHERE CONTAINS(POINT('ICRS', mer.ra, mer.dec), "
            f"CIRCLE('ICRS', {coord.ra.deg}, {coord.dec.deg}, {radius.to_value(u.deg)})) = 1")
    return [int(n) for n in Irsa.query_tap(adql, async_job=True).to_table()[0]]


rows = []
for config, field, coord in test_areas:
    n_mer, *n_companions = count_sources(config, coord, radius_test)
    rows.append({'MER table': config, 'Field': field, 'MER sources': n_mer, **dict(zip(companions, n_companions))})

matches = Table(rows)
matches.pprint(max_width=-1)
```

Each row is a MER table, and the last four columns give the number of its sources that are found in each PHZ or SPE table.
The result is:

| MER table | PHZ tables to join | SPE tables to join |
|---|---|---|
| `wide_survey` | `..._wide` | `..._wide_survey` |
| `deep_survey` | `..._deep_survey` | `..._deep` |
| `deep_mode` | none in TAP | `..._deep` for CDFS and COSMOS; none for AEGIS |
| `wide_mode` | none in TAP | none in TAP |

Two points are easy to miss:

* The SPE `deep` tables contain more than the Deep Survey: they also have the spectroscopic measurements of the deep processing of CDFS and COSMOS, two `deep_mode` fields. AEGIS has no ground-based data in DR1 (Table 5 of Kümmel et al. 2026), and it has neither SPE measurements nor entries in the `deep_mode_photometry` table.
* A MER table and a PHZ or SPE table of the other processing have no sources in common. Such a join runs without an error and returns an empty table.

The tables that are missing here are served by IRSA as HATS catalogs only, and are not tested in this notebook: the MER, PHZ, and SPE `deep_visits` tables, which belong together; the PHZ `deep_mode` tables; and the SPE `wide` tables, which contain all of the single-pass observations, including the Wide Survey, the passes over the Euclid Deep Fields, and some calibration fields (Le Brun et al. 2026).
See the [DR1 HATS catalogs notebook](hats-catalogs/1-euclid-dr1-hats-intro.md).

<!-- TODO: update this section and the table above if the PHZ deep_mode, SPE wide, and deep_visits tables become available in TAP. -->

+++

## 7. Summary: choosing a table

+++

| If you want... | Use |
|---|---|
| The standard Euclid survey: a uniform sample over a large area | `wide_survey` |
| The faintest sources in the Euclid Deep Fields North, South, or Fornax | `deep_survey` |
| Sources in COSMOS, CDFS, or AEGIS | `deep_mode`; in COSMOS, one value of `patch_id_list` at a time. In COSMOS and CDFS, the companion table `deep_mode_photometry` has the additional external bands |
| A source in the Deep Field North or Fornax at the depth of the Wide Survey, or the individual passes over a Deep Field | `deep_visits` (HATS only), one pass (`patch_id_list`) at a time |
| Repeated measurements of the self-calibration field | `wide_mode`, one value of `patch_id_list` at a time |
| Sources in one of the other calibration fields or fields observed before the survey started | `wide_mode` |
| To know which MER tables cover a position | The MOCs of [section 2](#euclid-dr1-configs-sky) |
| The PHZ and SPE tables that go with a MER table | The table of [section 6](#euclid-dr1-configs-phz-spe) |

Keep in mind, besides the three rules at the top of this notebook:

* **The depth is not the only difference between wide and deep.**
  The deep photometric redshifts come from a different pipeline and their tables have different columns; their probability distributions are too narrow in DR1 (Hartley et al. 2026; see the [PHZ catalogs notebook](4_Euclid_intro_PHZ_catalog.md)).
  The deep spectroscopic measurements can combine the blue and the red grism, while the Wide Survey only has the red grism (see the [SIR 1D spectra notebook](3_Euclid_intro_1D_spectra.md) and the [SPE catalogs notebook](5_Euclid_intro_SPE_catalog.md)).
* **The Deep Survey is not uniform.** The three Deep Fields have not been observed the same number of times in DR1.
* **"Deep" is a way of processing, not a depth.** Each `deep_mode` field has its own depth, set by the number of times it was observed.

+++

## References

- Euclid Collaboration: Aussel, H., et al. 2026, *Euclid First Data Release 1 (DR1) - Data release overview*, [arXiv:2611.16510](https://arxiv.org/abs/2611.16510) (the DR1 data sets and their processing)
- Euclid Collaboration: Kümmel, M., et al. 2026, *Euclid Data Release 1 (DR1): The MERge processing*, [arXiv:2611.17832](https://arxiv.org/abs/2611.17832) (the wide and deep tiling; Table 5 lists the DR1 fields)
- Euclid Collaboration: Hartley, W. G., et al. 2026, *Euclid Data Release 1 (DR1): Photometric-redshift pipeline overview and validation*, [arXiv:2611.15987](https://arxiv.org/abs/2611.15987)
- Euclid Collaboration: Le Brun, V., et al. 2026, *Euclid Data Release 1 (DR1): Performance of the redshift measurement and spectroscopic analysis*, [arXiv:2611.17960](https://arxiv.org/abs/2611.17960) (defines the survey configurations of the SPE tables)
- Euclid Collaboration: Tereno, I., et al. 2026, *Euclid Data Release 1 (DR1): The Euclid surveys at DR1*, [arXiv:2611.17040](https://arxiv.org/abs/2611.17040)
- [Euclid DR1 Explanatory Supplement](https://euclid.esac.esa.int/dr/dr1/expsup/) and [Data Product Description Document](https://euclid.esac.esa.int/dr/dr1/dpdd/)
- [Euclid Archive at IRSA User Guide](https://irsa.ipac.caltech.edu/euclid-archive-documentation/)
- Euclid Data Release 1, 2026, [doi:10.57780/esa-d079c51](https://doi.org/10.57780/esa-d079c51)

## About this Notebook

**Updated**: 2026-12-14

**Contact:** [the IRSA Helpdesk](https://irsa.ipac.caltech.edu/docs/help_desk.html) with questions or reporting problems.

**Runtime:** As of the date above, this notebook takes from about 2 minutes to 20 minutes or more, depending on the load of the IRSA services, to run to completion on a machine with 8GB RAM and 4 CPU. Nearly all of that time is spent waiting for the TAP queries.
