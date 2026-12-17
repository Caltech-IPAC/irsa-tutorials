# Euclid Tutorial Notebooks

[Euclid](https://irsa.ipac.caltech.edu/Missions/euclid.html) launched in July 2023 with the primary science goals of better understanding the composition and evolution of the dark Universe.
It carries two instruments: the VISible instrument (VIS) and the Near-Infrared Spectrometer and Photometer (NISP).

[Quick Release 1 (Q1)](https://irsa.ipac.caltech.edu/data/Euclid/docs/overview_q1.html) was released in March 2025 and consists of approximately 35 TB of imaging, spectroscopy, and catalogs, covering four non-contiguous fields totaling 63 square degrees.
Data products include MERged mosaics of calibrated and stacked frames; combined infrared spectra (SIR); and catalogs of MER objects, photometric redshifts and classifications (PHZ), and spectroscopic redshifts and line measurements (SPE).

Data Release 1 (DR1) comprises about 1900 square degrees of imaging, spectroscopy, and catalogs from the Euclid Wide Survey and the Euclid Deep Survey, reprocessed with updated pipelines and calibrations, including the Q1 areas.
The release is described in [Euclid Collaboration: Aussel et al. (2026)](https://arxiv.org/abs/2611.16510).
The notebooks below are being updated from Q1 to DR1; the title of each notebook says which release it uses.

Data products include:
- MER (merged) mosaic images of calibrated and stacked frames;
- SIR combined infrared spectra;
- Catalogs of MER objects, photometric redshifts and classifications (PHZ), and spectroscopic redshifts and line measurements (SPE);
- Merged Objects Catalog (created by IRSA) containing the MER, PHZ, and SPE catalogs in a single HATS Catalog.

```{notebook-gallery} notebook_metadata.yml
tutorials/euclid/1_Euclid_intro_MER_images.md
tutorials/euclid/3_Euclid_intro_1D_spectra.md
tutorials/euclid/2_Euclid_intro_MER_catalog.md
tutorials/euclid/4_Euclid_intro_PHZ_catalog.md
tutorials/euclid/5_Euclid_intro_SPE_catalog.md
tutorials/euclid/hats-catalogs/1-euclid-dr1-hats-intro.md
tutorials/euclid/hats-catalogs/2-euclid-dr1-hats-bulk-spectra.md
tutorials/euclid/hats-catalogs/1-euclid-q1-hats-intro.md
tutorials/euclid/hats-catalogs/4-euclid-q1-hats-magnitudes.md
tutorials/euclid/euclid-cloud-access.md
tutorials/euclid/euclid_clusters_tutorial.md
tutorials/euclid/Euclid_ERO.md
```