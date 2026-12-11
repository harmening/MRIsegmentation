# Changelog

## v1.2 (2026-12-11)
- New fNIRS/DOT pipeline for cedalion (`start_segmentation_cedalion`) with Schaefer parcellation labels
- New exports: MNE-Python subject folder, HArtMuT artefact sourcemodel, SPHARM of the cortex
- New Docker images, one of them running without a MATLAB licence
- New checks on the input image, the tissue masks and the surface meshes
- atra and the new background removal are arguments of the start scripts, both off by default
- CAT12 is installed from its GitHub repository

## v1.1 (2022-11-24)
- Citable through `CITATION.cff` and a Zenodo DOI
- atra: error message when its image list cannot be written, troubleshooting section in the README

## v1.0 (2022-02-09)
- First release: EEG pipeline with atra, SPM12 segmentation, surface and volume meshes, electrode alignment, CAT12 sourcemodel
