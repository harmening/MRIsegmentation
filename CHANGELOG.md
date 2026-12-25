# Changelog

## v1.3.0 (2026-12-24)
- fNIRS/DOT pipeline: new last step `export_segmentation` writes masks, scalp and cortex surfaces, `parcels.json`, the deformation fields and `segmentation.json` to `segmentation/` beside the MRI scan, named after the scan and on its grid; after background removal it crops the masks and `iy_` back to that grid, shifts the surface vertices and clips the scalp to the volume of the scan

## v1.2.2 (2026-12-23)
- fNIRS/DOT pipeline: inflated cortex as `cortex_inflated.obj`, with the vertex order and faces of `mask_brain.obj`; the option `inflated_surface` of `label_subject_and_write_json` chooses the surface that is inflated (default `white`)
- fNIRS/DOT pipeline: each cortex vertex gets the parcel label of the nearest fsaverage vertex, with both spheres scaled to unit length; v1.2 and v1.2.1 gave 20 % of the vertices the label of a neighboring parcel (four templates at 25,000 vertices), so rebuild the `parcels.json` of those versions

## v1.2.1 (2026-12-16)
- fNIRS/DOT pipeline: pial, central and white cortex surfaces as `cortex_*.obj`; the new argument `brain_surface` chooses `mask_brain.obj` (default `mid`, as before)
- fNIRS/DOT pipeline: the cortex has exactly the requested number of vertices instead of two more, so vertex indices of earlier runs do not carry over
- Both pipelines stop with a clear error when SPM's segmentation returns empty tissue classes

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
