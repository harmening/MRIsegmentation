# Changelog

## v1.2 (2026-12-11)

### Added
- fNIRS/DOT pipeline `start_segmentation_cedalion` for [cedalion](https://github.com/ibs-lab/cedalion): scalp and CAT12 cortex surfaces, parcellation labels and a volume mesh for photon simulations.
- Export of the surfaces as a FreeSurfer-like subject folder for MNE-Python.
- HArtMuT support: neck-extended meshes, warped artefact sourcemodel and an export for FieldTrip dipole fitting.
- Weighted spherical harmonics (SPHARM) of each cortical hemisphere.
- Optional removal of the image background with padding of cut-off faces (`remove_background`).
- Docker images: MATLAB with the pipeline, and the compiled pipeline on the free MATLAB Runtime that runs without a MATLAB licence. All dependencies are pinned in `docker/dependencies/install_dependencies.sh`.
- Checks that stop the pipeline when the input does not look like an MRI scan, when the tissue segmentation collapsed, or when a surface mesh is not a closed surface around its compartment.

### Changed
- The translation to ACPC with atra and the background removal are optional arguments of `start_segmentation` and `start_segmentation_cedalion`. Both are off by default. Before, the EEG pipeline ran atra by default; call `start_segmentation(T1, T2, true)` for the former behaviour. The artefact sourcemodel is only created with atra.
- CAT12.8.2 is installed from CAT's GitHub repository, because the former download server is gone.
- Improved use of an additional T2 weighted scan.

### Fixed
- Scans whose third voxel axis does not point to superior: the bottom slices of the inner compartments and the neck extension now follow the voxel axis along the superior-inferior direction. Before, such scans gave surface meshes that did not enclose their compartments.
- Surface meshes: vertices that no triangle uses are removed and small holes are closed.
- `preprocessing` passed only the last image to atra.
- A failing atra or volume mesher stops the pipeline with its own error message.

## v1.1 (2022-11-24)
See the [v1.1 tag](https://github.com/harmening/MRIsegmentation/releases/tag/v1.1).

## v1.0 (2022-02-09)
See the [v1.0 tag](https://github.com/harmening/MRIsegmentation/releases/tag/v1.0).
