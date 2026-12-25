# MRIsegmentation
[![DOI](https://zenodo.org/badge/457134654.svg)](https://zenodo.org/badge/latestdoi/457134654)
### Automatic MRI segmentation pipeline for consistent [FEM](https://en.wikipedia.org/wiki/Finite_element_method) and [BEM](https://en.wikipedia.org/wiki/Boundary_element_method) mesh creation from MRI scans of human heads
**0. <ins>[Install prerequisites and start the pipeline](#prerequisites)</ins>**<br>

**1. <ins>[Translation to ACPC-coordinate system](#translation-to-acpc)<ins>**<br>
**2. <ins>[Tissue segmentation (Scalp, Skull, CSF, White Matter, Gray Matter)](#tissue-segmentation)</ins>**<br>
**3. <ins>[Surface and Volume Mesh construction](#mesh-construction)</ins>**<br>
**4. <ins>[Correction and smoothing of segmentation mistakes](#correction-and-smoothing)</ins>**<br>
**5. <ins>[Alignement of electrodes (and sourcemodels)](#electrode-alignement)</ins>**<br>
**6. <ins>[Cortical sourcemodel creation](#sourcemodel-creation)</ins>**<br>
**7. <ins>[Artefact sourcemodel creation](#hartmuts-artefact-sourcemodel)</ins>**<br>
**8. <ins>[Transformation to fiducial based coordinate systems](#transformation-to-fiducial-based-coordinate-systems)</ins>**<br>
**9. <ins>[Representing the cortical surface in Spherical Harmonics (SPHARM)](#representing-the-cortical-surface-in-spherical-harmonics)</ins>**<br>
**10. <ins>[Labeling with parcellation atlas](#parcellation-labels)</ins>**<br>

**A1. <ins>[Troubleshooting](#troubleshooting)</ins>**<br>
**A2. <ins>[Citing](#citing)</ins>**<br>
**A3. <ins>[References](#references)</ins>**<br>
<br>
<br>


## Prerequisites
### This segmentation pipeline connects these awesome open source projects:
* [Automatic Temporal Registration Algorithm (ATRA)](https://www.nitrc.org/projects/art) [[1]](#ref1)
* [Statistical Parametric Mapping (SPM12)](https://www.fil.ion.ucl.ac.uk/spm/software/spm12/) [[2]](#ref2)
* [Andy's tools](https://www.parralab.org/segment/) [[3]](#ref3)
* [iso2mesh](http://iso2mesh.sourceforge.net)	[[4]](#ref4)
* [Computational Anatomy Toolbox (CAT12)](http://www.neuro.uni-jena.de/cat/)	[[5]](#ref5)
* [fieldtrip](http://www.fieldtriptoolbox.org/) [[6]](#ref6)
* [HArtMuT](http://www.hartmut.berlin/) [[7]](#ref7)
* [weighted SPHARM](https://pages.stat.wisc.edu/~mchung/softwares/weighted-SPHARM/) [[8]](#ref8)
* [Open Access Series of Imaging Studies (OASIS)](http://oasis-brains.org/) [[9]](#ref9) <br>
* [Schaefer2018 Brain Parcelalation Atlas](https://github.com/ThomasYeoLab/CBIG/tree/v0.14.3-Update_Yeo2011_Schaefer2018_labelname/stable_projects/brain_parcellation/Schaefer2018_LocalGlobal) [[10]](#ref10) <br>
<br>

<!--- 
[extended Tissue Probability Map (eTPM.nii)](http://neuralengr.com/segment/) [[3]](#ref3)
freesurfer (conversion to nifti)
--->

### How to get up and running:
- Install Matlab and its [NIfTI and ANALYZE tools](https://www.mathworks.com/matlabcentral/fileexchange/8797-tools-for-nifti-and-analyze-image).
<!--- 
- Install [fieldtrip](http://www.fieldtriptoolbox.org/download/). [SPM12](https://www.fil.ion.ucl.ac.uk/spm/software/spm12/) should come with it; if not, install it, too.
- Download ATRA for [Linux](https://www.nitrc.org/frs/download.php/10393/atra1.0_LinuxCentOS6.7.tar.gz) / [Mac](https://www.nitrc.org/frs/download.php/10394/atra1.0_macOS.10.12.6.tar.gz) into `/usr/local/art/`.
--->
- Run the following commands in a terminal:<br>

<!--- 
- Install [CAT12](http://www.neuro.uni-jena.de/cat/index.html#DOWNLOAD), unzip and move the cat12 folder into `fieldtrip/external/spm12/toolbox`.
https://neuroimage.usc.edu/brainstorm/Tutorials/SegCAT12
--->
```bash
# Clone repository
$ git clone https://github.com/harmening/MRIsegmentation.git
$ cd MRIsegmentation
# Install fieldtrip
$ git clone https://github.com/fieldtrip/fieldtrip.git
# Install SPM12 
$ wget -P ./ https://www.fil.ion.ucl.ac.uk/spm/download/restricted/eldorado/spm12.zip
$ rm -r ./fieldtrip/external/spm12
$ unzip spm12.zip -d ./fieldtrip/external/
$ cd ./fieldtrip/external/spm12/src
$ make distclean
$ make && make install
$ make external-distclean
$ make external && make external-install
$ cd ../../../../ && rm spm12.zip
# Install CAT12
$ rm -rf ./fieldtrip/external/spm12/toolbox/cat12
$ git clone https://github.com/ChristianGaser/cat12.git ./fieldtrip/external/spm12/toolbox/cat12
$ git -C ./fieldtrip/external/spm12/toolbox/cat12 checkout ad817d1
# Install iso2mesh
$ git clone https://github.com/fangq/iso2mesh.git
# Download Andy's tools
$ wget -P ./ https://www.parralab.org/segment/Huang_et_al_2013.zip
$ unzip Huang_et_al_2013.zip -d ./Huang_et_al_2013
$ rm Huang_et_al_2013.zip
# Minor changes to make new_segment storing the nonlinear warp
$ sed -i.bak 's/warp\.write = \[0 0\]/warp\.write = \[1 1\]/' Huang_et_al_2013/start_seg.m  && rm Huang_et_al_2013/start_seg.m.bak
# Load HArtMuT Individual Warp
$ git clone https://github.com/harmening/hartmut.git HArtMuT
```
- The coordinate systems are defined by the MRI scanner's coordinate systems. For optional [translation into the ACPC-coordinate system](#translation-to-acpc) before segmentation, download [atra for linux](https://www.nitrc.org/frs/download.php/10393/atra1.0_LinuxCentOS6.7.tar.gz/?i_agree=1&release_id=3672) (register at nitrc.org, agree to the license terms), move the downloaded `atra1.0_LinuxCentOS6.7.tar.gz` into `./art` and run the following commands in a terminal:<br>
```bash
# Install atra
$ export ARTHOME="$(pwd)/art"; export PATH=$ARTHOME/bin:$PATH
$ cd $ARTHOME
$ gunzip atra1.0_*.tar.gz
$ tar -xvf atra1.0_*.tar
$ rm atra1.0_*.tar; rm atra1.0_*.tar.gz;
```
- If desired, download the weighted-SPHARM ([`SPHARMsmooth2.m`](https://pages.stat.wisc.edu/~mchung/research/amygdala/SPHARMsmooth2.m), [`SPHARMvectorize.m`](https://pages.stat.wisc.edu/~mchung/softwares/weighted-SPHARM/SPHARMvectorize.m)) into `./weighted-SPHARM` by following the [description of Chung et al.](https://pages.stat.wisc.edu/~mchung/softwares/weighted-SPHARM/).


### How to start segmentation:
- The MRI scan needs to be in NIfTI file format (.nii or .nii.gz).
```bash
# EEG pipeline
$ matlab -r "start_segmentation('./example_head/T1.nii'); exit;"
# fNIRS/DOT pipeline
$ matlab -r "start_segmentation_cedalion('./example_head/T1.nii'); exit;"
```
- Both functions take the same three optional arguments, `start_segmentation(T1, T2, do_preprocessing, do_background_removal)`; `start_segmentation_cedalion(T1, T2, do_preprocessing, do_background_removal, brain_surface)` takes a fourth.
  - `T2`: a T2 weighted scan of the same head that supports the segmentation (`[]` for none).
  - `do_preprocessing` (default `false`): [translation into the ACPC-coordinate system](#translation-to-acpc) with atra before the segmentation. The artefact sourcemodel of the EEG pipeline is only created with this option.
  - `do_background_removal` (default `false`): sets the image background to zero and pads faces that are cut off by the field of view. The pipeline then continues on `<name>_head.nii`. Use it when the segmentation stops with `check_segmentation:classes` (SPM returned empty tissue classes).
  - `brain_surface` (default `'mid'`, fNIRS/DOT pipeline only): the CAT12 cortex surface written as `mask_brain.obj`, `'pial'`, `'mid'` (CAT12's central surface) or `'white'`. Like CAT12's own pial surface, `cortex_pial.obj` is closed but intersects itself where the banks of narrow sulci touch and at the midline; use `'mid'` where an intersection-free surface matters.
- Results are stored next to the MRI scan. The fNIRS/DOT pipeline writes all three cortex surfaces as `cortex_pial.obj`, `cortex_mid.obj` and `cortex_white.obj` with 15,000 vertices each, the same vertex order and the same faces, so the vertex indices in `parcels.json` hold for each of them. It also writes `cortex_inflated.obj`, the inflated white surface with the same vertex order and faces, in mm with the two hemispheres side by side, not in the space of the MRI.
- As its last step the fNIRS/DOT pipeline calls `export_segmentation`, which collects the results in `segmentation/` beside the MRI scan: the six tissue masks, `mask_scalp.obj`, `mask_brain.obj`, `cortex_{pial,mid,white,inflated}.obj`, `parcels.json`, the deformation fields `y_<name>.nii` and `iy_<name>.nii`, and `segmentation.json`. All files are named after the scan and lie on its grid, also after `do_background_removal`. The header of `MRIsegmentation/export_segmentation.m` describes the files and the crop.

### Docker
The `Dockerfile` builds the pipeline with all its pinned dependencies (`docker/dependencies/install_dependencies.sh`) as two images:
- `mrisegmentation`: the compiled pipeline on the free MATLAB Runtime. No MATLAB licence needed.
- `mrisegmentation-matlab`: MATLAB with the pipeline. Needs a MATLAB licence at run time and is used to compile the pipeline.

Inside both images `mriseg "<matlab statement>"` runs one statement of the pipeline:
```bash
# Released image
$ docker pull ghcr.io/harmening/mrisegmentation:v1.3.0
$ docker run --rm -v /path/to/data:/data ghcr.io/harmening/mrisegmentation:v1.3.0 \
      mriseg "start_segmentation_cedalion('/data/sub01/T1.nii')"
```
```bash
# Or build the images yourself (compiling needs MATLAB Compiler)
$ docker build --target matlab -t mrisegmentation-matlab .
$ docker run --rm -e MLM_LICENSE_FILE=27000@server \
      -v "$PWD":/MRIsegmentation -e MRISEG_CODE=/MRIsegmentation mrisegmentation-matlab \
      mriseg "compile_standalone('/MRIsegmentation/build/standalone')"
$ docker build -t mrisegmentation .
```
- Give the container 16 GB of memory. The volume meshes of scans with a high resolution need most of it.
- atra is not part of the images. To use `do_preprocessing`, mount your atra installation and set `ARTHOME`: `-v /path/to/art:/opt/art:ro -e ARTHOME=/opt/art`.
<!--- 
# Or alternatively in parallel:
$ python parallel.py ./data/MRI_scan1/T1.nii ./data/MRI_scan2/T1.img ./data/MRI_scan3/T1.nii.gz
--->
<br>
<br>
<br>




## Translation to ACPC
 - Optional step (`do_preprocessing`), switched off by default.
 - Anatomical landmark detection, especially anterior and posterior 
   <img align="right" width="200" src="images/t1_mprage_orion.png"> <br>
 commissures (AC/PC).
 - Reorientation from MRI scanner coordinates into the comparable ACPC <br>
   coordinate system (origin at AC, RAS orientation (x = right, y = anterior, <br>
   z = superior), original size i.e. not normalized to a template)
 - For more details refer to [[1]](#ref1).<br>
<br>

## Tissue segmentation
- The posterior probability of each MRI voxel belonging to a specific tissue type
<img align="right" width="200" src="images/segmentedmri.png"> <br>
  (scalp, skull, cerebrospinal fluid (CSF), gray matter (GM), white matter(WM)) <br>
  is estimated by the "Unified Segmentation" framework of [[2]](#ref2) as implemented <br>
  as *new_segment* in SPM12.
- As prior probability distribution template the extended tissue probability map (Huang_et_al_2013/eTPM.nii) developed in [[3]](#ref3) is used.
- The calculated probability distributions are stored (c1, c2, ..) and converted <br>
  into binary masks for each tissue (mask_scalp.nii, mask_skull.nii, ..), followed <br>
  by smoothing using a Gaussian low-pass filter using *Andys tools* [[3]](#ref3).
- The following automatic correction of obvious morphological errors includes assigning unassigned voxels and reclassifying GM voxels, that are directly adjacent to skull voxels, as CSF voxels in order to avoid potential CSF discontinuities. The final segmented MRI is stored as segmentedmri.mat.<br>
<br>

## Mesh construction
- Boundary surface meshes per tissue are triangulated with *cgalsurf* as 
<img align="right" width="250" src="images/volmesh.png"> <br>
  implemented in the fieldtrip toolbox [[6]](#ref6). From these meshes (bnd5.mat) <br>
  and (bnd4.mat, merged GM and WM to one cortex mesh) corresponding <br>
  5-shell and 4-shell Boundary Element Method (BEM) models can be built.
- A volumetric tetrahedral mesh is constructed using vol2mesh [[4]](#ref4). <br>
  Using *cgalmesh* it creates high-quality Delaunay tetraeder (see <br>
  plotted tissued voxels to the right), that can be used for Finite <br>
  Element Method (FEM) modelling. Nodes, faces, elements and voxel <br>
  labels are stored as mesh5.mat.<br>
<br>

## Correction and smoothing 
- Tests on the [OASIS1 database](http://oasis-brains.org/) of 416 human heads [[9]](#ref9) revealed, that 
<img align="right" width="250" src="images/cortex_correct.gif"> <br>
  10 out of 416 segmentations needed further correction of the cortical <br>
  surface mesh only (see segmentation error and correction to the right).
- The correction is done by recalculating abnormal vertex positions <br>
  (as in example to the right) relative to their neighboring mesh nodes.
- For an extra smooth cortex (GM+WM) surface a further Laplace flow <br>
  mesh smoothing is applied.<br>
<br>

## Electrode alignement
- Nonlinear alignment of [standard electrode positions](http://www.fieldtriptoolbox.org/template/electrode/) by using SPMs nonlinear,
<img align="right" width="250" src="images/elec_aligned.png"> <br>
voxel-wise transformation mapping from the eTPM (in MNI space) to the individual head coordinates.
- Refinement of electrode positions by projecting them directly onto the segmented scalp mesh. This small projection corrects for minimal mesh approximation errors and ensures that all electrodes are perfectly placed on the outermost mesh and thus can be used directly for BEM modelling.
- Accurate nonlinear warping of [fiducials (nasion (NAS), left and right pre-auricular (LPA/RPA))](http://www.fieldtriptoolbox.org/template/) gained from manual expert selection on a high resolution segmentation.<br>
<br>

## Sourcemodel creation
- EEG sourcemodel estimation by using CATs [[5]](#ref5) accurate cortex segmentation
<img align="right" width="250" src="images/sourcemodel_cat4000.png"> <br>
 and cortical thickness determination.
- A sourcemodel surface mesh is created at 2/3 distance between the gray and white matter surface using the cortical thickness estimation.
- The mesh vertices constitute the sourcemodel positions. The equivalent current dipoles are orientated according to their outwards pointing mesh normals.
<br>

## HArtMuT's artefact sourcemodel
- EEG ocular and muscular sourcemodel creation à la HArtMuT [[7]](#ref7)
<img align="right" width="250" src="images/hartmut.png"> <br>
is enabled by the additional creation of neck-extended meshes. 
- The small HArtMuT artefact sourcemodel is warped to the individual skull and scalp anatomy using a MATLAB translation of HArtMuT's [Individual Warp](https://github.com/harmening/HArtMuT/tree/main/individualwarp).
- The derived artefact sourcemodel allows not only computing cortical leadfields, but also ocular and muscular leadfields (that constitute major confounders in EEG data).
<br>

## Transformation to fiducial-based coordinate systems
 - Transformation of meshes, electrode positions and sourcemodels to coordinate systems, that are based on individual fiducical positions (e.g. CTF).
 - The individual fiducials (NAS, LPA, RPA) are gained through SPMs nonlinear mapping from the eTPM template.<br>
<br>

## Representing the cortical surface in Spherical Harmonics
 - The weighed spherical harmonic (weighted-SPHARM) representation can express the cortical surface as a weighted linear combination of spherical harmonics.
 - Since SPHARM is a better basis for the proper description of the cortex folding as the euclidean space, it is used in many different applications [[8]](#ref8).<br>
<br>


## Parcellation labels
- Cortical parcellation of the CAT12 cortical surface based registration
<img align="right" width="250" src="images/parcellation.png"> <br>
  of the hemsipheres to spheres. Examplarily integretated is the <br>
  Schaefer2018 atlas [[10]](#ref10).
- It is a widely used parcellation of the human cerebral cortex based on <br>
  intrinsic functional connectivity MRI.<br>
- The labels come from CBIG's fsaverage annotation with 600 parcels and 17 networks <br>
  ([`?h.Schaefer2018_600Parcels_17Networks_order.annot`](https://github.com/ThomasYeoLab/CBIG/tree/d1454a611f7de10a3b36665e6fbb3fb6c770d140/stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/Parcellations/FreeSurfer5.3/fsaverage/label), CBIG commit `d1454a6`), <br>
  stored as `Schaefer2018_Parcellations/fsaverage.?.Schaefer17_600.label.gii`. Each cortex vertex <br>
  gets the label of the nearest fsaverage vertex on the sphere CAT12 registered it to.<br>
<br>



## Troubleshooting
- SPM12 sometimes fails due to fieldtrip routines replacing standard matlab
  routines. Make sure to delete (or remove from matlab search path) older matlab version folders from `./fieldtrip/compat/` and `./fieldtrip/external/spm12/external/fieldtrip/compat/`. For more information visit [https://github.com/fieldtrip/fieldtrip/blob/master/compat](https://github.com/fieldtrip/fieldtrip/blob/master/compat/matlablt2010b/README).
- Atra sometimes fails to correctly detect anatomical landmarks and one
  needs to manually specify the voxel coordinates of AC, PC and the vertex of
  the superior pontine sulcus (VSPS). Delete all files from your MRI folder
  exept the original MRI and the file `imagelist`. Create a new file called
  `landmarks.lm` and write the voxel coordinates of AC, PC and VSPS in the first, second and third line, respectively, seperated by one whitespace. Open `imagelist`, write the fullpath into the second line of `landmarks.lm` and restart the segmentation. For more details refer to [getting started with atra](https://www.nitrc.org/account/login.php?return_to=%2Ffrs%2Fdownload.php%2F10497%2Fgettingstartedwithatra1.0.pdf&feedback=The+tool%2Fresource+administrator+has+requested+that+you+log+in+to+download+this+file.) or [atra youtube tutorial](https://www.youtube.com/watch?v=q5GBaNnjOa8).
- `mri_convert` can fail on float-typed inputs (some MRIs, e.g. a few OASIS subjects, are distributed as float 4dfp) with `can only handle image types short and unsigned char`. Recast the volume to int16 before conversion/reorientation, e.g. with nibabel:
  ```python
  import nibabel as nib, numpy as np
  img = nib.load(fname)
  hdr = img.header
  hdr.set_data_dtype(np.int16)
  hdr.set_slope_inter(1, 0)
  data = np.nan_to_num(img.get_fdata())
  data = np.rint(data * np.iinfo(np.int16).max / np.abs(data).max()).astype(np.int16)
  nib.save(nib.Nifti1Image(data, img.affine, hdr), fname)
  ```
<!--- 
mri = ft_read_mri('/fullpath/to/example.nii');
cfg = []; cfg.anaparameter = 'anatomy';
ft_sourceplot(cfg, mri);
--->
<br>
<br>


## Citing
If you find MRIsegmentation useful for your research, please consider citing:
```
@software{Harmening_MRIsegmentation_2022,
        author = {Harmening, Nils and Miklody, Daniel},
        doi = {10.5281/zenodo.7357674},
        month = {11},
        title = {{MRIsegmentation}},
        url = {https://github.com/harmening/MRIsegmentation},
        version = {1.3.0},
        year = {2022}
}
```
<br>
<br>

<!---
## Run full pipeline
The whole robust segmentation pipeline can be run via `main.m` or parallelized via the python wrapper `parallel.py`.<br>
<br>
<br>


## To Dos
- Make unit choosable
- Rewrite fieldtrip functions to kick out fieldtrip dependency
<br>
<br>
--->


<!---
## All matlab scripts + preprocessing can be run via main.m or parallelized via parallel.py
### It consists of
 - full segmentation pipeline call
 - surface boundary file conversion from matlab to tri (openmeeg/python)
(See also parallel_segmentation.py from Repo https://gitlab.tubit.tu-berlin.de/promillenille/OASIS)
**All matlab scripts can be run via the Huang_et_al_2013/run_segmentation_pipe.sh script. It consecutively calls**
### Huang_et_al_2013/start_seg.m
 - Gateway script to start running the SPM8 new segment.
 - Needed: SPM8 batch editor (https://www.fil.ion.ucl.ac.uk/spm/software/spm8/)
 - Input: T1, (T2), eTPM.nii
 - Output: Segmented tissue classes c1, c2, ... c6 into basefolder

### Huang_et_al_2013/mysegment.m
 - Automated Segmentation Clean Up + Tissue Smoothing (Andy Tools)
 - Needed: NIfTI Toolbox (http://www.mathworks.com/matlabcentral/fileexchange/8797)
 - Input: basefolder with c1-c6 files from SPM8
 - Output: Tissue masks mask_gray.nii, ... mask_skin.nii into basefolder

### MRIsegmentation/create_surface_meshes.m
 - Automatic triangle surface mesh generation. Tissues: scalp, skull, csf, cortex. Resolution each: 1922
 - Needed: FieldTrip Toolbox (http://www.fieldtriptoolbox.org/)
 - Input: basefolder with tissue masks from Andy tools
 - Output final segmentedmri.mat, surface meshes bnd4_1922.mat (in mm), bnd4_1922_corrected.mat (in m)

### MRIsegmentation/create_volume_meshes.m
 - Automatic volumetric tetrahedral mesh generation. Tissues: scalp, skull, csf, cortex. Voxel resolution: 1mm.
 - Needed: FieldTrip Toolbox (http://www.fieldtriptoolbox.org/)
 - Input: basefolder with tissue masks from Andy tools
 - Output final segmentedmri.mat, surface meshes bnd4_1922.mat (in mm), bnd4_1922_corrected.mat (in m)

### Huang_et_al_2013/electrode_placement.m (optional)
 - Electrode Placement of electrode coordinates D_74.mat and D_93.mat obtained from EasyCap (http://www.easycap.de/easycap/e/downloads/M1_ThetaPhi.htm)
 - Needed: NIfTI Toolbox (http://www.mathworks.com/matlabcentral/fileexchange/8797)<br />
           Natural Cubic Spline (http://www.mathworks.co.jp/matlabcentral/fileexchange/7617)
 - Input: D_74, D_93 or individual electrode coordinates, scalp_mask, nasion,inion,right,left,front_neck (required landmarks provided by the user through MRIcro 3D viewer)
 - Output: mask_elec.nii and mask_gel.nii 
 - CAUTION: not tested !
--->



<!---
### Not used: 
 - nipype
 - afni (https://afni.nimh.nih.gov/pub/dist/doc/htmldoc/background_install/install_instructs/steps_mac.html)
 - some more small scripts
--->


## References
<a id="ref1">[1]</a> Babak A. Ardekani and Alvin H. Bachman. "Model-based automatic detection of the anterior and posterior commissures on MRI scans" *NeuroImage*, (2009): **46**(3), 677 - 682. [``doi:10.1016/j.neuroimage.2009.02.030``](https://doi.org/10.1016/j.neuroimage.2009.02.030). <br> 
<!---  \cite{Ardekani09}  --->
<a id="ref2">[2]</a>  John Ashburner, Karl J. Friston. "Unified segmentation" *NeuroImage*, (2005): **26**(3), 839 - 851. [``doi:10.1016/j.neuroimage.2005.02.018``](https://doi.org/10.1016/j.neuroimage.2005.02.018). <br> 
<!--- \cite{Ashburner05} --->
<a id="ref3">[3]</a>  Yu Huang, Jacek Dmochowski, Yuzhuo Su, Abhishek Datta, Chris Rorden, Lucas Parra. "Automated MRI Segmentation for Individualized Modeling of Current Flow in the Human Head" *Journal of Neural Engineering*, (2013): **10**, 066004. [``doi:10.1088/1741-2560/10/6/066004``](https://doi.org/10.1088/1741-2560/10/6/066004). <br> 
<!--- \cite{Huang2013}  --->
<a id="ref4">[4]</a>  Qianqian Fang, David A. Boas. "Tetrahedral Mesh Generation from Volumetric Binary and Gray-Scale Images" *Proceedings of IEEE International Symposium on Biomedical Imaging*, (2009), 1142-1145. [``doi:10.1109/ISBI.2009.5193259``](https://doi.org/10.1109/ISBI.2009.5193259).<br> 
<!---  \cite{Fang2009*} --->
<a id="ref5">[5]</a> Christian Gaser, Robert Dahnke. "CAT - A Computational Anatomy Toolbox for the Analysis of Structural MRI Data" (2016): [http://www.neuro.uni-jena.de/hbm2016/GaserHBM2016.pdf](http://www.neuro.uni-jena.de/hbm2016/GaserHBM2016.pdf).<br>
<!---  \cite{Gaser2016} --->
<a id="ref6">[6]</a>  Robert Oostenveld, Pascal Fries, Eric Maris, Jan-Mathijs Schoffelen. "FieldTrip: Open Source Software for Advanced Analysis of MEG, EEG, and Invasive Electrophysiological Data" *Computational intelligence and neuroscience*, (2011), 156869. [``doi:10.1155/2011/156869``](https://doi.org/10.1155/2011/156869). <br> 
<!---  \cite{Fieldtrip11}  --->
<a id="ref7">[7]</a>  Nils Harmening, Marius Klug, Klaus Gramann, Daniel Miklody. "HArtMuT - modeling eye and muscle contributors in neuroelectric imaging" *Journal of Neural Engineering*, (2022), **19**066041. [``doi:10.1088/1741-2552/aca8ce``](https://doi.org/10.1088/1741-2552/aca8ce). <br> 
<!---  \cite{Harmening22}  --->
<a id="ref8">[8]</a>  Moo K. Chung, Kim M. Dalton, Li Shen, Alan C. Evans, Richard J. Davidson. "Weighted Fourier Series Representation and Its Application to Quantifying the Amount of Gray Matter" *IEEE Transactions on Mecical Imaging*, (2007): **26**(4). [``10.1109/TMI.2007.892519``](https://doi.org/10.1109/TMI.2007.892519). <br>
<!---  \cite{Chung2007}  --->
<a id="ref9">[9]</a>  Daniel S. Marcus, Tracy H. Wang, Jamie Parker, John G. Csernansky, John C. Morris, Randy L. Buckner. "Open Access Series of Imaging Studies (OASIS): Cross-sectional MRI Data in Young, Middle Aged, Nondemented, and Demented Older Adults" *Journal of Cognitive Neuroscience*, (2007): **19**(9), 1498-1507. [``doi:10.1162/jocn.2007.19.9.1498``](https://doi.org/10.1162/jocn.2007.19.9.1498). <br> 
<!--- \cite{OASIS2007}  --->
<a id="ref10">[10]</a>  Alexander Schaefer, Ru Kong, Evan M. Gordon, Timothy O. Laumann, Xi-Nian Zuo, Avram J. Holmes, Simon B. Eickhoff, B. T. Thomas Yeo. "Local-Global Parcellation of the Human Cerebral Cortex from Intrinsic Functional Connectivity MRI" *Cerebral Cortex*, (2018): **28**(9), 3095–3114. [``doi:10.1093/cercor/bhx179``](https://doi.org/10.1093/cercor/bhx179). <br>
<!---  \cite{Schaefer2018}  --->


