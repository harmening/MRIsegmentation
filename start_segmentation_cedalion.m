function start_segmentation_cedalion(input_img, T2_optional, ...
                                     do_preprocessing, ...
                                     do_background_removal, brain_surface)
%
% Input:        input_img <string> fullpath to T1 MRI image to be segmented
%               T2_optional <string> fullpath to T2 weighted MRI image.
%                                    Supports SPM during segmentation.
%               do_preprocessing <logical> align the MRI to ACPC with ATRA
%                                          before the segmentation (optional,
%                                          default false).
%               do_background_removal <logical> set the image background to
%                                               zero and pad cut-off faces
%                                               before the segmentation
%                                               (optional, default false).
%               brain_surface <string> CAT12 surface written as
%                                      mask_brain.obj: 'pial', 'mid' or
%                                      'white' (optional, default 'mid').
%
% This function calls step-by-step the full segmentation pipeline (without)
% preprocessing. It does the following:
% 1. Start new_segment function of SPM12 with the eTPM.nii.
% 2. Andy's tools do an automatic clean up of the SPM output and store a mask
%    for each tissue.
% 3. Based on the tissue masks, create_surface_meshes creates and repaires 
%    triangular surface meshes for each tissue using iso2mesh and CGAL.
% 4. Based on the tissue masks, create_volume_meshes creates one tetrahedral
%    volume mesh including tissue labels for each mesh node, face, element
%    using iso2mesh and CGAL.
% 5. start_cat calls CAT12 for reliable gm and wm surface extraction.
% 6. CAT12's gm/wm output meshes are used by label_subject_and_write_json for
%    exporting the pial, mid and white cortex surfaces and labelling each
%    vertex with the Schaefer parcel of the nearest fsaverage vertex.
% 7. export_segmentation collects the masks, surfaces, parcels and
%    deformation fields on the grid of input_img in the folder segmentation
%    beside it (cropped back from the padding of the background removal).
%
% Example:
% segmentmri('/tmp/head/1/T1.nii'); 
% Segmentation results are stored at the location of the input_img and include 
% tissue masks ('mask...'), segmented MRI (segmentedmri.mat), SPM scalp mesh
% are store as mask_scalp<num_verts>.stl and mask_scalp<num_verts>_smoothed.stl
% and SPM cortex mesh as mask_cortex<num_verts>.stl.
% CAT12 cortex surfaces are stored as cortex_pial.obj, cortex_mid.obj and
% cortex_white.obj, the one chosen by brain_surface also as mask_brain.obj, the
% inflated white surface as cortex_inflated.obj, and their parcellation
% information as parcels.json. The files a head model needs are exported to
% the folder segmentation beside input_img (see export_segmentation).
% Nirfast meshes (mesh6_maxvox2.msh) in RAS for photon simulation using NIRFAST.
% 
% (c) Nils Harmening, September 2025
% Neurotechnology group and IBS-lab, Technische Universität Berlin, Germany

CWD = pwd;

% Specify Input
if nargin <2 || isempty(T2_optional) %no T2 specified
    T2_optional = [];
end
if nargin < 3 || isempty(do_preprocessing)
    do_preprocessing = false;
end
if nargin < 4 || isempty(do_background_removal)
    do_background_removal = false;
end
if nargin < 5 || isempty(brain_surface)
    brain_surface = 'mid';
end
%input_img = fullfile(CWD, 'data', 'example.img');
disp(T2_optional);
%T2_optional = [];
[filepath, base_filename, ext] = fileparts(input_img);
if strcmp(ext, '.gz')
    gunzip(input_img, filepath);
    input_img = fullfile(filepath, base_filename);
    [filepath, base_filename, ext] = fileparts(input_img);
end
given_img = input_img;

% DEFAULT MESH SIZE SETTINGS:
num_vertices = 15000; % number of vertices for scalp and SPM cortex mesh
num_cortex_verts = 15000; % number of vertices for CAT12 cortex mesh (and parcels)
maxvoxelvolume = 2; % max volume per tetrahedra of volume mesh (for NIRFASTER)



%% Optional removal of the image background + padding of cut-off faces
if do_background_removal
  if T2_optional
    head_imgs = remove_background({input_img, T2_optional});
    T2_optional = head_imgs{2};
  else
    head_imgs = remove_background({input_img});
  end
  input_img = head_imgs{1};
  [filepath, base_filename, ext] = fileparts(input_img);
end

%% Optional preprocessing + translation to ACPC (uncomment if you don't want to
%% preprocess)
if do_preprocessing
  if T2_optional
    preprocessing({input_img, T2_optional})
    [T2_filepath, T2_name, T2_ext] = fileparts(T2_optional);
    T2_optional = fullfile(T2_filepath, strcat(T2_name, '_RAS.nii'));
    input_img = fullfile(filepath, strcat(base_filename, '_RAS.nii'));
  else
    T2_optional = [];
    preprocessing({input_img});
    input_img = fullfile(filepath, strcat(base_filename, '_RAS.nii'));
  end
end

%% Start segmentation
check_segmentation('input', input_img);
Template = fullfile(CWD, 'Huang_et_al_2013', 'eTPM.nii');
normalize = false; 
start_seg(input_img, T2_optional, Template, normalize);
check_segmentation('classes', input_img);

%% Andy's tools (segmentation postprocessing)
[filepath, base_filename, ext] = fileparts(input_img);
isSmooth = true;
mysegment(filepath, base_filename, isSmooth);
check_segmentation('masks', filepath);

%% Create meshes
% for 2SHM
create_surface_meshes_cedalion(input_img, num_vertices); 
% for NIRFASTER
create_volume_meshes(input_img, maxvoxelvolume);


%% Create CAT12 cortex surface mesh with parcellation labeling (optional)
cat12_path = fullfile(CWD, 'fieldtrip', 'external', 'spm12', 'toolbox', ...
                      'cat12');
atlas = fullfile(cat12_path, 'atlases_surfaces', ...
                 'lh.aparc_DK40.freesurfer.annot');
%dartelTpm = fullfile(cat12_path, 'templates_1.50mm', ...
%                     'Template_1_IXI555_MNI152.nii'); % version 12
%dartelTpm = fullfile(cat12_path, 'templates_volumes',  ...
%                     'Template_1_IXI555_MNI152.nii'); % version 12.7
dartelTpm = fullfile(cat12_path, 'templates_MNI152NLin2009cAsym',  ...
                     'Template_1_Dartel.nii'); % version 12.8
start_cat(input_img, atlas, dartelTpm);

atlas_dir = fullfile(CWD, 'Schaefer2018_Parcellations');
label_subject_and_write_json(input_img, atlas_dir, num_cortex_verts, [], ...
                             struct('brain_surface', brain_surface));

%% python MNE output
make_mne_freesurfer_like(input_img, num_vertices);

%% Export the files of a head model on the grid of the given image
export_segmentation(given_img, input_img);

end % start_segmentation
