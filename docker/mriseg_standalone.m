function mriseg_standalone(statement)
%
% Input:        statement <string> one MATLAB statement of the pipeline, e.g.
%                                  start_segmentation_cedalion('/data/T1.nii')
%
% Entry point of the compiled pipeline (see compile_standalone.m). The
% functions below are called by name only, so they are listed for the compiler.

%#function start_segmentation start_segmentation_cedalion
%#function remove_background preprocessing start_seg mysegment
%#function create_surface_meshes create_surface_meshes_cedalion
%#function create_volume_meshes prepare_mesh_iso2mesh align_nonlinear
%#function applyDeformation start_cat read_cat label_subject_and_write_json
%#function make_mne_freesurfer_like transform_to_ctf spharm
%#function warp_HArtMuT_sources export_fieldtrip_hartmut_bnd
%#function export_segmentation

if nargin ~= 1
    error('Usage: mriseg "<matlab statement>"');
end
mriseg_init;
eval(statement);

end % mriseg_standalone
