function compile_standalone(output_dir)
%
% Input:        output_dir <string> folder for the compiled application
%
% This function compiles the pipeline into a standalone application for the
% free MATLAB Runtime. It needs MATLAB Compiler and does the following:
% 1. Lets SPM12 write the static configuration files it needs when deployed
%    (spm_make_standalone); this covers CAT12 in SPM's toolbox folder.
% 2. Compiles mriseg_standalone.m together with SPM12, CAT12, iso2mesh, Andy's
%    tools, the parts of FieldTrip the pipeline uses and the pipeline itself.
%
% Example:
% mriseg "compile_standalone('/MRIsegmentation/build/standalone')"

home = getenv('MRISEG_HOME');
code = getenv('MRISEG_CODE');
if isempty(code)
    code = home;
end
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

spm12_config = fullfile(home, 'fieldtrip', 'external', 'spm12', 'config');
if ~exist(fullfile(spm12_config, 'spm_cfg_static_tools.m'), 'file')
    addpath(spm12_config);
    spm_standalone_dir = tempname;
    mkdir(spm_standalone_dir);
    spm_make_standalone(spm_standalone_dir);
end

fieldtrip_parts = {'*.m', 'fileio', 'forward', 'utilities', 'plotting', ...
                   'private', fullfile('external', 'openmeeg'), ...
                   fullfile('external', 'freesurfer')};
included = [fullfile(home, 'fieldtrip', fieldtrip_parts), ...
            {fullfile(home, 'fieldtrip', 'external', 'spm12'), ...
             fullfile(home, 'iso2mesh'), ...
             fullfile(home, 'Huang_et_al_2013'), ...
             fullfile(home, 'NIfTI_20140122'), ...
             fullfile(home, 'weighted-SPHARM'), ...
             fullfile(code, 'MRIsegmentation'), ...
             fullfile(code, 'docker', 'mriseg_init.m'), ...
             fullfile(code, 'start_segmentation.m'), ...
             fullfile(code, 'start_segmentation_cedalion.m')}];
additional_files = [repmat({'-a'}, 1, numel(included)); included];

cd(code); % start_segmentation*.m of this checkout, not of $MRISEG_HOME
mcc('-m', '-v', '-o', 'mriseg', '-d', output_dir, '-R', '-nodisplay', ...
    additional_files{:}, fullfile(code, 'docker', 'mriseg_standalone.m'));

end % compile_standalone
