function mriseg_init()
%
% Puts the pipeline and its dependencies on the MATLAB path and changes to
% $MRISEG_HOME, because the pipeline resolves its resources (eTPM.nii, CAT12,
% Schaefer2018_Parcellations, HArtMuT) relative to the working directory.
% The pipeline code is taken from $MRISEG_CODE, which defaults to $MRISEG_HOME.

home = getenv('MRISEG_HOME');
code = getenv('MRISEG_CODE');
if isempty(code)
    code = home;
end
cd(home);

if ~isdeployed
    spm12 = fullfile(home, 'fieldtrip', 'external', 'spm12');
    addpath(fullfile(home, 'fieldtrip'));
    ft_defaults;
    addpath(fullfile(home, 'fieldtrip', 'external', 'openmeeg'));
    addpath(fullfile(home, 'fieldtrip', 'external', 'freesurfer'));
    addpath(spm12);
    addpath(fullfile(spm12, 'compat'));
    addpath(fullfile(spm12, 'toolbox', 'cat12'));
    addpath(fullfile(home, 'iso2mesh'));
    addpath(fullfile(home, 'Huang_et_al_2013'));
    addpath(fullfile(home, 'NIfTI_20140122'));
    addpath(fullfile(home, 'weighted-SPHARM'));
    addpath(fullfile(code, 'docker'));
    addpath(code);
    addpath(fullfile(code, 'MRIsegmentation'));
end

spm('defaults', 'fmri');
spm_get_defaults('cmdline', true);

end % mriseg_init
