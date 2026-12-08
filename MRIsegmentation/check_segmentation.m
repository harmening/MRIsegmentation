function check_segmentation(step, location)
%
% Input:        step <string> 'input' or 'masks'
%               location <string> 'input': fullpath to the MRI image to be
%                                          segmented
%                                 'masks': folder with the tissue masks of
%                                          mysegment.m
%
% This function stops the pipeline when the segmentation cannot work or did
% not work. It checks the following:
% 'input': The image looks like anatomy. Neighbouring voxels of an MRI scan
%          are strongly correlated (above 0.9 in practice), while a corrupted
%          file, e.g. with intensities that wrapped around in an integer cast,
%          is close to noise. SPM still returns plausible tissue masks for
%          such an image, because it falls back to its tissue priors.
% 'masks': The segmentation did not collapse, i.e. gray matter, white matter,
%          CSF, bone and skin are not empty and skin covers less than half of
%          the volume.
%
% Example:
% check_segmentation('input', '/tmp/head/1/T1.nii');
% check_segmentation('masks', '/tmp/head/1/');
%
% (c) Nils Harmening, Eike Middell, December 2026
% Neurotechnology group and IBS-lab, Technische Universität Berlin, Germany

switch step
  case 'input'
    minimal_correlation = 0.5;
    img = spm_read_vols(spm_vol(location));
    img(~isfinite(img)) = 0;
    img = img - mean(img(:));
    neighbours = img(1:end-1,:,:) .* img(2:end,:,:);
    correlation = sum(neighbours(:)) / sum(img(:).^2);
    fprintf('Correlation of neighbouring voxels in %s: %.2f\n', location, ...
            correlation);
    if ~(correlation >= minimal_correlation)
        error('check_segmentation:input', ...
              ['%s does not look like an MRI scan: neighbouring voxels ' ...
               'correlate with only %.2f. Check the data type and the ' ...
               'intensity scaling of the file.'], location, correlation);
    end

  case 'masks'
    tissues = {'gray', 'white', 'csf', 'bone', 'skin', 'air'};
    num_voxels = zeros(1, numel(tissues));
    for i = 1:numel(tissues)
        mask = load_untouch_nii(fullfile(location, ...
                                         ['mask_' tissues{i} '.nii']));
        num_voxels(i) = nnz(mask.img);
        fprintf('mask_%s.nii: %d voxels\n', tissues{i}, num_voxels(i));
    end
    if any(num_voxels(1:5) == 0) || num_voxels(5) > 0.5 * numel(mask.img)
        error('check_segmentation:masks', ...
              ['The tissue segmentation in %s is unusable (empty tissue ' ...
               'classes or skin covering more than half of the volume). ' ...
               'Check the intensities and the orientation of the input ' ...
               'image.'], location);
    end

  otherwise
    error('check_segmentation:step', 'Unknown step %s.', step);
end

end % check_segmentation
