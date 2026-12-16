function check_segmentation(step, location)
%
% Input:        step <string> 'input', 'classes' or 'masks'
%               location <string> 'input': fullpath to the MRI image to be
%                                          segmented
%                                 'classes': fullpath to the MRI image
%                                            segmented by start_seg.m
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
% 'classes': SPM's segmentation converged, i.e. its gray matter, white matter
%          and CSF (c1, c2, c3 beside the image) are not empty and the
%          log-likelihood in <name>_seg8.mat is finite. On some images with
%          a noisy background SPM returns empty classes without an error.
% 'masks': The segmentation did not collapse, i.e. gray matter, white matter,
%          CSF, bone and skin are not empty and skin covers less than half of
%          the volume.
%
% Example:
% check_segmentation('input', '/tmp/head/1/T1.nii');
% check_segmentation('classes', '/tmp/head/1/T1.nii');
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

  case 'classes'
    [filepath, base_filename] = fileparts(location);
    classes = {'gray matter', 'white matter', 'csf'};
    class_sums = zeros(1, numel(classes));
    for i = 1:numel(classes)
        class_img = spm_read_vols(spm_vol(fullfile(filepath, ...
                                  sprintf('c%d%s.nii', i, base_filename))));
        class_sums(i) = sum(class_img(:));
        fprintf('c%d%s.nii (%s): sum %.0f\n', i, base_filename, classes{i}, ...
                class_sums(i));
    end
    seg8 = load(fullfile(filepath, [base_filename '_seg8.mat']), 'll');
    fprintf('Log-likelihood of the segmentation: %g\n', seg8.ll);
    empty_classes = classes(~(class_sums > 0));
    if ~isempty(empty_classes) || ~isfinite(seg8.ll)
        if isempty(empty_classes), empty_classes = {'none'}; end
        error('check_segmentation:classes', ...
              ['SPM''s segmentation of %s collapsed (empty classes: %s; ' ...
               'log-likelihood %g). This happens on images with a noisy ' ...
               'background; run the start script with ' ...
               'do_background_removal = true.'], location, ...
              strjoin(empty_classes, ', '), ...
              seg8.ll);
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
