function output_imgs = remove_background(input_imgs)
%
% Input:        input_imgs <cell of strings> fullpaths to the MRI images of one
%                                            subject on the same voxel grid,
%                                            T1 first
% Output:       output_imgs <cell of strings> fullpaths to the written images
%
% This function sets everything outside the head to zero and enlarges the field
% of view where it cuts the head. It does the following:
% 1. Thresholds the smoothed T1 at 10 % of its 99.5th percentile, removes
%    structures thinner than 4 mm, keeps the largest object and fills its
%    holes, treating the inferior face of the volume as closed.
% 2. Dilates this head mask by 3 mm and sets all voxels outside of it to zero.
% 3. Pads 8 mm of zeros at each face of the volume that the head touches,
%    except the inferior one.
%
% Example:
% remove_background({'/tmp/head/1/T1.nii', '/tmp/head/1/T2.nii'});
% Results are stored as /tmp/head/1/T1_head.nii and /tmp/head/1/T2_head.nii.
%
% (c) Nils Harmening, December 2026
% Neurotechnology group and IBS-lab, Technische Universität Berlin, Germany

threshold_fraction = 0.1;
opening_radius = 2; % mm
dilation_radius = 3; % mm
padding = 8; % mm

header = spm_vol(input_imgs{1});
t1 = single(spm_read_vols(header));
voxel_size = sqrt(sum(header.mat(1:3,1:3).^2));
[~, inferior_axis] = max(abs(header.mat(3,1:3)));
inferior_is_first = header.mat(3,inferior_axis) > 0;

%% Head mask
sorted_intensities = sort(t1(:));
threshold = threshold_fraction * ...
            sorted_intensities(ceil(0.995 * numel(sorted_intensities)));
head = gaussian_smooth(t1, 1 ./ voxel_size) > threshold;
ball = ellipsoid(opening_radius, voxel_size);
head = imdilate(imerode(head, ball), ball);
head = largest_component(head);
head = fill_holes(head, inferior_axis, inferior_is_first);
head = imdilate(head, ellipsoid(dilation_radius, voxel_size));

%% Padding of the faces cut by the field of view
pad_low = zeros(1,3);
pad_high = zeros(1,3);
for axis = 1:3
    slices = permute(head, [axis, setdiff(1:3, axis)]);
    touches_low = any(reshape(slices(1,:,:), 1, []));
    touches_high = any(reshape(slices(end,:,:), 1, []));
    width = round(padding / voxel_size(axis));
    if axis == inferior_axis
        pad_low(axis) = width * (touches_low && ~inferior_is_first);
        pad_high(axis) = width * (touches_high && inferior_is_first);
    elseif touches_low || touches_high
        pad_low(axis) = width;
        pad_high(axis) = width;
    end
end
voxel_shift = eye(4);
voxel_shift(1:3,4) = -pad_low;

%% Write masked and padded images
output_imgs = cell(size(input_imgs));
for i = 1:numel(input_imgs)
    header = spm_vol(input_imgs{i});
    if ~isequal(header.dim, size(head))
        error('%s is not on the voxel grid of %s.', input_imgs{i}, input_imgs{1});
    end
    img = spm_read_vols(header);
    img(~head) = 0;
    img = padarray(padarray(img, pad_low, 0, 'pre'), pad_high, 0, 'post');
    [filepath, name, ext] = fileparts(input_imgs{i});
    header = rmfield(header, 'private');
    header.fname = fullfile(filepath, [name '_head' ext]);
    header.dim = size(img);
    header.mat = header.mat * voxel_shift;
    spm_write_vol(header, img);
    output_imgs{i} = header.fname;
end

end % remove_background


function img = gaussian_smooth(img, sigma)
  % Separable Gaussian filter, sigma in voxels per axis.
  for axis = 1:3
      half_width = ceil(3 * sigma(axis));
      kernel = exp(-(-half_width:half_width).^2 / (2 * sigma(axis)^2));
      kernel = single(kernel / sum(kernel));
      kernel_size = ones(1,3);
      kernel_size(axis) = numel(kernel);
      img = convn(img, reshape(kernel, kernel_size), 'same');
  end
end % gaussian_smooth


function element = ellipsoid(radius, voxel_size)
  % Structuring element of a sphere with radius in mm on an anisotropic grid.
  half_width = floor(radius ./ voxel_size);
  [x, y, z] = ndgrid(-half_width(1):half_width(1), ...
                     -half_width(2):half_width(2), ...
                     -half_width(3):half_width(3));
  element = (x * voxel_size(1)).^2 + (y * voxel_size(2)).^2 + ...
            (z * voxel_size(3)).^2 <= radius^2;
end % ellipsoid


function mask = largest_component(mask)
  components = bwconncomp(mask, 6);
  [~, largest] = max(cellfun(@numel, components.PixelIdxList));
  mask = false(size(mask));
  mask(components.PixelIdxList{largest}) = true;
end % largest_component


function mask = fill_holes(mask, inferior_axis, inferior_is_first)
  % Fill holes with the inferior face of the volume closed by one slice.
  slice = zeros(1,3);
  slice(inferior_axis) = 1;
  kept = {':', ':', ':'};
  if inferior_is_first
      closed = imfill(padarray(mask, slice, true, 'pre'), 'holes');
      kept{inferior_axis} = 2:size(closed, inferior_axis);
  else
      closed = imfill(padarray(mask, slice, true, 'post'), 'holes');
      kept{inferior_axis} = 1:size(mask, inferior_axis);
  end
  mask = closed(kept{:});
end % fill_holes
