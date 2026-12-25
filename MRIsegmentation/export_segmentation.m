function export_segmentation(input_img, segmented_img, out_dir)
%
% Input:        input_img <string> fullpath to the MRI image the user gave
%               segmented_img <string> fullpath to the image the pipeline
%                                      segmented: input_img itself or its
%                                      _head or _RAS version (optional,
%                                      default input_img)
%               out_dir <string> folder for the exported files (optional,
%                                default 'segmentation' beside input_img)
%
% This function collects the files a head model needs into one folder, on the
% grid of input_img. It does the following:
% 1. If segmented_img is on the grid of input_img, it copies the tissue masks,
%    the scalp and cortex surfaces, parcels.json and the deformation fields.
% 2. If segmented_img is input_img padded (same directions and voxel size,
%    origin moved by whole voxels, input volume inside; remove_background), it
%    crops the masks and iy_ to the grid of input_img, keeping their stored
%    values and scale factor, and shifts the voxel indices of the surfaces.
%    Scalp vertices outside the input volume are moved onto its faces. Tissue
%    removed by the crop and scalp vertices moved by more than 0.01 mm give a
%    warning.
% 3. On any other grid (preprocessing with ATRA), it copies the files and warns
%    that they are not on the grid of input_img.
% 4. It writes segmentation.json with the version of this pipeline, of SPM12
%    and CAT12, and the numbers of steps 2 and 3.
% The deformation fields y_ and iy_ are named after input_img.
%
% Example:
% export_segmentation('/tmp/head/1/T1.nii', '/tmp/head/1/T1_head.nii');
% Results are stored in /tmp/head/1/segmentation/: mask_{air,skin,bone,csf,
% gray,white}.nii, mask_scalp.obj, mask_brain.obj, cortex_{pial,mid,white,
% inflated}.obj, parcels.json, y_T1.nii, iy_T1.nii and segmentation.json.
%
% (c) Nils Harmening, December 2026
% Neurotechnology group and IBS-lab, Technische Universität Berlin, Germany

pipeline_version = '1.3.0';
format_version = 1;
clip_tolerance = 0.01; % mm
tissues = {'air', 'skin', 'bone', 'csf', 'gray', 'white'};
surfaces = {'mask_scalp.obj', 'mask_brain.obj', 'cortex_pial.obj', ...
            'cortex_mid.obj', 'cortex_white.obj'};

if nargin < 2 || isempty(segmented_img)
    segmented_img = input_img;
end
[input_dir, input_name] = fileparts(input_img);
[segmented_dir, segmented_name] = fileparts(segmented_img);
if nargin < 3 || isempty(out_dir)
    out_dir = fullfile(input_dir, 'segmentation');
end
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end
source = @(name) fullfile(segmented_dir, name);
target = @(name) fullfile(out_dir, name);
masks = strcat('mask_', tissues, '.nii');
warps = {['y_' segmented_name '.nii'], ['y_' input_name '.nii']; ...
         ['iy_' segmented_name '.nii'], ['iy_' input_name '.nii']};

[input_dim, input_mat] = image_grid(input_img);
[segmented_dim, segmented_mat] = image_grid(segmented_img);
offset = padding_offset(input_dim, input_mat, segmented_dim, segmented_mat);
cropped = ~isempty(offset) && ...
          (any(offset) || ~isequal(input_dim, segmented_dim));
removed = cell2struct(num2cell(zeros(size(tissues))), tissues, 2);
clipped = 0;
largest_clip = 0;
copies = {'cortex_inflated.obj', 'cortex_inflated.obj'; ...
          'parcels.json', 'parcels.json'; warps{1,:}};

if isempty(offset)
    warning('MRIsegmentation:export_segmentation:notOnInputGrid', ...
            ['%s is neither on the grid of %s nor padded around it; the ' ...
             'files in %s are not on the grid of the input image.'], ...
            segmented_img, input_img, out_dir);
end
if cropped
    fprintf(['%s is %s padded, its voxel (%d, %d, %d) is voxel (0, 0, 0) ' ...
             'of the input; cropping to the input grid.\n'], ...
            segmented_img, input_img, offset);
    for src = [masks, warps(2,1)]
        [dim, mat] = image_grid(source(src{1}));
        if ~isequal(dim, segmented_dim) || ...
           max(abs(mat(:) - segmented_mat(:))) > 1e-4
            error('%s is not on the grid of %s.', source(src{1}), ...
                  segmented_img);
        end
    end
    for i = 1:numel(tissues)
        removed.(tissues{i}) = crop_nifti(source(masks{i}), ...
                                          target(masks{i}), offset, input_img);
        if removed.(tissues{i})
            warning('MRIsegmentation:export_segmentation:removedTissue', ...
                    'The crop to the input grid removed %d voxels of %s.', ...
                    removed.(tissues{i}), tissues{i});
        end
    end
    crop_nifti(source(warps{2,1}), target(warps{2,2}), offset, input_img);
    scalp = shift_obj(source(surfaces{1}), target(surfaces{1}), offset, ...
                      input_dim);
    for i = 2:numel(surfaces)
        shift_obj(source(surfaces{i}), target(surfaces{i}), offset);
    end
    voxel_size = sqrt(sum(input_mat(1:3,1:3).^2, 1));
    [clipped, largest_clip] = outside_volume(scalp, input_dim, voxel_size, ...
                                             clip_tolerance);
    if clipped
        warning('MRIsegmentation:export_segmentation:clippedScalp', ...
                ['%d vertices of mask_scalp.obj lay more than %g mm outside ' ...
                 'the input volume, at most %.2f mm; moved onto its faces.'], ...
                clipped, clip_tolerance, largest_clip);
    end
else
    copies = [copies; [masks; masks]'; warps(2,:); [surfaces; surfaces]'];
end
for i = 1:size(copies, 1)
    [status, message] = copyfile(source(copies{i,1}), target(copies{i,2}));
    if ~status
        error('Copying %s failed: %s', source(copies{i,1}), message);
    end
end

%% segmentation.json
[~, spm_revision] = spm('Ver');
[cat_release, cat_revision] = cat_version;
record = struct('format_version', format_version, ...
                'pipeline', 'MRIsegmentation', ...
                'version', pipeline_version, ...
                'tools', struct('SPM12', ['r' spm_revision], ...
                                'CAT12', sprintf('%s r%s', ...
                                    strrep(cat_release, 'CAT', ''), ...
                                    cat_revision)), ...
                'cropped_to_input_grid', cropped, ...
                'removed_voxels', removed, ...
                'clipped_scalp_vertices', clipped, ...
                'largest_scalp_clip_mm', round(largest_clip, 6));
fid = fopen(target('segmentation.json'), 'w');
fprintf(fid, '%s\n', jsonencode(record, 'PrettyPrint', true));
fclose(fid);

end % export_segmentation


function [dim, mat] = image_grid(filename)
  % Shape of the first three axes and voxel-to-world matrix of a NIfTI image.
  header = spm_vol(filename);
  dim = header(1).dim(1:3);
  mat = header(1).mat;
end % image_grid


function offset = padding_offset(inner_dim, inner_mat, outer_dim, outer_mat)
  % Voxel of the outer grid at the first voxel of the inner grid, minus one,
  % if the outer grid is the inner one padded, else empty.
  tolerance = 1e-3;
  offset = [];
  if max(max(abs(inner_mat(1:3,1:3) - outer_mat(1:3,1:3)))) > tolerance
      return
  end
  shift = outer_mat(1:3,1:3) \ (inner_mat(1:3,4) - outer_mat(1:3,4));
  rounded = round(shift');
  if any(abs(shift' - rounded) > tolerance) || any(rounded < 0) || ...
     any(rounded + inner_dim > outer_dim)
      return
  end
  offset = rounded;
end % padding_offset


function removed = crop_nifti(src, dst, offset, reference)
  % Write src cropped to the grid of reference; return the number of nonzero
  % stored values removed. The header of src is kept except for the first
  % three dimensions and the geometry, which are taken from reference.
  [header, machine, dim, precision] = read_nifti_header(src);
  [ref_header, ref_machine, ref_dim] = read_nifti_header(reference);
  if ~strcmp(machine, ref_machine)
      error('%s and %s differ in byte order.', src, reference);
  end
  header(43:48) = ref_header(43:48);   % dim[1..3]
  header(77:92) = ref_header(77:92);   % pixdim[0..3]
  header(253:328) = ref_header(253:328); % qform, sform, quaternion, srow
  shape = ref_dim(2:4);

  fid = fopen(src, 'r', machine);
  fseek(fid, numel(header), 'bof');
  data = fread(fid, prod(dim(2:dim(1)+1)), ['*' precision]);
  fclose(fid);
  data = reshape(data, [dim(2:4), numel(data) / prod(dim(2:4))]);
  kept = data(offset(1) + (1:shape(1)), offset(2) + (1:shape(2)), ...
              offset(3) + (1:shape(3)), :);
  removed = nnz(data) - nnz(kept);

  fid = fopen(dst, 'w', machine);
  fwrite(fid, header, 'uint8');
  fwrite(fid, kept, precision);
  fclose(fid);
end % crop_nifti


function [header, machine, dim, precision] = read_nifti_header(filename)
  % Bytes of a single-file NIfTI-1 image before its data, byte order,
  % dimensions and data type.
  precisions = containers.Map([2 4 8 16 64 256 512 768 1024 1280], ...
                              {'uint8', 'int16', 'int32', 'float32', ...
                               'float64', 'int8', 'uint16', 'uint32', ...
                               'int64', 'uint64'});
  for machine = {'ieee-le', 'ieee-be'}
      fid = fopen(filename, 'r', machine{1});
      if fid < 0
          error('Cannot open %s.', filename);
      end
      if fread(fid, 1, 'int32') == 348
          break
      end
      fclose(fid);
      fid = -1;
  end
  if fid < 0
      error('%s is not a NIfTI-1 image.', filename);
  end
  machine = machine{1};
  fseek(fid, 40, 'bof');
  dim = fread(fid, 8, 'int16')';
  fseek(fid, 70, 'bof');
  datatype = fread(fid, 1, 'int16');
  fseek(fid, 108, 'bof');
  vox_offset = fread(fid, 1, 'float32');
  fseek(fid, 344, 'bof');
  magic = fread(fid, 4, '*char')';
  fseek(fid, 0, 'bof');
  header = fread(fid, vox_offset, '*uint8');
  fclose(fid);
  if ~strcmp(magic, ['n+1' char(0)])
      error('%s is not a single-file NIfTI-1 image.', filename);
  end
  if ~isKey(precisions, datatype)
      error('%s has the unsupported NIfTI data type %d.', filename, datatype);
  end
  precision = precisions(datatype);
end % read_nifti_header


function shifted = shift_obj(src, dst, offset, shape)
  % Write the OBJ src with every vertex minus offset, faces and number format
  % kept. With shape, each coordinate is then clipped to the volume of that
  % grid (1-based voxel index 0.5 to n + 0.5). Returns the shifted vertices
  % before the clip.
  fid = fopen(src, 'r');
  text = fread(fid, Inf, '*uint8')';
  fclose(fid);
  line_ends = find(text == newline);
  if isempty(line_ends) || line_ends(end) < numel(text)
      line_ends(end+1) = numel(text);
  end
  lines = string(mat2cell(char(text), 1, diff([0, line_ends])));
  is_vertex = startsWith(lines, "v ");
  vertex_lines = lines(is_vertex)';
  bodies = strip(vertex_lines, 'right', newline);
  bodies = strip(bodies, 'right', char(13));
  endings = extractAfter(vertex_lines, strlength(bodies));
  tokens = split(strtrim(bodies), whitespacePattern);
  if size(tokens, 2) < 4
      tokens = tokens';
  end
  tokens = tokens(:,2:4);
  if any(cellfun(@isempty, regexp(cellstr(tokens), ...
                                  '^[+-]?(\d+\.?\d*|\.\d+)$', 'once')), 'all')
      error('%s has vertex coordinates in an unsupported number format.', src);
  end

  % Decimal arithmetic: value = mantissa / 10^decimals
  has_point = contains(tokens, '.');
  decimals = zeros(size(tokens));
  decimals(has_point) = strlength(extractAfter(tokens(has_point), '.'));
  mantissa = double(erase(tokens, '.'));
  negative = startsWith(tokens, '-');
  mantissa = mantissa - offset .* 10.^decimals;
  negative = mantissa < 0 | (mantissa == 0 & negative & offset == 0);
  shifted = mantissa ./ 10.^decimals;
  if nargin > 3
      high = repmat(2 * shape + 1, size(mantissa, 1), 1);
      below = 2 * mantissa < 10.^decimals;
      above = 2 * mantissa > high .* 10.^decimals;
      clip = below | above;
      decimals(clip) = max(decimals(clip), 1);
      bound = ones(size(mantissa));
      bound(above) = high(above);
      mantissa(clip) = bound(clip) .* 10.^decimals(clip) / 2;
      negative(clip) = false;
  end

  coordinates = strings(size(mantissa));
  for d = unique(decimals(:))'
      selected = decimals == d;
      digits = compose(sprintf('%%0%dd', d + 1), abs(mantissa(selected)));
      if d > 0
          digits = insertBefore(digits, strlength(digits) - d + 1, '.');
      end
      coordinates(selected) = digits;
  end
  coordinates(negative) = "-" + coordinates(negative);
  lines(is_vertex) = "v " + join(coordinates, " ", 2) + endings;

  fid = fopen(dst, 'w');
  fwrite(fid, char(join(lines, "")), 'uint8');
  fclose(fid);
end % shift_obj


function [count, largest] = outside_volume(vertices, shape, voxel_size, ...
                                           tolerance)
  % Number of vertices (1-based voxel indices) more than tolerance mm outside
  % the volume, which reaches half a voxel beyond the first and last voxel
  % centre, and their largest distance to it in mm (0 with none).
  excess = max(0.5 - vertices, 0) + max(vertices - (shape + 0.5), 0);
  distance = sqrt(sum((excess .* voxel_size).^2, 2));
  outside = distance > tolerance;
  count = nnz(outside);
  largest = max([0; distance(outside)]);
end % outside_volume
