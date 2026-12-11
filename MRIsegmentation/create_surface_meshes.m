function create_surface_meshes(input_img, numvertices, input_coordsys, ...
                               output_coordsys)
%
% Input:        input_img <string> fullpath to folder, where the results of
%                                  mysegment.m are stored
%               numvertices <integer> number of desired mesh vertices.
%               input_coordsys <string> name of coordinate system of input_img
%                                       (optional).
%               output_coordsys <string> name of desired coordinate system of
%                                        created meshes (optional).
%
% This function creates triangular surfaces meshes from scalp, skull, csf and
% white and gray matter (=whitegray) on the output of mysegment.m. It does the
% following:
% 1. Loads the tissue masks and combines gray and white matter to whitegray.
% 2. Saves the final segmentation as segmentedmri.
% 3. Calls the cgalsurf algorithm for creating a surface mesh for each tissue
%    class.
% 4. Repairs the meshes (unused vertices, small holes) and stops
%    if one of them is not a closed surface around its compartment.
% 5. Corrects for segmentation errors and smoothes the surfaces meshes.
% 6. Saves the final meshes.
%
% Example:
% create_surface_meshes('/tmp/head/1/'); expects outputs in directory
% /tmp/head/1/ with input files named: mask_air.nii, mask_skin.nii,
% mask_bone.nii, mask_csf.nii, mask_gray.nii, mask_white.nii
%
% (c) Nils Harmening, Daniel Miklody, May 2020
% Neurotechnology group, Technische Universität Berlin, Germany

[dirname, base_filename, ext] = fileparts(input_img);
if nargin > 1
  numverts = numvertices;
else
  numverts = 1922;
end

%% Create segmentation struct
mri = ft_read_mri(input_img);
if ~isfield(mri, 'unit')
  mri.unit = 'mm';
end
if nargin > 2
  segmentedmri.coordsys = input_coordsys;
else
  segmentedmri.coordsys = 'acpc';
end
segmentedmri.transform = mri.transform;
segmentedmri.unit = mri.unit;
segmentedmri.dim = mri.dim;

%% Load andycorrected segmentations
if ~numel(dir(fullfile(dirname,'segmentedmri.mat')))
    c1 = ft_read_mri(fullfile(dirname,'mask_air.nii'));
    c2 = ft_read_mri(fullfile(dirname,'mask_skin.nii'));
    c3 = ft_read_mri(fullfile(dirname,'mask_bone.nii'));
    c4 = ft_read_mri(fullfile(dirname,'mask_csf.nii'));
    c5 = ft_read_mri(fullfile(dirname,'mask_gray.nii'));
    c6 = ft_read_mri(fullfile(dirname,'mask_white.nii'));
    segmentedmri.air = c1.anatomy;
    segmentedmri.scalp = c2.anatomy;
    segmentedmri.skull = c3.anatomy;
    segmentedmri.csf = c4.anatomy;
    segmentedmri.gray = c5.anatomy;
    segmentedmri.white = c6.anatomy;
    segmentedmri.whitegray = double(segmentedmri.gray|segmentedmri.white);
    segmentedmri.brain = segmentedmri.whitegray|segmentedmri.csf;
    se = ones(3,3,3);
    segmentedmri.csf = segmentedmri.csf|imdilate(double(segmentedmri.brain),se);
    segmentedmri.skull = double((imdilate(double(segmentedmri.csf),se))|...
                                segmentedmri.skull&~segmentedmri.csf);
    segmentedmri.scalp = segmentedmri.scalp|...
                         imdilate(double(segmentedmri.skull),se);
    % keep the inner compartments off the inferior face of the volume
    [~, inferior_axis] = max(abs(segmentedmri.transform(3,1:3)));
    inferior_first = segmentedmri.transform(3,inferior_axis) > 0;
    num_slices = segmentedmri.dim(inferior_axis);
    inner = {'skull', 'csf', 'whitegray'};
    for i=1:numel(inner)
        slices = repmat({':'}, 1, 3);
        if inferior_first
            slices{inferior_axis} = 1:i;
        else
            slices{inferior_axis} = num_slices-i+1:num_slices;
        end
        segmentedmri.(inner{i})(slices{:}) = 0;
    end
    
    save(fullfile(dirname,'segmentedmri'), 'segmentedmri');
end
clear c1 c2 c3 c4 c5 c6

load(fullfile(dirname,'segmentedmri'));


if nargin > 3
  segmentedmri.anatomy = mri.anatomy;
  segmentedmri = ft_convert_coordsys(segmentedmri, output_coordsys);
  save(fullfile(dirname,strcat('segmentedmri_bem_',output_coordsys)), ...
       'segmentedmri');
end


%% Build surface meshes (4 meshes)
if ~numel(dir(fullfile(dirname, strcat('bnd4_', num2str(numverts), '.mat'))))
    fields = {'white', 'gray'};
    segmentedmri = rmfield(segmentedmri,fields);
    fields = {'air','brain'};
    segmentedmri = rmfield(segmentedmri,fields);
    cfg2 = [];
    cfg2.tissue = {'scalp','skull','csf','whitegray'};
    cfg2.numvertices = [numverts numverts numverts numverts];
    cfg2.transform = segmentedmri.transform;
    cfg2.method = 'projectmesh'; %'cgalmesh'; %

    bnd = ft_prepare_mesh(cfg2, segmentedmri);
    bnd = repair_meshes(bnd);
    voxel_volume = abs(det(segmentedmri.transform(1:3,1:3))) / 1000; % in ml
    compartment_volumes = cellfun(@(tissue) nnz(segmentedmri.(tissue)), ...
                                  cfg2.tissue) * voxel_volume;
    check_closed_surfaces(bnd, compartment_volumes);
    save(fullfile(dirname, strcat('bnd4_', num2str(numverts))), 'bnd');
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_scalp.tri')), ...
                bnd(1).pos, bnd(1).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_skull.tri')), ...
                bnd(2).pos, bnd(2).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_csf.tri')), ...
                bnd(3).pos, bnd(3).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_cortex.tri')), ...
                bnd(4).pos, bnd(4).tri);
end
clear segmentedmri

%% Correct outliers and smooth skull&brain&csf
if ~numel(dir(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                       '_corrected.mat'))))
    load(fullfile(dirname, strcat('bnd4_', num2str(numverts))));
    error_threshold = 25;
    smooth_meshes = [1 2 3 4];
    new_bnd = correct_bnd_errors(bnd, error_threshold, smooth_meshes);
    new_bnd = ft_convert_units(new_bnd,'mm');
    save(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                  '_corrected')), 'new_bnd');
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_corrected_scalp.tri')), ...
                new_bnd(1).pos, new_bnd(1).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_corrected_skull.tri')), ...
                new_bnd(2).pos, new_bnd(2).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_corrected_csf.tri')), ...
                new_bnd(3).pos, new_bnd(3).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_corrected_cortex.tri')), ...
                new_bnd(4).pos, new_bnd(4).tri);
end




%% Build surface meshes for HArtMuT

load(fullfile(dirname,'segmentedmri'));
segmentedmri = fix_terminal_cumOR_and_prepend(segmentedmri, 46, 5, 'zeros');
save(fullfile(dirname,'segmentedmri_bem_hartmut'), 'segmentedmri');


%% Build surface meshes (4 meshes)
if ~numel(dir(fullfile(dirname, strcat('bnd4_', num2str(numverts), '_hartmut.mat'))))
    fields = {'white', 'gray'};
    segmentedmri = rmfield(segmentedmri,fields);
    fields = {'air','brain'};
    segmentedmri = rmfield(segmentedmri,fields);
    cfg2 = [];
    cfg2.tissue = {'scalp','skull','csf','whitegray'};
    cfg2.numvertices = [numverts+300 numverts numverts numverts];
    cfg2.transform = segmentedmri.transform;
    cfg2.method = 'projectmesh'; %'cgalmesh'; %

    bnd = ft_prepare_mesh(cfg2, segmentedmri);
    bnd = repair_meshes(bnd);
    voxel_volume = abs(det(segmentedmri.transform(1:3,1:3))) / 1000; % in ml
    compartment_volumes = cellfun(@(tissue) nnz(segmentedmri.(tissue)), ...
                                  cfg2.tissue) * voxel_volume;
    check_closed_surfaces(bnd, compartment_volumes);
    save(fullfile(dirname, strcat('bnd4_', num2str(numverts), '_hartmut')), 'bnd');
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_scalp.tri')), ...
                bnd(1).pos, bnd(1).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_skull.tri')), ...
                bnd(2).pos, bnd(2).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_csf.tri')), ...
                bnd(3).pos, bnd(3).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_cortex.tri')), ...
                bnd(4).pos, bnd(4).tri);
end
clear segmentedmri

%% Correct outliers and smooth skull&brain&csf
if ~numel(dir(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                       '_hartmut_corrected.mat'))))
    load(fullfile(dirname, strcat('bnd4_', num2str(numverts), '_hartmut')));
    error_threshold = 25;
    smooth_meshes = [1 2 3 4];
    new_bnd = correct_bnd_errors(bnd, error_threshold, smooth_meshes);
    new_bnd = ft_convert_units(new_bnd,'mm');
    save(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                  '_hartmut_corrected')), 'new_bnd');
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_corrected_scalp.tri')), ...
                new_bnd(1).pos, new_bnd(1).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_corrected_skull.tri')), ...
                new_bnd(2).pos, new_bnd(2).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_corrected_csf.tri')), ...
                new_bnd(3).pos, new_bnd(3).tri);
    om_save_tri(fullfile(dirname, strcat('bnd4_', num2str(numverts), ...
                                         '_hartmut_corrected_cortex.tri')), ...
                new_bnd(4).pos, new_bnd(4).tri);
end

end %create_surface_meshes




function [bnd] = repair_meshes(bnd)
  % Removes the vertices that no triangle uses and closes holes of up to 200
  % boundary edges by a triangle fan around their centroid. The orientation
  % of the triangles is kept.
  % (c) Eike Middell, October 2026
  max_hole_edges = 200;
  for ii=1:numel(bnd)
      pos = bnd(ii).pos;
      tri = bnd(ii).tri;

      used = false(size(pos,1),1);
      used(tri(:)) = true;
      new_index = cumsum(used);
      pos = pos(used,:);
      tri = new_index(tri);

      % a boundary edge is a directed edge without its reverse
      edges = [tri(:,[1 2]); tri(:,[2 3]); tri(:,[3 1])];
      boundary = edges(~ismember(edges(:,[2 1]), edges, 'rows'),:);
      num_closed = 0;
      if ~isempty(boundary)
          next = containers.Map(boundary(:,1), boundary(:,2));
          unused = containers.Map(boundary(:,1), true(size(boundary,1),1));
          while ~isempty(keys(unused))
              start = keys(unused);
              start = start{1};
              loop = start;
              vertex = next(start);
              remove(unused, start);
              while vertex ~= start && isKey(unused, vertex)
                  loop(end+1) = vertex;
                  remove(unused, vertex);
                  vertex = next(vertex);
              end
              if vertex ~= start || numel(loop) < 3 || ...
                 numel(loop) > max_hole_edges
                  continue
              end
              pos(end+1,:) = mean(pos(loop,:), 1);
              centroid = size(pos,1);
              for j=1:numel(loop)
                  tri(end+1,:) = [loop(mod(j, numel(loop)) + 1) loop(j) ...
                                  centroid];
              end
              num_closed = num_closed+1;
          end
      end

      if ~all(used) || num_closed > 0
          fprintf('Mesh %d: removed %d unused vertices, closed %d holes.\n', ...
                  ii, sum(~used), num_closed);
      end
      bnd(ii).pos = pos;
      bnd(ii).tri = tri;
  end
end %repair_meshes


function check_closed_surfaces(bnd, compartment_volumes)
  % Stops when a mesh has boundary or non-manifold edges or encloses less
  % than 80 % of its compartment, i.e. only a shell of it.
  % Meshes in mm, compartment_volumes in ml.
  % (c) Eike Middell, October 2026
  defects = {};
  for ii=1:numel(bnd)
      pos = bnd(ii).pos;
      tri = bnd(ii).tri;
      enclosed = abs(sum(dot(pos(tri(:,1),:), ...
                             cross(pos(tri(:,2),:), pos(tri(:,3),:)), 2))) / 6000;
      edges = sort([tri(:,[1 2]); tri(:,[2 3]); tri(:,[3 1])], 2);
      [~, ~, edge_index] = unique(edges, 'rows');
      triangles_per_edge = accumarray(edge_index, 1);
      num_boundary = nnz(triangles_per_edge == 1);
      num_nonmanifold = nnz(triangles_per_edge > 2);
      fprintf(['Mesh %d: %d vertices, %d boundary edges, %d non-manifold ' ...
               'edges, encloses %.0f of %.0f ml.\n'], ii, size(pos,1), ...
              num_boundary, num_nonmanifold, enclosed, ...
              compartment_volumes(ii));
      if num_boundary > 0 || num_nonmanifold > 0 || ...
         enclosed < 0.8 * compartment_volumes(ii)
          defects{end+1} = num2str(ii);
      end
  end
  if ~isempty(defects)
      error('create_surface_meshes:defect', ...
            ['Mesh %s is not a closed surface around its compartment. ' ...
             'Raise the number of vertices or check the tissue masks.'], ...
            strjoin(defects, ', '));
  end
end %check_closed_surfaces


function [nrm] = normals(pnt, tri, opt)
  % Compute the surface normals of a triangular mesh for each triangle or for
  % each vertex.
  % Adapted from fieldtrip/private/normals.m

	npnt = size(pnt,1);
	ntri = size(tri,1);

	% shift to center
	pnt(:,1) = pnt(:,1)-mean(pnt(:,1),1);
	pnt(:,2) = pnt(:,2)-mean(pnt(:,2),1);
	pnt(:,3) = pnt(:,3)-mean(pnt(:,3),1);

	% compute triangle normals
	v2 = pnt(tri(:,2),:) - pnt(tri(:,1),:);
	v3 = pnt(tri(:,3),:) - pnt(tri(:,1),:);
	nrm_tri = cross(v2, v3);
	if strcmp(opt, 'faces')
	  % normalise
	  nrm = nrm_tri ./ (sqrt(sum(nrm_tri.^2, 2)) * ones(1,3));

        elseif strcmp(opt, 'vertices')
	  % compute vertex normals
	  nrm_pnt = zeros(npnt, 3);
	  for i=1:ntri
	    nrm_pnt(tri(i,1),:) = nrm_pnt(tri(i,1),:) + nrm_tri(i,:);
	    nrm_pnt(tri(i,2),:) = nrm_pnt(tri(i,2),:) + nrm_tri(i,:);
	    nrm_pnt(tri(i,3),:) = nrm_pnt(tri(i,3),:) + nrm_tri(i,:);
	  end
	  % normalise
	  nrm = nrm_pnt ./ (sqrt(sum(nrm_pnt.^2, 2)) * ones(1,3));
	end
end %normals


function [c] = cross(a,b)
  % Fast cross product to replace the MATLAB standard version
  c = [a(:,2).*b(:,3)-a(:,3).*b(:,2) a(:,3).*b(:,1)-a(:,1).*b(:,3) ...
       a(:,1).*b(:,2)-a(:,2).*b(:,1)];
end %cross


function [bnd] = correct_bnd_errors(bnd, errorthreshold, smooth)
  % Correction of triangular surface meshes for abnormal vertex outliers and
  % application of smoothing routines.
  num_corrected=0;
  for ii=1:numel(bnd)
      for j=1:size(bnd(ii).tri,1)
          if (norm(bnd(ii).pos(bnd(ii).tri(j,1),:) - ...
                   bnd(ii).pos(bnd(ii).tri(j,2),:)) > errorthreshold)
              if (norm(bnd(ii).pos(bnd(ii).tri(j,1),:) - ...
                       bnd(ii).pos(bnd(ii).tri(j,3),:)) > errorthreshold)
                  [nb_row nb_col] = find(bnd(ii).tri == bnd(ii).tri(j,1));
                  nbs = unique(bnd(ii).tri(nb_row,:));
                  nbs(nbs==bnd(ii).tri(j,1)) = [];
                  bnd(ii).pos(bnd(ii).tri(j,1),:) = sum(bnd(ii).pos(nbs,:)) ...
                                                    / numel(nbs);
                  num_corrected = num_corrected+1;
              elseif (norm(bnd(ii).pos(bnd(ii).tri(j,2),:) - ...
                           bnd(ii).pos(bnd(ii).tri(j,3),:)) > errorthreshold)
                  [nb_row nb_col] = find(bnd(ii).tri == bnd(ii).tri(j,2));
                  nbs = unique(bnd(ii).tri(nb_row,:));
                  nbs(nbs==bnd(ii).tri(j,2)) = [];
                  bnd(ii).pos(bnd(ii).tri(j,2),:) = sum(bnd(ii).pos(nbs,:)) ...
                                                    / numel(nbs);
                  num_corrected = num_corrected+1;
              end
          elseif (norm(bnd(ii).pos(bnd(ii).tri(j,2),:) - ...
                       bnd(ii).pos(bnd(ii).tri(j,3),:)) > errorthreshold) ...
                 && (norm(bnd(ii).pos(bnd(ii).tri(j,1),:) - ...
                         bnd(ii).pos(bnd(ii).tri(j,3),:)) > errorthreshold)
              [nb_row nb_col] = find(bnd(ii).tri == bnd(ii).tri(j,3));
              nbs = unique(bnd(ii).tri(nb_row,:));
              nbs(nbs==bnd(ii).tri(j,3)) = [];
              bnd(ii).pos(bnd(ii).tri(j,3),:) = sum(bnd(ii).pos(nbs,:)) / ...
                                                numel(nbs);
              num_corrected = num_corrected+1;
          end
      end
  end

  if smooth
      for ii=smooth
          bnd(ii).pos = lpflow_trismooth(bnd(ii).pos,bnd(ii).tri);
      end
  end
  disp(strcat('Corrected ', num2str(num_corrected), ' vertex positions.'));
end %correct_bnd_errors


function xyzn=lpflow_trismooth(xyz,t)
  % Laplace flow mesh smoothing for vertex ring
  %
  % Reference:    1) Zhang and Hamza, (2006) Vertex-based anisotropic
  %               smoothing of 3D mesh data, IEEE CCECE
  % Acknowledgement:
  %               Q. Fang: iso2mesh (http://iso2mesh.sf.net)
  %
  % Input:        xyz <nx3> vertex coordinates
  %               t <mx3> triangulation index array
  % Output:       xyzn <nx3> updates vertex coordinates
  % Version:      1
  % JOK 300709

  % I/O check:
  if nargin~=2
      error('Wrong # of input')
  end
  if nargout ~= 1
      error('Output is a single array, wrong designation!')
  end
  nt= size(t);
  if nt(2)~=3
      error('Triangle element matrix should be mx3!')
  end
  mp = size(xyz);
  if mp(2)~=3
      error('Vertices should be nx3!')
  end

  % Initialize etc.
  k=0;
  [conn,connnum,count]=neighborelem(t,max(max(t)));
  xyzn = xyz;
  while k<length(xyz)
      k=k+1;
      % Find vertex neighborhood
      indt01=conn{k}; % Element indices
      indv01 = t(indt01,:);
      indv01 = unique(indv01(:));
      vdist = xyz(indv01,:)-repmat(xyz(k,:),length(indv01),1);
      dist = sqrt(sum(vdist.*vdist,2));
      indaux1 = find(dist==0);
      vdist(indaux1,:) =[];
      d=length(vdist); % Cardinality of vertex
      if isempty(dist)
          xyzn(k,:)  = NaN;
      end
      vcorr = sum(vdist/d,1);
      xyzn(k,:) = xyz(k,:)+vcorr;
  end
end % lpflow_trismooth


function om_save_stl(filename, pos, tri, solidname)
	% Save a triangular mesh to ASCII STL (facet normals computed from geometry).
	if nargin < 4 || isempty(solidname)
			[~,solidname,~] = fileparts(filename);
	end
	fid = fopen(filename, 'w');
	if fid < 0, error('Cannot open %s for writing.', filename); end
	fprintf(fid, 'solid %s\n', solidname);

	v1 = pos(tri(:,2),:) - pos(tri(:,1),:);
	v2 = pos(tri(:,3),:) - pos(tri(:,1),:);
	n  = cross(v1, v2);                         % uses the vectorized cross below
	nn = sqrt(sum(n.^2,2)); n = n ./ (nn + eps);

	for i = 1:size(tri,1)
			fprintf(fid, '  facet normal %.6g %.6g %.6g\n', n(i,1), n(i,2), n(i,3));
			fprintf(fid, '    outer loop\n');
			fprintf(fid, '      vertex %.6g %.6g %.6g\n', pos(tri(i,1),1), pos(tri(i,1),2), pos(tri(i,1),3));
			fprintf(fid, '      vertex %.6g %.6g %.6g\n', pos(tri(i,2),1), pos(tri(i,2),2), pos(tri(i,2),3));
			fprintf(fid, '      vertex %.6g %.6g %.6g\n', pos(tri(i,3),1), pos(tri(i,3),2), pos(tri(i,3),3));
			fprintf(fid, '    endloop\n');
			fprintf(fid, '  endfacet\n');
	end
	fprintf(fid, 'endsolid %s\n', solidname);
	fclose(fid);
end


function seg2 = fix_terminal_cumOR_and_prepend(seg, nPad, nSlices, padModeOther)
% Like previous function, but in padModeOther='copyterminal' it ALSO fills the
% original inferior empty slices (1..kT-1) for each non-scalp tissue with its
% own terminal content (slice kT), so tissues don't "disappear" below.
%
% The inferior end is taken from seg.transform (voxel axis along world z).

if nargin < 4 || isempty(padModeOther)
  padModeOther = 'zeros';
end

assert(isfield(seg,'scalp') && ndims(seg.scalp)==3, 'seg.scalp must be a 3D volume.');
assert(isfield(seg,'transform') && all(size(seg.transform)==[4 4]), 'seg.transform (4x4) is required.');

seg2 = seg;

dim = size(seg.scalp);
nx = dim(1); ny = dim(2); nz = dim(3);

% tissue-like fields
fn = fieldnames(seg);
tissues = {};
for i=1:numel(fn)
  f = fn{i};
  v = seg.(f);
  if (islogical(v) || isnumeric(v)) && ndims(v)==3 && all(size(v)==dim)
    tissues{end+1} = f; %#ok<AGROW>
  end
end

% the slices below are counted along the third axis from the inferior end
[~, inferior_axis] = max(abs(seg.transform(3,1:3)));
inferior_first = seg.transform(3,inferior_axis) > 0;
axis_order = [setdiff(1:3, inferior_axis), inferior_axis];
for it = 1:numel(tissues)
  seg2.(tissues{it}) = permute(seg2.(tissues{it}), axis_order);
  if ~inferior_first
    seg2.(tissues{it}) = flip(seg2.(tissues{it}), 3);
  end
end
dim = size(seg2.scalp);
nx = dim(1); ny = dim(2); nz = dim(3);

% -------- SCALP: walking cumulative OR over first nSlices non-empty region --------
scalpBin = (seg2.scalp ~= 0);
has = squeeze(any(any(scalpBin,1),2));
k0 = find(has, 1, 'first');
if isempty(k0), error('Scalp segmentation is empty.'); end
kEnd = min(nz, k0 + nSlices - 1);

scalpClass = class(seg2.scalp);
cum = (seg2.scalp(:,:,kEnd) ~= 0);   % start from kEnd

for k = (kEnd-1):-1:k0
  cum = cum | (seg2.scalp(:,:,k) ~= 0);
  seg2.scalp(:,:,k) = cast(cum, scalpClass);
end

% fill all slices below k0 (including any empty slices) with final cum
if k0 > 1
  seg2.scalp(:,:,1:k0-1) = repmat(cast(cum, scalpClass), 1, 1, k0-1);
end

scalpPadSlice = cast(cum, scalpClass);

% -------- OTHER TISSUES: optionally fill their inferior empty region too --------
if strcmpi(padModeOther, 'copyterminal')
  for it = 1:numel(tissues)
    t = tissues{it};
    if strcmpi(t,'scalp')
      continue;
    end
    vol = seg2.(t);

    bin = (vol ~= 0);
    hasT = squeeze(any(any(bin,1),2));
    kT = find(hasT, 1, 'first');

    if ~isempty(kT) && kT > 1
      % Fill 1..kT-1 with slice kT (this is the key correction)
      seg2.(t)(:,:,1:kT-1) = repmat(vol(:,:,kT), 1, 1, kT-1);
    end
  end
end

% -------- Prepend nPad slices to ALL tissues (keep alignment) --------
newNz = nz + nPad;

for it = 1:numel(tissues)
  t = tissues{it};
  vol = seg2.(t);
  cls = class(vol);

  if islogical(vol)
    volNew = false(nx, ny, newNz);
  else
    volNew = zeros(nx, ny, newNz, cls);
  end

  if strcmpi(t,'scalp')
    padSlice = scalpPadSlice;
  else
    switch lower(padModeOther)
      case 'zeros'
        if islogical(vol), padSlice = false(nx, ny);
        else,             padSlice = zeros(nx, ny, cls);
        end
      case 'copyterminal'
        % now that we've filled inferior region, slice 1 is guaranteed non-empty if tissue exists
        padSlice = vol(:,:,1);
      otherwise
        error('Unknown padModeOther: %s', padModeOther);
    end
  end

  volNew(:,:,1:nPad) = repmat(padSlice, 1, 1, nPad);
  volNew(:,:,nPad+1:end) = vol;

  seg2.(t) = volNew;
end

% back to the axis order of the input
for it = 1:numel(tissues)
  if ~inferior_first
    seg2.(tissues{it}) = flip(seg2.(tissues{it}), 3);
  end
  seg2.(tissues{it}) = ipermute(seg2.(tissues{it}), axis_order);
end
seg2.dim = size(seg2.scalp);

% slices added before the first one shift the voxel indices
if inferior_first
  Shift = eye(4);
  Shift(inferior_axis,4) = -nPad;
  seg2.transform = seg2.transform * Shift;
end

fprintf(['Scalp: walking OR fill k0=%d..kEnd=%d, filled below k0. ', ...
         'Other tissues: padModeOther=%s (and filled inferior empty region if copyterminal). ', ...
         'Prepended %d slices.\n'], ...
         k0, kEnd, padModeOther, nPad);

end

