function [cases, model] = generate_reference_cases(modelPath, outputPath, caseIndices)
%GENERATE_REFERENCE_CASES Sixteen paired physical-unit source-imaging cases.
%   [cases,model] = generate_reference_cases(modelPath,[],[3 7]) generates
%   only the requested original cases in benchmark order without writing files.
%   Omit outputPath to save cases.mat as usual.
folder = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(modelPath), modelPath = fullfile(folder, 'model.mat'); end
if nargin < 2, outputPath = fullfile(folder, 'cases.mat'); end
if nargin < 3, caseIndices = 1:16; end
validateattributes(caseIndices,{'numeric'},{'vector','integer','positive','<=',16,'nonempty'});
selected = ismember(1:16,caseIndices);
sealRoot = fileparts(fileparts(fileparts(folder)));
oldPath = path;
oldRng = rng;
cleanup = onCleanup(@() restoreSession(oldPath, oldRng));
rng(20261205,'twister');
addpath(fullfile(sealRoot, 'DataGeneration'));
raw = load(modelPath);
if isfield(raw, 'model'), raw = raw.model; end
vertices = double(raw.vertices_m);
faces = double(raw.faces);
L = double(raw.L);
nVertices = size(vertices, 1);
nChannels = size(L, 1);
assert(size(L, 2) == nVertices, 'The reference model must use one fixed orientation per vertex.');
assert(size(faces, 2) == 3 && all(faces(:) >= 1 & faces(:) <= nVertices), ...
    'Model faces must be one-based triangle indices.');

edge = sort([faces(:,[1 2]); faces(:,[2 3]); faces(:,[3 1])], 2);
edge = unique(edge, 'rows');
adjacency = sparse([edge(:,1);edge(:,2)], [edge(:,2);edge(:,1)], ...
    1, nVertices, nVertices);
lengths = sqrt(sum((vertices(edge(:,1),:) - vertices(edge(:,2),:)).^2, 2));
surfaceGraph = graph(edge(:,1), edge(:,2), lengths, nVertices);
v1 = vertices(faces(:,1),:);
v2 = vertices(faces(:,2),:);
v3 = vertices(faces(:,3),:);
faceArea = sqrt(sum(cross(v2-v1, v3-v1, 2).^2, 2))/2;
vertexAreaMm2 = 1e6*accumarray(faces(:), repmat(faceArea/3, 3, 1), [nVertices 1]);
cortex = struct('Vertices', vertices, 'Faces', faces, 'VertConn', adjacency);

directions = vertices ./ sqrt(sum(vertices.^2, 2));
targets = [0.55 0.1 0.83; -0.55 -0.15 0.82];
targets = targets ./ sqrt(sum(targets.^2, 2));
[~, seeds] = max(directions * targets', [], 1);
geodesic = distances(surfaceGraph, seeds);
radii = [0.012 0.022];
assert(geodesic(1,seeds(2)) > 2*max(radii), 'Chosen source centers are too close.');

sfreq = 256;
time = (0:255)/sfreq;
waveforms = [sin(2*pi*10*time).*exp(-0.5*((time-0.32)/0.13).^2); ...
    sin(2*pi*16*time+pi/3).*exp(-0.5*((time-0.64)/0.14).^2)];
waveforms = waveforms - mean(waveforms, 2);
waveforms = waveforms ./ max(abs(waveforms), [], 2);
reference = eye(nChannels) - ones(nChannels)/nChannels;
Q = null(ones(1,nChannels));
model = struct('Lraw', L, 'Lavg', reference*L, 'L_reduced', Q'*L, ...
    'Q', Q, 'vertices_m', vertices, 'faces', faces, 'VertConn', adjacency, ...
    'VertexArea_mm2', vertexAreaMm2, 'channel_names', {raw.channel_names}, ...
    'sfreq', sfreq, 'time', time, 'source_units', 'A m', 'sensor_units', 'V');
if isfield(raw, 'normals'), model.normals = raw.normals; end

snrs = [-5 0 10 20];
caseCells = cell(1, 16);
offset = 0;
for nSources = [1 2]
    for radiusIndex = 1:numel(radii)
        ids = offset + (1:numel(snrs));
        offset = ids(end);
        requested = find(selected(ids));
        if isempty(requested), continue; end
        radius = radii(radiusIndex);
        rois = repmat(struct('seedvox', [], 'patch_indices', [], ...
            'spatial_weights', [], 'waveform_params', []), 1, nSources);
        area = zeros(nSources, 1);
        for source = 1:nSources
            patch = find(geodesic(source,:) <= radius)';
            weights = exp(-log(2)*(geodesic(source,patch)'/radius).^2);
            rois(source).seedvox = seeds(source);
            rois(source).patch_indices = patch;
            rois(source).spatial_weights = weights;
            rois(source).waveform_params = struct('waveformtype', 'custom', ...
                'samplingRate', sfreq, 'amplitude', 1e-9, 'waveform', waveforms(source,:));
            area(source) = sum(vertexAreaMm2(patch));
        end
        unionPatch = vertcat(rois.patch_indices);
        assert(numel(unique(unionPatch)) == numel(unionPatch), 'Source patches must not overlap.');
        [truth, active, sourceMetadata] = seal_generate_source_activity( ...
            cortex, rois, time, [], struct('num_orientations', 1, 'random_seed', 20261205));
        % Keep each spatial configuration's noise realization fixed across SNRs.
        noiseSeed = 20261205 + 100*nSources + radiusIndex;
        for s = requested
            index = ids(s);
            snrDb = snrs(s);
            options = struct('random_seed', noiseSeed, 'source_activity', truth, ...
                'active_indices', {active}, 'source_snr_db', inf, ...
                'sensor_noise_type', 'white', 'sensor_snr_db', snrDb, ...
                'sensor_snr_mode', 'global_rms', 'center_sensor_time', false, ...
                'average_reference', true);
            [Y, Yclean, noise, S, sensorMetadata] = seal_generate_sensor_activity( ...
                cortex, rois, time, L, options);
            noiseCov = (noise*noise')/size(noise,2);
            noiseCov = (noiseCov+noiseCov')/2;
            achieved = 10*log10(sum(Yclean(:).^2)/sum(noise(:).^2));
            assert(abs(achieved-snrDb) < 1e-9, 'Requested global RMS SNR was not achieved.');
            assert(all(isfinite(Y(:))) && all(isfinite(S(:))), 'Generated data must be finite.');
            caseCells{index} = struct('id', sprintf('case_%02d', index), ...
                'n_sources', nSources, 'radius_mm', 1000*radius, ...
                'target_snr_db', snrDb, 'achieved_snr_db', achieved, ...
                'Y', Y, 'Yclean', Yclean, 'noise', noise, 'noiseCov', noiseCov, ...
                'Y_reduced', Q'*Y, 'noiseCov_reduced', Q'*noiseCov*Q, ...
                'S', S, 'active_indices', {active}, 'seed_vertices', seeds(1:nSources), ...
                'actual_area_mm2', area, 'spatial_weights', {{rois.spatial_weights}}, ...
                'noise_seed', noiseSeed, 'source_metadata', sourceMetadata, ...
                'sensor_metadata', sensorMetadata);
        end
    end
end
cases = [caseCells{selected}];
if isempty(outputPath), return; end
protocol = struct('description', '1/2 patches x 12/22 mm geodesic radius x -5/0/10/20 dB', ...
    'noise_covariance', 'Oracle NN''/T from the same simulated noise, shared by both implementations', ...
    'reference', 'Average reference; Q is an orthonormal rank-M-1 sensor basis', ...
    'purpose', 'Implementation agreement screen, not an unbiased clinical-performance benchmark');
save(outputPath, 'model', 'cases', 'protocol', '-v7');
fprintf('Generated %d cases: %d channels, %d vertices, %d samples at %d Hz.\n', ...
    numel(cases), nChannels, nVertices, numel(time), sfreq);
if all(selected)
    fprintf('Per-patch areas (small/large): %s / %s mm^2.\n', ...
        mat2str(cases(1).actual_area_mm2'), mat2str(cases(5).actual_area_mm2'));
end
end

function restoreSession(oldPath, oldRng)
path(oldPath);
rng(oldRng);
end
