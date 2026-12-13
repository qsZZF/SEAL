function [cases,model] = generate_bem_cases(modelPath,outputPath,caseIndices)
%GENERATE_BEM_CASES Eight paired simulations on the existing fsaverage BEM.
%   [cases,model] = generate_bem_cases(modelPath,[],[3 7]) generates only
%   the requested original cases in benchmark order without writing files.
%   Omit the output argument to save the standard cases and manifest.
folder = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(modelPath), modelPath = fullfile(folder,'model.mat'); end
if nargin < 2, outputPath = fullfile(folder,'cases.mat'); end
if nargin < 3, caseIndices = 1:8; end
validateattributes(caseIndices,{'numeric'},{'vector','integer','positive','<=',8,'nonempty'});
selected = ismember(1:8,caseIndices);
sealRoot = fileparts(fileparts(fileparts(folder)));
oldPath = path;
oldRng = rng;
cleanup = onCleanup(@() restoreSession(oldPath,oldRng));
rng(20261207,'twister');
addpath(fullfile(sealRoot,'DataGeneration'));
raw = load(modelPath);
vertices = double(raw.vertices_m);
faces = double(raw.faces);
hemisphere = double(raw.hemisphere(:));
L = double(raw.L);
[nChannels,nVertices] = size(L);
assert(size(vertices,1)==nVertices && numel(hemisphere)==nVertices);
assert(all(faces(:)>=1 & faces(:)<=nVertices));
assert(all(hemisphere(faces(:,1))==hemisphere(faces(:,2))) && ...
    all(hemisphere(faces(:,2))==hemisphere(faces(:,3))), 'Faces connect different hemispheres.');
edges = unique(sort([faces(:,[1 2]);faces(:,[2 3]);faces(:,[3 1])],2),'rows');
edgeLengths = sqrt(sum((vertices(edges(:,1),:)-vertices(edges(:,2),:)).^2,2));
adjacency = sparse([edges(:,1);edges(:,2)],[edges(:,2);edges(:,1)],1,nVertices,nVertices);
surfaceGraph = graph(edges(:,1),edges(:,2),edgeLengths,nVertices);
faceArea = sqrt(sum(cross(vertices(faces(:,2),:)-vertices(faces(:,1),:), ...
    vertices(faces(:,3),:)-vertices(faces(:,1),:),2).^2,2))/2;
vertexArea = 1e6*accumarray(faces(:),repmat(faceArea/3,3,1),[nVertices,1]);
assert(all(vertexArea>0), 'Every source needs an area and a connected mesh neighborhood.');
cortex = struct('Vertices',vertices,'Faces',faces,'VertConn',adjacency);
seeds = zeros(1,2);
for h = 0:1
    indices = find(hemisphere==h);
    points = vertices(indices,:);
    % Superior-lateral sites, independently in each anatomical hemisphere.
    center = median(points,1);
    score = (points(:,3)-center(3))/.03 + abs(points(:,1)-center(1))/.04 ...
        - abs(points(:,2)-center(2))/.05;
    [~,best] = max(score);
    seeds(h+1) = indices(best);
end
geodesic = distances(surfaceGraph,seeds);
sfreq = 256;
time = (0:127)/sfreq;
waves = [sin(2*pi*10*time).*exp(-0.5*((time-.16)/.065).^2); ...
    sin(2*pi*16*time+pi/3).*exp(-0.5*((time-.32)/.07).^2)];
waves = waves-mean(waves,2);
waves = waves./max(abs(waves),[],2);
Q = null(ones(1,nChannels));
projection = eye(nChannels)-ones(nChannels)/nChannels;
model = struct('Lraw',L,'Lavg',projection*L,'L_reduced',Q'*L,'Q',Q, ...
    'vertices_m',vertices,'faces',faces,'VertConn',adjacency,'VertexArea_mm2',vertexArea, ...
    'channel_names',{raw.channel_names},'normals',raw.normals,'hemisphere',hemisphere, ...
    'source_vertex_ids',raw.source_vertex_ids,'sfreq',sfreq,'time',time, ...
    'source_units','A m','sensor_units','V');
caseCells = cell(1,8);
snrs = [0 10];
offset = 0;
manifest = cell(8,9);
for nSources = [1 2]
    for nPatchVertices = [1 5]
        ids = offset + (1:numel(snrs));
        offset = ids(end);
        requested = find(selected(ids));
        if isempty(requested), continue; end
        rois = repmat(struct('seedvox',[],'patch_indices',[],'spatial_weights',[], ...
            'waveform_params',[]),1,nSources);
        area = zeros(nSources,1);
        radius = zeros(nSources,1);
        for source = 1:nSources
            [orderedDistances,order] = sort(geodesic(source,:));
            % SEAL canonicalizes explicit vertex indices with unique(). Index
            % the distances in that same order before assigning the weights.
            patch = sort(order(1:nPatchVertices))';
            assert(all(isfinite(orderedDistances(1:nPatchVertices))));
            assert(all(hemisphere(patch)==source-1));
            radius(source) = orderedDistances(nPatchVertices);
            weights = exp(-log(2)*(geodesic(source,patch)'/max(radius(source),realmin)).^2);
            rois(source) = struct('seedvox',seeds(source),'patch_indices',patch, ...
                'spatial_weights',weights,'waveform_params',struct('waveformtype','custom', ...
                'samplingRate',sfreq,'amplitude',1e-9,'waveform',waves(source,:)));
            area(source) = sum(vertexArea(patch));
        end
        support = vertcat(rois.patch_indices);
        assert(numel(unique(support))==numel(support));
        [truth,active,sourceMetadata] = seal_generate_source_activity( ...
            cortex,rois,time,[],struct('num_orientations',1,'random_seed',20261207));
        for source = 1:nSources
            idx = active{source}(:);
            assert(isequal(idx,rois(source).patch_indices));
            assert(norm(truth(idx,:)-rois(source).spatial_weights*truth(seeds(source),:),'fro') ...
                <= 1e-12*norm(truth(idx,:),'fro'),'BEM patch and weight order differ.');
        end
        seed = 20261207+100*nSources+nPatchVertices;
        for s = requested
            index = ids(s);
            snrDb = snrs(s);
            options = struct('random_seed',seed,'source_activity',truth, ...
                'active_indices',{active},'source_snr_db',inf,'sensor_noise_type','white', ...
                'sensor_snr_db',snrDb,'sensor_snr_mode','global_rms', ...
                'center_sensor_time',false,'average_reference',true);
            [Y,Yclean,noise,S,sensorMetadata] = seal_generate_sensor_activity(cortex,rois,time,L,options);
            Cn = noise*noise'/numel(time); Cn = (Cn+Cn')/2;
            reducedNoise = Q'*Cn*Q; reducedNoise = (reducedNoise+reducedNoise')/2;
            achieved = 10*log10(sum(Yclean(:).^2)/sum(noise(:).^2));
            assert(abs(achieved-snrDb)<1e-9 && all(isfinite(Y(:))));
            caseCells{index} = struct('id',sprintf('bem_%02d',index),'n_sources',nSources, ...
                'patch_vertices',nPatchVertices,'radius_mm',1000*max(radius), ...
                'target_snr_db',snrDb,'achieved_snr_db',achieved,'Y',Y,'Yclean',Yclean, ...
                'noise',noise,'noiseCov',Cn,'Y_reduced',Q'*Y,'noiseCov_reduced',reducedNoise, ...
                'S',S,'active_indices',{active},'seed_vertices',seeds(1:nSources), ...
                'actual_area_mm2',area,'patch_radius_mm',1000*radius, ...
                'noise_seed',seed,'source_metadata',sourceMetadata,'sensor_metadata',sensorMetadata);
            if isempty(outputPath), continue; end
            manifest(index,:) = {caseCells{index}.id,nSources,nPatchVertices,snrDb,achieved, ...
                sum(area),mat2str(area',8),mat2str(1000*radius',8),mat2str(seeds(1:nSources))};
        end
    end
end
cases = [caseCells{selected}];
if isempty(outputPath), return; end
protocol = struct('model','Existing local fsaverage three-layer BEM solution', ...
    'design','1/2 patches x 1/5 connected cortical vertices x 0/10 dB', ...
    'area','Triangle-area estimate on the coarse cortical source mesh, not fine cortical area', ...
    'noise_covariance','Oracle NN''/T shared by both implementations', ...
    'scope','Fixed orientation, common forward, implementation comparison without anatomical mismatch');
save(outputPath,'model','cases','protocol','-v7');
[outFolder,base] = fileparts(outputPath);
if strcmp(base,'cases'), base = 'case'; end
caseTable = cell2table(manifest(selected,:),'VariableNames',{'CaseID','NSources','PatchVertices','SNRdB', ...
    'AchievedSNRdB','TotalAreaMm2','PatchAreasMm2','PatchRadiiMm','SeedIndices'});
writetable(caseTable,fullfile(outFolder,[char(base) '_manifest.csv']));
fprintf('Generated %d BEM cases: %d channels, %d sources, %d time points.\n', ...
    numel(cases),nChannels,nVertices,numel(time));
disp(caseTable);
end

function restoreSession(oldPath,oldRng)
path(oldPath);
rng(oldRng);
end
