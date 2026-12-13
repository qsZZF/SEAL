function guard = seal_mc_setup(cfg, stage)
%SEAL_MC_SETUP Add only SEAL generators, metrics and one solver snapshot.
% Keep the returned guard in scope for the duration of the computation.
root = cfg.paths.sealRoot;
if ~isfolder(root)
    local = seal_mc_default_config();
    root = local.paths.sealRoot;
end
solvers = fullfile(root,'Algorithms','resources','SEAL_Validated_SourceImaging_20261211');
if isfield(cfg.paths,'algorithmRoot'), solvers = cfg.paths.algorithmRoot; end
parts = {fullfile(root,'DataGeneration'),fullfile(root,'Validation','Metrics'),solvers};
if nargin > 1
    switch stage
        case 'generation', parts = parts(1);
        case 'evaluation', parts = parts(2);
        case 'solver', parts = parts(3);
    end
end
for k = 1:numel(parts)
    if ~isfolder(parts{k}), error('seal_mc:MissingPath','Missing directory: %s',parts{k}); end
end
before = path;
guard = onCleanup(@() path(before));
if strcmp(parts{end},solvers), parts{end} = genpath(solvers); end
addpath(parts{:},'-begin');
metrics = fullfile(root,'Validation','Metrics');
if any(strcmp(parts,metrics))
    for entry = {'seal_evaluate_spatial_metrics','calculate_emd_sinkhorn'}
        name = entry{1};
        assert(strcmpi(which(name),fullfile(metrics,[name '.m'])), ...
            'seal_mc:MetricPath','Unexpected metric on path: %s',which(name));
    end
end
if any(strcmp(parts,fullfile(root,'DataGeneration')))
    for entry = {'source_activity','sensor_activity','sensor_noise','waveform'}
        name = ['seal_generate_' entry{1}];
        assert(strcmpi(which(name),fullfile(root,'DataGeneration',[name '.m'])), ...
            'seal_mc:GeneratorPath','Unexpected generator on path: %s',which(name));
    end
end
end
