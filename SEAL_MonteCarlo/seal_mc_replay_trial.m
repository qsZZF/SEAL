function trial = seal_mc_replay_trial(run, selector)
%SEAL_MC_REPLAY_TRIAL Rebuild a trial by row or scenario_id/iteration.
%   Accept a run directory or the struct returned by run_seal_monte_carlo.
if nargin < 1 || isempty(run), run = seal_mc_latest_run(); end
if nargin < 2, selector = 1; end
if isstruct(run)
    folder = run.runDir;
    file = fullfile(folder,'recipe.mat');
else
    file = run;
    if isfolder(file), file=fullfile(file,'recipe.mat'); end
    folder = fileparts(file);
    if isfile(fullfile(folder,'metadata.mat'))
        run = load(fullfile(folder,'metadata.mat'),'metadata','cfg');
    else
        run = struct('cfg',[],'metadata',table());
    end
end
if isempty(run.metadata) || ~ismember('rois',run.metadata.Properties.VariableNames)
    cfg = seal_mc_open_plan(file,run.cfg);
    grid = seal_mc_scenarios(cfg);
    n = cfg.numIterations;
    if isnumeric(selector)
        validateattributes(selector,{'numeric'},{'scalar','integer','>=',1,'<=',n*numel(grid)});
        id = ceil(selector/n);
        j = mod(selector-1,n)+1;
    else
        id = selector.scenario_id; j = selector.iteration;
        if ~ismember(id,1:numel(grid)) || ~ismember(j,1:n)
            error('seal_mc:Selector','No matching trial.');
        end
    end
    seed = seal_mc_seed(cfg.randomSeed,grid(id),j);
    if isstruct(selector) && isfield(selector,'trial_seed') && selector.trial_seed~=seed
        error('seal_mc:Selector','Trial seed does not match the plan.');
    end
    if ~isempty(run.metadata)
        row = run.metadata((id-1)*n+j,:);
        if row.status~="ok", error('seal_mc:GenerationFailed','%s',row.error_message); end
        if row.trial_seed~=seed || row.scenario_id~=id || row.iteration~=j
            error('seal_mc:ReplayMismatch','Trial index or seed no longer matches the plan.');
        end
    end
    trial = seal_mc_run_trial(cfg,id,j,seed);
    if ~isempty(run.metadata) && seal_mc_trial_digest(trial)~=row.data_sha256
        error('seal_mc:ReplayMismatch','Source or sensor data differs from the recorded trial.');
    end
    return
end
m = run.metadata;
if isnumeric(selector)
    validateattributes(selector,{'numeric'},{'scalar','integer','>=',1,'<=',height(m)});
    row = m(selector,:);
else
    match = m.scenario_id==selector.scenario_id & m.iteration==selector.iteration;
    if isfield(selector,'trial_seed'), match = match & m.trial_seed==selector.trial_seed; end
    if nnz(match)~=1, error('seal_mc:Selector','Expected exactly one matching trial.'); end
    row = m(match,:);
end

if ismember('status',m.Properties.VariableNames) && row.status~="ok"
    error('seal_mc:GenerationFailed','Original generation failed: %s',row.error_message);
end
cfg = run.cfg;
if isfield(cfg,'numThreads')
    previous = maxNumCompThreads(cfg.numThreads);
    cleanup = onCleanup(@() maxNumCompThreads(previous));
end
local = seal_mc_default_config();
if ~isfolder(cfg.paths.sealRoot), cfg.paths.sealRoot = local.paths.sealRoot; end
if ~isfield(cfg.paths,'algorithmRoot') || ~isfolder(cfg.paths.algorithmRoot)
    cfg.paths.algorithmRoot = local.paths.algorithmRoot;
end
paths = seal_mc_setup(cfg,'generation'); %#ok<NASGU>
modelFile = fullfile(folder,'model.mat');
if isfield(run,'model') || isfile(modelFile)
    if isfield(run,'model'), model = run.model; else, model = load(modelFile); end
    L = model.L; cortex = model.cortex; time = model.time;
elseif isfield(cfg,'matlabVersion')
    error('seal_mc:MissingModel','Missing frozen model: %s',modelFile);
else
    % Legacy runs reference separate gain/cortex MAT files.
    [L,cortex,time] = seal_mc_load_forward_model(cfg);
end
s = struct('nPatch',row.n_patch,'snrDb',row.snr_db,'patchAreaMm2',row.patch_area_mm2, ...
    'waveformType',char(row.waveform_type),'noiseType',char(row.noise_type));
trial = seal_mc_run_trial(cfg,s,row.iteration,row.trial_seed,cortex,L,time,row.rois{1});
trial.scenario_id = row.scenario_id;
trial.savedMetadata = row.generator_metadata{1};
saved = cellfun(@(v) v(:),row.active_indices{1},'UniformOutput',false);
current = cellfun(@(v) v(:),trial.activeIndices,'UniformOutput',false);
if ~isequal(saved,current) || ~isequal(row.seed_vertices{1},trial.seedVertices)
    error('seal_mc:ReplayMismatch','Replayed vertices differ from the saved trial.');
end
if isfield(cfg,'matlabVersion') && ~isequaln(trial.metadata,trial.savedMetadata)
    error('seal_mc:ReplayMismatch','Replayed generator metadata differs from the saved trial.');
end
end
