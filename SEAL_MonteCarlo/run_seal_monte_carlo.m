function results = run_seal_monte_carlo(cfg)
%RUN_SEAL_MONTE_CARLO Generate once per trial and compare selected algorithms.
%   Use cfg.algorithms = {} to prepare a reproducible dataset without solving.
if nargin < 1 || isempty(cfg), cfg = seal_mc_default_config(); end
if ~isfield(cfg,'profile'), cfg.profile='quick'; end
if ~isfield(cfg,'storageMode'), cfg.storageMode='parameters'; end
if ~isfield(cfg,'numThreads'), cfg.numThreads=1; end
cfg.storageMode = validatestring(cfg.storageMode,{'parameters','snapshot'});
compact = strcmp(cfg.storageMode,'parameters');
fixed = ismember(cfg.profile,{'bem8','sphere16'});
assert(~fixed || compact,'Fixed benchmarks use storageMode=parameters.');
recipe = seal_mc_recipe(cfg);
previous = maxNumCompThreads(cfg.numThreads);
restoreThreads = onCleanup(@() maxNumCompThreads(previous));
validateattributes(cfg.numIterations,{'numeric'},{'integer','positive','scalar','finite'});
scenarios = seal_mc_scenarios(cfg);
methods = cellstr(cfg.algorithms);
n = cfg.numIterations;
k = numel(methods);
if k == 0
    if isfield(cfg,'evaluationHash'), cfg=rmfield(cfg,'evaluationHash'); end
    paths = seal_mc_setup(cfg,'generation'); %#ok<NASGU>
else
    paths = seal_mc_setup(cfg); %#ok<NASGU>
    cfg.evaluationHash = seal_mc_evaluation_hash(cfg);
end
L=[]; cortex=[]; time=[];
if ~fixed, [L,cortex,time] = seal_mc_load_forward_model(cfg); end
runDir = fullfile(cfg.outputDir,['seal_mc_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
[ok,msg] = mkdir(runDir);
assert(ok && isempty(msg),'Cannot create fresh output folder %s. %s',runDir,msg);
save(fullfile(runDir,'recipe.mat'),'recipe','-v7');
if ~compact, save(fullfile(runDir,'model.mat'),'L','cortex','time'); end
cfg.matlabVersion = version;
scores = cell(n*k,numel(scenarios));
records = cell(n,numel(scenarios));
fprintf('SEAL Monte Carlo: %d scenarios x %d trials x %d algorithms\n',numel(scenarios),n,k);
for id = 1:numel(scenarios)
    s = scenarios(id);
    for j = 1:n
        seed = seal_mc_seed(cfg.randomSeed,s,j);
        try
            trial = seal_mc_run_trial(cfg,s,j,seed,cortex,L,time);
        catch ME
            if fixed, rethrow(ME); end
            % Keep failed trials in the denominator and in the replay index.
            trial = struct('scenario',s,'iteration',j,'seed',seed,'error_message',string(ME.message));
        end
        trial.scenario_id = id;
        records{j,id} = metadataRow(trial,compact);
        for a = 1:k
            scores{(j-1)*k+a,id} = seal_mc_solve_trial(trial,methods{a},cfg);
        end
    end
    if cfg.saveEveryScenario
        saveScenario(runDir,id,s,records(:,id),scores(:,id),cfg);
    end
end
metrics = asTable(scores);
metadata = asTable(records);
summary = seal_mc_summarize_results(metrics);
save(fullfile(runDir,'metadata.mat'),'metadata','cfg','scenarios','-v7');
if ~isempty(metrics)
    save(fullfile(runDir,'metrics.mat'),'metrics','-v7');
    save(fullfile(runDir,'summary.mat'),'summary','-v7');
    writetable(metrics,fullfile(runDir,'metrics.csv'));
    writetable(summary,fullfile(runDir,'summary.csv'));
end
results = struct('metrics',metrics,'metadata',metadata,'summary',summary, ...
    'runDir',string(runDir),'cfg',cfg,'scenarios',scenarios, ...
    'recipeFile',string(fullfile(runDir,'recipe.mat')));
fprintf('Saved %d trials (%d generation failures) to %s\n',height(metadata), ...
    nnz(metadata.status=="failed"),runDir);
end

function r = metadataRow(t,compact)
s = t.scenario;
r = struct('scenario_id',t.scenario_id,'iteration',t.iteration,'trial_seed',t.seed, ...
    'n_patch',s.nPatch,'snr_db',s.snrDb,'patch_area_mm2',s.patchAreaMm2, ...
    'waveform_type',string(s.waveformType),'noise_type',string(s.noiseType), ...
    'data_sha256',"",'actual_area_mm2',{{[]}},'status',"ok",'error_message',"");
if ~compact
    r.seed_vertices={[]}; r.active_indices={[]}; r.rois={[]}; r.generator_metadata={[]};
end
if isfield(t,'error_message')
    r.status = "failed";
    r.error_message = t.error_message;
else
    r.data_sha256 = seal_mc_trial_digest(t);
    if ~compact
        r.seed_vertices = {t.seedVertices};
        r.active_indices = {t.activeIndices};
        r.rois = {t.rois};
        r.generator_metadata = {t.metadata};
    end
    r.actual_area_mm2 = {t.metadata.actual_area_mm2};
end
end

function out = asTable(rows)
out = table();
if ~isempty(rows), out = struct2table(vertcat(rows{:}),'AsArray',true); end
end

function saveScenario(folder,id,scenario,records,scores,cfg)
prefix = fullfile(folder,sprintf('scenario_%03d_',id));
metadata = asTable(records);
metrics = asTable(scores);
save([prefix 'metadata.mat'],'metadata','scenario','cfg','-v7');
if ~isempty(metrics)
    save([prefix 'metrics.mat'],'metrics','scenario','-v7');
    writetable(metrics,[prefix 'metrics.csv']);
end
end
