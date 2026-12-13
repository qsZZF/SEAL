function results = seal_mc_validate(plan, options)
%SEAL_MC_VALIDATE Regenerate from a recipe, solve every case and check replay.
%   r = seal_mc_validate(file, {'MNE','FOCUSS'});
%   r = seal_mc_validate(file, cfg);  % use cfg's solver and evaluation settings
%   check = seal_mc_validate(r.runDir);  % compare with the completed run
if isstruct(plan), plan = plan.runDir; end
if isfolder(plan), plan = fullfile(plan,'recipe.mat'); end
if ~isfile(plan)
    error('seal_mc:MissingPlan','Missing recipe.mat. For older runs use seal_mc_replay_trial.');
end
folder = fileparts(plan);
saved = struct('cfg',[],'metadata',table());
if isfile(fullfile(folder,'metadata.mat'))
    saved = load(fullfile(folder,'metadata.mat'),'cfg','metadata');
end
cfg = seal_mc_open_plan(plan,saved.cfg);
if nargin<2 && isempty(cfg.algorithms)
    defaults = seal_mc_default_config(cfg.profile);
    cfg.algorithms = defaults.algorithms;
end
if nargin>1
    if isstruct(options)
        % The recipe owns all generation inputs, including the thread count.
        for key = {'algorithms','algorithmOptions','metrics','outputDir','saveEveryScenario'}
            if isfield(options,key{1}), cfg.(key{1}) = options.(key{1}); end
        end
        if isfield(options,'paths') && isfield(options.paths,'algorithmRoot')
            cfg.paths.algorithmRoot = options.paths.algorithmRoot;
        end
    else
        cfg.algorithms = cellstr(options);
    end
end
if isempty(cfg.algorithms)
    error('seal_mc:NoAlgorithms','Specify one or more algorithms for validation.');
end
cfg.storageMode = 'parameters';
results = run_seal_monte_carlo(cfg);
m = results.metadata;
validation = struct('plan',string(plan),'generatedTrials',nnz(m.status=="ok"), ...
    'matchingTrials',0,'matchingRows',0,'comparedRows',0,'codeMatches',NaN, ...
    'failedRows',nnz(results.metrics.status=="failed"),'status',"fresh");
if ~isempty(saved.metadata)
    baseline = saved.metadata;
    if height(baseline)==height(m) && ismember('data_sha256',baseline.Properties.VariableNames)
        validation.matchingTrials = nnz(baseline.status=="ok" & m.status=="ok" & ...
            baseline.scenario_id==m.scenario_id & baseline.iteration==m.iteration & ...
            baseline.trial_seed==m.trial_seed & baseline.data_sha256==m.data_sha256);
    end
    if validation.matchingTrials~=height(m)
        validation.status = "data_mismatch";
    elseif isfile(fullfile(folder,'metrics.mat'))
        old = load(fullfile(folder,'metrics.mat'),'metrics');
        validation.codeMatches = isequal(saved.cfg.evaluationHash,results.cfg.evaluationHash);
        [validation.matchingRows,validation.comparedRows] = compareRows(old.metrics,results.metrics);
        validation.status = "comparison";
        if validation.codeMatches && isequaln(cfg.metrics,saved.cfg.metrics) && ...
                isequaln(cfg.algorithmOptions,saved.cfg.algorithmOptions) && ...
                isequal(sort(string(cfg.algorithms(:))),sort(string(saved.cfg.algorithms(:))))
            validation.status = "verified";
            if validation.matchingRows~=height(results.metrics) || height(old.metrics)~=height(results.metrics)
                validation.status = "metric_mismatch";
            end
        end
    elseif isempty(saved.cfg.algorithms)
        validation.status = "inputs_verified";
    else
        validation.status = "missing_baseline_metrics";
    end
end
if validation.failedRows>0 && validation.status~="data_mismatch", validation.status="failed"; end
results.validation = validation;
save(fullfile(results.runDir,'validation.mat'),'validation','-v7');
disp(validation)
end

function [matches,total] = compareRows(a,b)
% Align by trial and algorithm. Wall time and installation paths may differ.
keys = {'scenario_id','iteration','trial_seed','algorithm'};
[found,idx] = ismember(b(:,keys),a(:,keys),'rows');
a = a(idx(found),:);
b = b(found,:);
total = height(b);
fields = [seal_mc_metric_names(),{'iterations','converged', ...
    'realized_sensor_snr_db','realized_sensor_snr_reference_db'}];
x = a{:,fields};
y = b{:,fields};
same = (x==y) | (isnan(x)&isnan(y)) | ...
    (isfinite(x)&isfinite(y)&abs(x-y)<=1e-12+1e-9*max(abs(x),abs(y)));
matches = nnz(all(same,2) & a.status==b.status & a.exit_reason==b.exit_reason & b.status~="failed");
end
