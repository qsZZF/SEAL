function rows = example_replay_scenario_algorithms(run, id, algorithms, limit)
%EXAMPLE_REPLAY_SCENARIO_ALGORITHMS Apply selected solvers to a saved scenario.
%   rows = example_replay_scenario_algorithms(results,2,{'MNE','FOCUSS'});
if nargin < 1, run = []; end
if nargin < 2, id = 1; end
if nargin < 4 || isempty(limit), limit = Inf; end
if ~isstruct(run)
    folder = run;
    if isempty(folder), folder = seal_mc_latest_run(); end
    run = load(fullfile(folder,'metadata.mat'),'metadata','cfg');
    run.runDir = folder;
end
if nargin < 3, algorithms = run.cfg.algorithms; end
algorithms = cellstr(algorithms);
assert(~isempty(algorithms),'Choose at least one algorithm for replay.');
file = fullfile(run.runDir,'model.mat');
if isfile(file), run.model = load(file); end
idx = find(run.metadata.scenario_id==id);
assert(~isempty(idx),'No trial for scenario %d.',id);
idx = idx(1:min(end,limit));
out = cell(numel(algorithms),numel(idx));
for j = 1:numel(idx)
    trial = seal_mc_replay_trial(run,idx(j));
    for a = 1:numel(algorithms)
        out{a,j} = seal_mc_solve_trial(trial,algorithms{a});
    end
end
rows = struct2table(vertcat(out{:}),'AsArray',true);
disp(rows(:,{'iteration','algorithm','status','MeanDLE','AveragePrecision', ...
    'TopTrueAreaDice','runtime_sec','error_message'}));
end
