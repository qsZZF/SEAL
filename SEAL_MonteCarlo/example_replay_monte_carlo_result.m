function [trial, estimate, row] = example_replay_monte_carlo_result(run, selector, algorithm)
%EXAMPLE_REPLAY_MONTE_CARLO_RESULT Replay one saved trial and score an algorithm.
%   [trial,X,row] = example_replay_monte_carlo_result(results,1,'MNE');
if nargin < 1, run = []; end
if nargin < 2, selector = 1; end
if nargin < 3, algorithm = 'sLORETA'; end
trial = seal_mc_replay_trial(run,selector);
[row,estimate] = seal_mc_solve_trial(trial,algorithm);
scores = struct2table(row,'AsArray',true);
disp(scores(:,{'scenario_id','iteration','algorithm','status','MeanDLE', ...
    'TopTrueAreaDice','AveragePrecision','runtime_sec','error_message'}));
end
