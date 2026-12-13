function [results, check] = example_monte_carlo(outputDir)
%EXAMPLE_MONTE_CARLO Generate, solve and verify two fixed BEM cases.
%   From the repository root:
%       addpath('SEAL_MonteCarlo')
%       [results, check] = example_monte_carlo();
%   Supply outputDir to keep the results outside this checkout.

cfg = seal_mc_default_config('bem8');
if nargin > 0, cfg.outputDir = outputDir; end
cfg.scenarios.caseIndices = [3 7];   % one and two extended patches, 0 dB
cfg.algorithms = {'MNE','sLORETA','Champagne'};
plan = seal_mc_create_plan(cfg);
results = seal_mc_validate(plan,cfg);
disp(results.metrics(:,{'scenario_id','n_patch','algorithm','MeanDLE', ...
    'TopTrueAreaDice','AveragePrecision','status','error_message'}));
check = seal_mc_validate(results.runDir);
assert(check.validation.status=="verified",'The replay did not match. Inspect check.validation.');
end
