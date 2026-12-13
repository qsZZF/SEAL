function hashes = seal_mc_evaluation_hash(cfg)
% Keep solver and evaluation provenance separate from the data recipe.
root = fileparts(fileparts(mfilename('fullpath')));
files = dir(fullfile(cfg.paths.algorithmRoot,'**','*.m'));
paths = sort(fullfile({files.folder},{files.name}));
hashes.solvers = seal_mc_file_digest([paths {fullfile(root,'seal_mc_run_algorithm.m')}]);
metrics = fullfile(cfg.paths.sealRoot,'Validation','Metrics');
hashes.metrics = seal_mc_file_digest({fullfile(root,'seal_mc_solve_trial.m'), ...
    fullfile(root,'seal_mc_evaluate_estimate.m'),fullfile(root,'seal_mc_summarize_results.m'), ...
    fullfile(root,'private','seal_mc_metric_names.m'),fullfile(metrics,'seal_evaluate_spatial_metrics.m'), ...
    fullfile(metrics,'calculate_emd_sinkhorn.m')});
end
