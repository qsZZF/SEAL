function [row, estimate] = seal_mc_solve_trial(trial, algorithm, cfg)
%SEAL_MC_SOLVE_TRIAL Run and score one algorithm on an existing trial.
%   [row, X] = seal_mc_solve_trial(trial,'MNE')
if nargin < 3, cfg = trial.cfg; end
if isfield(cfg,'numThreads') && maxNumCompThreads~=cfg.numThreads
    previous = maxNumCompThreads(cfg.numThreads);
    restoreThreads = onCleanup(@() maxNumCompThreads(previous));
end
s = trial.scenario;
solverSeed = mod(trial.seed+2,2^32);
metricSeed = mod(trial.seed+3,2^32);
if isfield(s,'referenceId')
    if ~isfield(cfg,'profile') || ~strcmp(cfg.profile,trial.cfg.profile)
        error('seal_mc:FixedProtocol','Use the configuration of the generated reference trial.');
    end
    % Preserve the original benchmark's solver initialization per case.
    solverSeed = 919999 + 16*strcmp(cfg.profile,'bem8') + s.referenceId;
    metricSeed = 8000 + s.referenceId;
end
row = struct('scenario_id',trial.scenario_id,'iteration',trial.iteration,'trial_seed',trial.seed, ...
    'solver_seed',solverSeed,'metric_seed',metricSeed, ...
    'algorithm',string(algorithm),'n_patch',s.nPatch,'snr_db',s.snrDb,'patch_area_mm2',s.patchAreaMm2, ...
    'waveform_type',string(s.waveformType),'noise_type',string(s.noiseType), ...
    'realized_sensor_snr_reference_db',NaN,'realized_sensor_snr_db',NaN, ...
    'runtime_sec',NaN,'solver_file',"",'iterations',NaN,'converged',NaN,'exit_reason',"", ...
    'status',"failed",'failed_stage',"generation",'error_message',"");
for name = seal_mc_metric_names(), row.(name{1}) = NaN; end
estimate = [];
if isfield(trial,'error_message')
    row.error_message = trial.error_message;
    return
end
row.realized_sensor_snr_reference_db = trial.metadata.realized_sensor_snr_reference_db;
row.realized_sensor_snr_db = trial.metadata.realized_sensor_snr_db;
old = rng;
guard = onCleanup(@() rng(old));
rng(solverSeed,'twister');
row.failed_stage = "solver";
timer = tic;
try
    [estimate, info] = seal_mc_run_algorithm(algorithm,trial.sensor,trial.leadfield, ...
        trial.noiseCovariance,trial.cortex,cfg);
    row.runtime_sec = toc(timer);
    row.solver_file = string(info.file);
    row.iterations = info.iterations;
    row.converged = info.converged;
    row.exit_reason = string(info.exitReason);
    row.failed_stage = "evaluation";
    rng(metricSeed,'twister');
    row = seal_mc_evaluate_estimate(row,estimate,trial.source,trial.activeIndices, ...
        trial.seedVertices,trial.cortex,cfg);
    row.status = "ok";
    if ~any(estimate(:)), row.status = "empty"; end
    row.failed_stage = "";
catch ME
    if isnan(row.runtime_sec), row.runtime_sec = toc(timer); end
    row.error_message = string(ME.message);
end
end
