function [Y, Yclean, N, S, metadata] = seal_generate_sensor_activity(cortex, ROIs, timeVector, leadfield, options)
%SEAL_GENERATE_SENSOR_ACTIVITY Generate source and sensor-level simulated data.
%   [Y, Yclean, N, S, metadata] = seal_generate_sensor_activity(...)
%
%   This wrapper generates or accepts source activity, projects it through a
%   leadfield, and optionally adds sensor-level noise.
%
%   Common options:
%       .random_seed
%       .correlated_setting
%       .source_activity        optional Nsources x Ntime matrix, e.g. NMM data
%       .active_indices         optional active source indices for metadata
%       .source_snr_db          default inf; finite values add source noise
%       .source_noise_activity  optional Nsources x Ntime source/background noise
%       .source_noise_type      default 'resting_pinknoise'
%       .sensor_noise_type      default 'pink'; use 'none' to disable
%       .sensor_snr_db          default 10; inf disables effective sensor noise
%       .sensor_snr_mode        'robust_global_rms' | 'global_rms' | 'active_rms'
%       .sensor_snr_clip_quantile default 0.95
%       .center_sensor_time    default true, remove temporal mean per channel
%       .average_reference      default true
%       .real_noise             required when sensor_noise_type='real'

if nargin < 5 || isempty(options)
    options = struct();
end

if ~isfield(options, 'correlated_setting')
    options.correlated_setting = [];
end
if ~isfield(options, 'source_snr_db')
    options.source_snr_db = inf;
end
if ~isfield(options, 'source_noise_type')
    options.source_noise_type = 'resting_pinknoise';
end
if ~isfield(options, 'sensor_noise_type')
    options.sensor_noise_type = 'pink';
end
if ~isfield(options, 'sensor_snr_db')
    options.sensor_snr_db = 10;
end
if ~isfield(options, 'sensor_snr_mode')
    options.sensor_snr_mode = 'robust_global_rms';
end
if ~isfield(options, 'sensor_snr_clip_quantile')
    options.sensor_snr_clip_quantile = 0.95;
end
if ~isfield(options, 'center_sensor_time')
    options.center_sensor_time = true;
end
if ~isfield(options, 'average_reference')
    options.average_reference = true;
end

sourceOptions = struct();
if isfield(options, 'random_seed')
    sourceOptions.random_seed = options.random_seed;
end
if isfield(options, 'num_orientations')
    sourceOptions.num_orientations = options.num_orientations;
end

if isfield(options, 'source_activity') && ~isempty(options.source_activity)
    S = double(options.source_activity);
    if size(S, 1) ~= size(leadfield, 2)
        error('options.source_activity has %d sources, expected %d.', size(S, 1), size(leadfield, 2));
    end
    if size(S, 2) ~= numel(timeVector)
        error('options.source_activity has %d time points, expected %d.', size(S, 2), numel(timeVector));
    end
    if isfield(options, 'active_indices')
        activeIndices = options.active_indices;
    else
        activeIndices = {};
    end
    sourceMetadata = struct();
    sourceMetadata.n_sources = size(S, 1);
    sourceMetadata.n_time_points = size(S, 2);
    sourceMetadata.active_indices = activeIndices;
    sourceMetadata.source_activity_from_options = true;
else
    [S, activeIndices, sourceMetadata] = seal_generate_source_activity( ...
        cortex, ROIs, timeVector, options.correlated_setting, sourceOptions);
end

[S, sourceNoise, sourceNoiseMetadata] = add_source_noise(S, timeVector, ROIs, options);

Yclean = double(leadfield) * double(S);
if options.center_sensor_time
    Yclean = Yclean - mean(Yclean, 2);
end

nChannels = size(Yclean, 1);
nTime = size(Yclean, 2);
samplingRate = infer_sampling_rate(ROIs, timeVector);

noiseOptions = struct();
if isfield(options, 'random_seed') && ~isempty(options.random_seed)
    noiseOptions.random_seed = options.random_seed + 1;
end
if isfield(options, 'real_noise')
    noiseOptions.real_noise = options.real_noise;
end

N = seal_generate_sensor_noise(nChannels, nTime, samplingRate, options.sensor_noise_type, noiseOptions);
if options.average_reference
    Yclean = Yclean - mean(Yclean, 1);
    N = N - mean(N, 1);
end
if ~isempty(options.sensor_snr_db)
    if isfinite(options.sensor_snr_db)
        signalPower = snr_reference_power(Yclean, options.sensor_snr_mode, options.sensor_snr_clip_quantile);
        noisePower = mean(N(:).^2);
        targetNoisePower = signalPower / max(10^(options.sensor_snr_db / 10), eps);
        N = N * sqrt(targetNoisePower / max(noisePower, eps));
    else
        N = zeros(size(N));
    end
end

Y = Yclean + N;

metadata = sourceMetadata;
metadata.active_indices = activeIndices;
metadata.leadfield_shape = size(leadfield);
metadata.sensor_shape = size(Y);
metadata.source_shape = size(S);
metadata.source_snr_db = options.source_snr_db;
metadata.source_noise_type = options.source_noise_type;
metadata.source_noise_power = mean(sourceNoise(:).^2);
metadata.realized_source_snr_db = sourceNoiseMetadata.realized_source_snr_db;
metadata.sensor_noise_type = options.sensor_noise_type;
metadata.sensor_snr_db = options.sensor_snr_db;
metadata.sensor_snr_mode = options.sensor_snr_mode;
metadata.clean_sensor_power = mean(Yclean(:).^2);
metadata.noise_sensor_power = mean(N(:).^2);
metadata.realized_sensor_snr_db = 10 * log10(max(metadata.clean_sensor_power, eps) / max(metadata.noise_sensor_power, eps));
metadata.realized_sensor_snr_reference_db = 10 * log10( ...
    max(snr_reference_power(Yclean, options.sensor_snr_mode, options.sensor_snr_clip_quantile), eps) / ...
    max(metadata.noise_sensor_power, eps));
metadata.center_sensor_time = options.center_sensor_time;
metadata.average_reference = options.average_reference;
end

function [Sout, sourceNoise, metadata] = add_source_noise(S, timeVector, ROIs, options)
sourceNoise = zeros(size(S));
metadata = struct('realized_source_snr_db', inf);
if isempty(options.source_snr_db) || ~isfinite(options.source_snr_db)
    Sout = S;
    return;
end

if isfield(options, 'source_noise_activity') && ~isempty(options.source_noise_activity)
    sourceNoise = double(options.source_noise_activity);
    if ~isequal(size(sourceNoise), size(S))
        error('options.source_noise_activity must match source_activity size.');
    end
else
    samplingRate = infer_sampling_rate(ROIs, timeVector);
    params = struct('samplingRate', samplingRate, 'waveformtype', options.source_noise_type, 'amplitude', 1);
    sourceNoise = zeros(size(S));
    for iSource = 1:size(S, 1)
        params.random_seed = [];
        sourceNoise(iSource, :) = seal_generate_waveform(timeVector, samplingRate, options.source_noise_type, params);
    end
end

signalPower = mean(S(:).^2);
noisePower = mean(sourceNoise(:).^2);
sourceNoise = sourceNoise * sqrt((signalPower / max(10^(options.source_snr_db / 10), eps)) / max(noisePower, eps));
Sout = S + sourceNoise;
metadata.realized_source_snr_db = 10 * log10(max(signalPower, eps) / max(mean(sourceNoise(:).^2), eps));
end

function samplingRate = infer_sampling_rate(ROIs, timeVector)
if ~isempty(ROIs) && isfield(ROIs(1).waveform_params, 'samplingRate')
    samplingRate = ROIs(1).waveform_params.samplingRate;
else
    dt = median(diff(timeVector));
    samplingRate = 1 / dt;
end
end

function powerValue = snr_reference_power(cleanSignal, mode, clipQuantile)
switch lower(mode)
    case 'global_rms'
        powerValue = mean(cleanSignal(:).^2);
    case 'robust_global_rms'
        limitValue = local_quantile(abs(cleanSignal(:)), min(max(clipQuantile, 0.5), 0.999));
        clipped = min(max(cleanSignal, -limitValue), limitValue);
        powerValue = mean(clipped(:).^2);
    case 'active_rms'
        globalFieldPower = sqrt(mean(cleanSignal.^2, 1));
        threshold = local_quantile(globalFieldPower(:), min(max(clipQuantile, 0.5), 0.999));
        active = globalFieldPower >= threshold;
        if any(active)
            activeSignal = cleanSignal(:, active);
            powerValue = mean(activeSignal(:).^2);
        else
            powerValue = mean(cleanSignal(:).^2);
        end
    otherwise
        error('Unsupported sensor_snr_mode: %s', mode);
end
end

function value = local_quantile(x, q)
x = sort(x(:));
if isempty(x)
    value = 0;
    return;
end
idx = 1 + (numel(x) - 1) * q;
lo = floor(idx);
hi = ceil(idx);
if lo == hi
    value = x(lo);
else
    value = x(lo) + (idx - lo) * (x(hi) - x(lo));
end
end
