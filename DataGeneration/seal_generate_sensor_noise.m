function noise = seal_generate_sensor_noise(nChannels, nTime, samplingRate, noiseType, options)
%SEAL_GENERATE_SENSOR_NOISE Generate lightweight sensor-level EEG/MEG noise.
%   noise = seal_generate_sensor_noise(nChannels, nTime, samplingRate, noiseType, options)
%
%   Supported noiseType:
%       'white'   - spatially mixed broadband noise
%       'pink'    - spatially mixed 1/f-like noise
%       'resting' - 1/f-like noise plus moderate alpha activity
%       'mixed'   - pink + white + resting mixture
%       'real'    - use options.real_noise
%       'none'    - return zeros

if nargin < 5 || isempty(options)
    options = struct();
end
if isfield(options, 'random_seed') && ~isempty(options.random_seed)
    old_rng = rng;
    rng(options.random_seed);
    restore_rng = true;
else
    restore_rng = false;
end

switch lower(noiseType)
    case {'none', 'off', 'zero', 'zeros'}
        noise = zeros(nChannels, nTime);
    case 'white'
        noise = make_spatial_noise(nChannels, nTime, @() randn(1, nTime));
    case 'pink'
        noise = make_spatial_noise(nChannels, nTime, @() pink_noise(nTime));
    case {'resting', 'resting_alpha', 'eegsourcesim_resting'}
        noise = make_spatial_noise(nChannels, nTime, @() resting_noise(nTime, samplingRate));
    case 'mixed'
        noise = 0.45 * seal_generate_sensor_noise(nChannels, nTime, samplingRate, 'pink', struct()) + ...
                0.35 * seal_generate_sensor_noise(nChannels, nTime, samplingRate, 'white', struct()) + ...
                0.20 * seal_generate_sensor_noise(nChannels, nTime, samplingRate, 'resting', struct());
    case 'real'
        if ~isfield(options, 'real_noise') || isempty(options.real_noise)
            error('options.real_noise is required when noiseType is ''real''.');
        end
        noise = prepare_real_noise(options.real_noise, nChannels, nTime);
    otherwise
        error('Unsupported sensor noise type: %s', noiseType);
end

noise = noise - mean(noise, 2);

if restore_rng
    rng(old_rng);
end
end

function noise = make_spatial_noise(nChannels, nTime, generator)
nCommon = min(4, nChannels);
common = zeros(nCommon, nTime);
for i = 1:nCommon
    common(i, :) = generator();
end
mixing = randn(nChannels, nCommon);
shared = mixing * common;
independent = zeros(nChannels, nTime);
for i = 1:nChannels
    independent(i, :) = generator();
end
noise = 0.45 * shared + 0.55 * independent;
end

function x = resting_noise(nTime, samplingRate)
pink = normalize_row(pink_noise(nTime));
alpha = band_limited_noise(nTime, samplingRate, 8, 13);
envelope = smooth_random_envelope(nTime, samplingRate, 0.65, 1.25, 0.8);
x = 0.80 * pink + 0.20 * alpha .* envelope;
x = normalize_row(x);
end

function x = band_limited_noise(nTime, samplingRate, lowHz, highHz)
nyquist = samplingRate / 2;
lowHz = max(lowHz, eps);
highHz = min(highHz, nyquist - eps);
if lowHz >= highHz
    x = pink_noise(nTime);
    return;
end
[b, a] = butter(4, [lowHz highHz] / nyquist, 'bandpass');
burn = round(samplingRate);
raw = pink_noise(nTime + burn);
x = filter(b, a, raw);
x = x(burn + 1:burn + nTime);
x = normalize_row(x);
end

function x = pink_noise(nTime)
nFft = 2^nextpow2(max(nTime, 2));
freq = linspace(0, 1, nFft / 2 + 1);
amp = zeros(size(freq));
amp(freq > 0) = 1 ./ sqrt(freq(freq > 0));
phase = exp(1i * 2 * pi * rand(size(freq)));
halfSpectrum = amp .* phase;
fullSpectrum = zeros(1, nFft);
fullSpectrum(1:nFft / 2 + 1) = halfSpectrum;
fullSpectrum(nFft / 2 + 2:end) = conj(fliplr(halfSpectrum(2:end - 1)));
x = real(ifft(fullSpectrum, nFft));
x = normalize_row(x(1:nTime));
end

function envelope = smooth_random_envelope(nTime, samplingRate, minGain, maxGain, controlIntervalS)
nControls = max(4, ceil((nTime / samplingRate) / max(controlIntervalS, eps)) + 2);
controlX = linspace(1, nTime, nControls);
controlY = minGain + (maxGain - minGain) * rand(1, nControls);
envelope = interp1(controlX, controlY, 1:nTime, 'pchip');
envelope = min(max(envelope, minGain), maxGain);
end

function noise = prepare_real_noise(realNoise, nChannels, nTime)
noise = double(realNoise);
if isvector(noise)
    noise = repmat(noise(:)', nChannels, 1);
end
if size(noise, 1) ~= nChannels
    error('real_noise has %d channels, expected %d.', size(noise, 1), nChannels);
end
if size(noise, 2) < nTime
    repeats = ceil(nTime / size(noise, 2));
    noise = repmat(noise, 1, repeats);
end
if size(noise, 2) > nTime
    startIdx = randi(size(noise, 2) - nTime + 1);
    noise = noise(:, startIdx:startIdx + nTime - 1);
else
    noise = noise(:, 1:nTime);
end
end

function x = normalize_row(x)
x = x - mean(x);
scale = std(x);
if scale < eps
    scale = 1;
end
x = x / scale;
end
