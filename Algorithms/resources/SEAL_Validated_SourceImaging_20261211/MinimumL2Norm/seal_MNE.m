function [Source_MNE, Param_MNE] = seal_MNE(Data, L, varargin)
%SEAL_MNE Minimum-norm estimation with a source covariance prior.
%   [Source, Param] = seal_MNE(Data, L, Name, Value, ...)
%   Data is channels-by-time; L is channels-by-source components. Components
%   at each location are consecutive when NumOrientations > 1.
%
%   Options:
%     RegularizationParameter: nonnegative lambda, or 'auto'; default 0.1.
%       Numeric lambda scales as lambda^2 * trace(Lw*R*Lw') / nChannels.
%     SourceCovariance: 'depth_weighted' (default), 'none', or a symmetric
%       positive-semidefinite covariance, full-sized or location-sized.
%     DepthWeightExp: depth exponent, default 1. Weights use the original L,
%       with a 100:1 sensitivity cap. R contains the squared depth weights.
%     NoiseCovariance: channels-by-channels covariance, default identity.
%     NumOrientations: components per source location, default 1.
%
%   Param retains SourceCovariance, NoiseCovariance, WhiteningMatrix,
%   RegularizationParameter (effective lambda), OptionsPassed, and both
%   InverseOperator and WhitenedInverseOperator. Empty data returns an
%   operator only (numeric regularization required).
%
%   With whitening W, solve M = R*Lw'/(Lw*R*Lw' + lambdaSquared*I).
%   Only R*Lw' is required: a source-domain Cholesky factor is unnecessary.
%   The factorization and automatic regularization stay in sensor space.

p = inputParser;
p.CaseSensitive = false;
addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addParameter(p, 'RegularizationParameter', 0.1);
addParameter(p, 'DepthWeightExp', 1, @isnumeric);
addParameter(p, 'SourceCovariance', 'depth_weighted');
addParameter(p, 'NoiseCovariance', eye(size(L, 1)), @(x) isnumeric(x) && ismatrix(x));
addParameter(p, 'NumOrientations', 1, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == fix(x));
parse(p, Data, L, varargin{:});
options = p.Results;
[nChannels, nSources] = size(L);
nOrientations = options.NumOrientations;
if ~isempty(Data) && size(Data, 1) ~= nChannels
    error('seal_MNE:DimensionMismatch', 'Data and L must have the same number of channels.');
end
if mod(nSources, nOrientations) ~= 0
    error('seal_MNE:NumOrientationsMismatch', 'Total sources must be divisible by NumOrientations.');
end
nLocations = nSources / nOrientations;

%% Whiten sensors; retain the established SVD basis and spectral floor.
noiseCovariance = options.NoiseCovariance;
if ~isequal(size(noiseCovariance), [nChannels nChannels])
    error('seal_MNE:NoiseCovDimMismatch', 'NoiseCovariance must match the channel count.');
end
whitener = eye(nChannels);
if ~isequal(noiseCovariance, whitener)
    [noiseVectors, noiseSpectrum] = svd((noiseCovariance + noiseCovariance') / 2);
    noiseEigenvalues = diag(noiseSpectrum);
    noiseEigenvalues = max(noiseEigenvalues, eps * max(noiseEigenvalues));
    whitener = noiseVectors' ./ sqrt(noiseEigenvalues);
end
leadfieldW = whitener * L;
dataW = zeros(nChannels, 0);
if ~isempty(Data), dataW = whitener * Data; end

%% Source covariance: sparse diagonal priors, or the supplied matrix.
prior = options.SourceCovariance;
if isnumeric(prior) && ismatrix(prior)
    if isequal(size(prior), [nSources nSources])
        sourceCovariance = prior;
    elseif nOrientations > 1 && isequal(size(prior), [nLocations nLocations])
        sourceCovariance = kron(prior, speye(nOrientations));
    else
        error('seal_MNE:SourceCovDimMismatch', 'SourceCovariance has incorrect dimensions.');
    end
elseif ischar(prior) || isstring(prior)
    switch lower(prior)
        case 'none'
            sourceCovariance = speye(nSources);
        case 'depth_weighted'
            locationPower = sum(reshape(sum(L.^2, 1), nOrientations, []), 1);
            sensitivity = sqrt(locationPower).^options.DepthWeightExp;
            sensitivity = max(sensitivity, max(sensitivity) / 100);
            depthWeights = repelem(max(sensitivity) ./ sensitivity, nOrientations);
            sourceCovariance = spdiags(depthWeights(:).^2, 0, nSources, nSources);
        otherwise
            error('seal_MNE:InvalidSourceCovString', 'Unknown string for SourceCovariance.');
    end
else
    error('seal_MNE:InvalidSourceCovType', 'SourceCovariance must be a matrix or a valid string.');
end

%% Sensor-domain solve and the original public outputs.
covarianceLeadfield = sourceCovariance * leadfieldW';
[inverseW, lambdaSquared] = seal_mne_sensor_solve( ...
    dataW, leadfieldW, covarianceLeadfield, options.RegularizationParameter);
Source_MNE = [];
if ~isempty(Data), Source_MNE = inverseW * dataW; end
Param_MNE = struct('OptionsPassed', options, 'NoiseCovariance', noiseCovariance, ...
    'WhiteningMatrix', whitener, 'SourceCovariance', sourceCovariance, ...
    'RegularizationParameter', sqrt(lambdaSquared), ...
    'WhitenedInverseOperator', inverseW, 'InverseOperator', inverseW * whitener);
end
