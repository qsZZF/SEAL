function [source, param] = seal_LBO_StructuredARD(data, leadfield, basis, eigenvalues, varargin)
%SEAL_LBO_STRUCTUREDARD Group-ARD with spectral and local smoothness priors.
%   Models J = Phi*Z. Nearby LBO frequencies share one ARD variance, while
%   the reference GBF precision and LBO Dirichlet energy regularize Z.

p = inputParser;
p.CaseSensitive = false;
addRequired(p, 'data', @(x) isnumeric(x) && ismatrix(x) && ~isempty(x));
addRequired(p, 'leadfield', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'basis', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'eigenvalues', @(x) isnumeric(x) && isvector(x));
addParameter(p, 'NoiseCovariance', [], @(x) isempty(x) || ismatrix(x));
addParameter(p, 'NumGroups', 30, @(x) isscalar(x) && x >= 1);
addParameter(p, 'LaplacianWeight', 0.1, @(x) isscalar(x) && x >= 0);
addParameter(p, 'ConstantModeIndices', [], @(x) isnumeric(x) && isvector(x));
addParameter(p, 'MaxIterations', 100, @(x) isscalar(x) && x >= 1);
addParameter(p, 'Tolerance', 1e-4, @(x) isscalar(x) && x > 0);
addParameter(p, 'Damping', 0.5, @(x) isscalar(x) && x > 0 && x <= 1);
addParameter(p, 'Ridge', 1e-12, @(x) isscalar(x) && x > 0);
parse(p, data, leadfield, basis, eigenvalues, varargin{:});
opt = p.Results;

data = double(data);
leadfield = double(leadfield);
basis = double(basis);
mu = double(eigenvalues(:));
[nChannels, nTime] = size(data);
nModes = size(basis, 2);
if size(leadfield, 1) ~= nChannels || size(leadfield, 2) ~= size(basis, 1) || ...
        numel(mu) ~= nModes
    error('seal_LBO_StructuredARD:DimensionMismatch', ...
        'Data, leadfield, basis, and eigenvalue dimensions are inconsistent.');
end
if any(mu <= 0 | mu >= 1)
    error('seal_LBO_StructuredARD:InvalidEigenvalues', ...
        'Reference eigenvalues must be strictly between zero and one.');
end

noiseCovariance = opt.NoiseCovariance;
if isempty(noiseCovariance), noiseCovariance = eye(nChannels); end
if ~isequal(size(noiseCovariance), [nChannels nChannels])
    error('seal_LBO_StructuredARD:NoiseCovarianceSize', ...
        'NoiseCovariance must match the channel count.');
end
noiseCovariance = (double(noiseCovariance) + double(noiseCovariance)') / 2;
noiseCovariance = noiseCovariance + opt.Ridge * eye(nChannels);

laplacianSpectrum = mu;
constantModes = unique(opt.ConstantModeIndices(:));
if any(constantModes < 1 | constantModes > nModes | constantModes ~= fix(constantModes))
    error('seal_LBO_StructuredARD:InvalidConstantModes', ...
        'ConstantModeIndices must contain valid integer mode indices.');
end
laplacianSpectrum(constantModes) = 0;
positiveSpectrum = laplacianSpectrum(laplacianSpectrum > 0);
laplacianSpectrum = laplacianSpectrum / median(positiveSpectrum);
referencePrecision = -1 ./ log(mu);
priorPrecision = max(referencePrecision + ...
    opt.LaplacianWeight * laplacianSpectrum, opt.Ridge);

groupIndex = frequency_groups(mu, min(round(opt.NumGroups), nModes));
nGroups = max(groupIndex);
effectiveLeadfield = leadfield * basis;
dictionary = effectiveLeadfield ./ sqrt(priorPrecision)';
dataCovariance = data * data' / nTime;
signalPower = max(trace(dataCovariance - noiseCovariance), ...
    opt.Ridge * trace(dataCovariance));
gamma = repmat(max(signalPower / max(trace(dictionary * dictionary'), ...
    opt.Ridge), opt.Ridge), nGroups, 1);
cost = nan(opt.MaxIterations, 1);

for iteration = 1:opt.MaxIterations
    modeVariance = gamma(groupIndex);
    sensorCovariance = noiseCovariance + ...
        (dictionary .* modeVariance') * dictionary';
    [solvedPosterior, logDet] = solve_spd(sensorCovariance, ...
        [data, dictionary], opt.Ridge);
    solvedData = solvedPosterior(:, 1:nTime);
    solvedDictionary = solvedPosterior(:, nTime+1:end);
    coefficientsScaled = modeVariance .* (dictionary' * solvedData);
    sensitivity = sum(dictionary .* solvedDictionary, 1)';
    posteriorVariance = max(modeVariance - modeVariance.^2 .* sensitivity, 0);

    gammaNew = zeros(nGroups, 1);
    coefficientEnergy = mean(coefficientsScaled.^2, 2) + posteriorVariance;
    for iGroup = 1:nGroups
        gammaNew(iGroup) = mean(coefficientEnergy(groupIndex == iGroup));
    end
    gammaNew = max(gammaNew, opt.Ridge);
    gammaNew = opt.Damping * gammaNew + (1 - opt.Damping) * gamma;
    cost(iteration) = nTime * logDet + sum(data .* solvedData, 'all');
    relativeChange = norm(gammaNew - gamma) / max(norm(gamma), opt.Ridge);
    gamma = gammaNew;
    if relativeChange < opt.Tolerance, break; end
end
cost = cost(1:iteration);

modeVariance = gamma(groupIndex);
sensorCovariance = noiseCovariance + (dictionary .* modeVariance') * dictionary';
solvedData = solve_spd(sensorCovariance, data, opt.Ridge);
coefficientsScaled = modeVariance .* (dictionary' * solvedData);
coefficients = coefficientsScaled ./ sqrt(priorPrecision);
source = basis * coefficients;

param = struct('Model', 'LBO_StructuredARD', 'Gamma', gamma, ...
    'GroupIndex', groupIndex, 'ModeVariance', modeVariance ./ priorPrecision, ...
    'ReferencePrecision', referencePrecision, ...
    'LaplacianSpectrum', laplacianSpectrum, 'PriorPrecision', priorPrecision, ...
    'Coefficients', coefficients, 'EffectiveLeadfield', effectiveLeadfield, ...
    'NoiseCovariance', noiseCovariance, 'CostFunction', cost, ...
    'Iterations', iteration, 'Options', opt);
end

function groupIndex = frequency_groups(eigenvalues, nGroups)
[~, order] = sort(eigenvalues, 'ascend');
sortedGroups = min(floor((0:numel(eigenvalues) - 1)' * nGroups / ...
    numel(eigenvalues)) + 1, nGroups);
groupIndex = zeros(size(sortedGroups));
groupIndex(order) = sortedGroups;
end

function [solution, logDet] = solve_spd(matrix, rightHandSide, ridge)
matrix = (matrix + matrix') / 2;
[factor, flag] = chol(matrix, 'lower');
if flag ~= 0
    matrix = matrix + max(ridge, eps(norm(matrix, 'fro'))) * eye(size(matrix));
    factor = chol(matrix, 'lower');
end
solution = factor' \ (factor \ rightHandSide);
if nargout > 1, logDet = 2 * sum(log(diag(factor))); end
end
