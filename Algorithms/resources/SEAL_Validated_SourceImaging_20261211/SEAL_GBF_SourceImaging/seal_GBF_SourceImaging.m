function [Source, Param] = seal_GBF_SourceImaging(Data, K, A, eigenvalues, varargin)
%SEAL_GBF_SOURCEIMAGING Geometry-basis-function (GBF) source imaging.
%
%   [Source, Param] = seal_GBF_SourceImaging(Data, K, A, eigenvalues, ...)
%
%   This function implements the closed-form MAP estimator used by the
%   GBF framework for EEG/MEG source imaging:
%
%       y = K * x + e,    x = A * theta
%       y = L * theta + e, L = K * A
%       theta_hat = (L' * Cn^{-1} * L + Sigma_theta^{-1})^{-1} * L' * Cn^{-1} * y
%       x_hat     = A * theta_hat
%
%   Inputs
%   ------
%   Data        : [nChan x nTime] sensor data.
%   K           : [nChan x nSource] lead-field matrix.
%   A           : [nSource x nBasis] GBF basis matrix. For cortical source
%                 imaging this is usually the Laplace-Beltrami eigenmode matrix.
%   eigenvalues : [nBasis x 1] Laplace-Beltrami eigenvalues associated with A.
%
%   Name-value options
%   ------------------
%   'Beta'              : scalar or [nBasis x 1] beta values. Default: 1.
%   'NoiseCovariance'   : [] | scalar | [nChan x nChan]. Default: [].
%                         [] means identity noise covariance.
%   'PriorType'         : 'log' | 'reference_log' | 'identity' | 'power' |
%                         'exponential'. Default: 'log'.
%   'PowerExponent'     : exponent for power prior. Default: 1.
%   'ExpScale'          : scale for exponential prior. Default: 1.
%   'LambdaEps'         : small positive value used to avoid log(0). Default: 1e-6.
%   'Ridge'             : relative numerical ridge for singular systems. Default: 1e-8.
%   'UseWoodbury'       : use sensor-space equivalent if nBasis > nChan. Default: true.
%   'NormalizeColumns'  : normalize columns of A before inversion. Default: false.
%   'Verbose'           : print diagnostics. Default: true.
%
%   Outputs
%   -------
%   Source : [nSource x nTime] reconstructed source time series.
%   Param  : structure containing theta_hat, effective leadfield and prior terms.
%
%   Notes
%   -----
%   The default logarithmic spectral precision is implemented as
%       Sigma_theta^{-1}(i) = beta(i) * max( -1/log(lambda_i_normalized), eps )
%   after shifting and normalizing eigenvalues into (0,1). This follows the
%   paper's intent of moderately penalizing higher-frequency modes while
%   avoiding singularities. If your eigenvalues were already preprocessed to
%   the exact paper convention, pass them directly and set 'LambdaEps' as needed.
%
%   SEAL style: self-contained MATLAB function with inputParser, explicit
%   diagnostics, and no dependence on external toolboxes beyond base MATLAB.

p = inputParser;
p.CaseSensitive = false;
addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'K', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'A', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'eigenvalues', @(x) isnumeric(x) && isvector(x));
addParameter(p, 'Beta', 1, @(x) isnumeric(x) && (isscalar(x) || isvector(x)));
addParameter(p, 'NoiseCovariance', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'PriorType', 'log', @(x) ischar(x) || isstring(x));
addParameter(p, 'PowerExponent', 1, @(x) isscalar(x) && x >= 0);
addParameter(p, 'ExpScale', 1, @(x) isscalar(x) && x > 0);
addParameter(p, 'LambdaEps', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'Ridge', 1e-8, @(x) isscalar(x) && x > 0);
addParameter(p, 'UseWoodbury', true, @(x) islogical(x) || ismember(x,[0,1]));
addParameter(p, 'NormalizeColumns', false, @(x) islogical(x) || ismember(x,[0,1]));
addParameter(p, 'Verbose', true, @(x) islogical(x) || ismember(x,[0,1]));
parse(p, Data, K, A, eigenvalues, varargin{:});
opt = p.Results;

Y = double(Data);
K = double(K);
A = double(A);
mu = double(eigenvalues(:));

[nChan, nTime] = size(Y);
[nChanK, nSource] = size(K);
[nSourceA, nBasis] = size(A);
if nChanK ~= nChan
    error('size(K,1) must match size(Data,1).');
end
if nSourceA ~= nSource
    error('size(A,1) must match size(K,2).');
end
if numel(mu) ~= nBasis
    error('numel(eigenvalues) must match size(A,2).');
end

% Optional column normalization of the basis.
col_scale = ones(nBasis,1);
if opt.NormalizeColumns
    col_scale = sqrt(sum(A.^2,1))';
    col_scale(col_scale < opt.Ridge) = 1;
    A = A ./ col_scale';
end

% Noise precision.
Cn = make_noise_covariance(opt.NoiseCovariance, nChan);
Cn = symmetrize_spd(Cn, opt.Ridge);
Cni = inv_spd(Cn);

% Effective basis-space forward model.
L = K * A;

% Spectral prior precision.
prior_prec = make_gbf_prior_precision(mu, opt.Beta, opt.PriorType, ...
    opt.LambdaEps, opt.PowerExponent, opt.ExpScale, opt.Ridge);
prior_prec = prior_prec(:);

% MAP coefficient estimate.
% Direct coefficient-space solve:
%   theta = (L' Cn^{-1} L + D)^(-1) L' Cn^{-1} Y
% Sensor-space Woodbury solve:
%   theta = D^{-1} L' (L D^{-1} L' + Cn)^(-1) Y
% The second is faster when nBasis >> nChan.
Dprior = spdiags(prior_prec, 0, nBasis, nBasis);

if opt.UseWoodbury && nBasis > nChan
    invD = 1 ./ max(prior_prec, opt.Ridge);
    S = (L .* invD') * L' + Cn;
    S = symmetrize_spd(S, opt.Ridge);
    sensorPrecision = inv_spd(S);
    thetaOperator = invD .* (L' * sensorPrecision);
    theta_hat = thetaOperator * Y;
    Solver = 'sensor_woodbury';
else
    Q = L' * (Cni * L) + Dprior;
    Q = symmetrize_spd(Q, opt.Ridge);
    thetaOperator = Q \ (L' * Cni);
    theta_hat = thetaOperator * Y;
    Solver = 'basis_direct';
end

% Undo basis normalization if used. Source is always in original source space.
Source = A * theta_hat;
inverseOperator = A * thetaOperator;
if opt.NormalizeColumns
    % theta_hat corresponds to normalized A. Param.theta_original gives coefficients
    % relative to the original unnormalized basis, A_original * theta_original.
    theta_original = theta_hat ./ col_scale;
else
    theta_original = theta_hat;
end

Param = struct();
Param.Method = 'SEAL-GBF-MAP';
Param.SourcePosteriorMean = Source;
Param.InverseOperator = inverseOperator;
Param.Theta = theta_hat;
Param.ThetaOriginalBasis = theta_original;
Param.Basis = A;
Param.EffectiveLeadfield = L;
Param.Eigenvalues = mu;
Param.PriorPrecision = prior_prec;
Param.NoiseCovariance = Cn;
Param.Solver = Solver;
Param.Options = opt;
Param.DataFit = Y - K * Source;
Param.NRMSE_sensor = norm(Param.DataFit, 'fro') / max(norm(Y, 'fro'), eps);

if opt.Verbose
    fprintf('SEAL-GBF: nChan=%d, nSource=%d, nBasis=%d, nTime=%d, solver=%s, sensor residual=%.4g\n', ...
        nChan, nSource, nBasis, nTime, Solver, Param.NRMSE_sensor);
end
end

%% ------------------------------------------------------------------------
function D = make_gbf_prior_precision(mu, beta, prior_type, lambda_eps, power_exp, exp_scale, ridge)
mu = real(mu(:));
K = numel(mu);
if isscalar(beta)
    beta_vec = repmat(double(beta), K, 1);
else
    beta_vec = double(beta(:));
    if numel(beta_vec) ~= K
        error('Beta must be scalar or length nBasis.');
    end
end
beta_vec = max(beta_vec, ridge);

% Shift eigenvalues to non-negative and normalize to (0,1). This makes
% -1/log(lambda_norm) positive and increasing with spatial frequency.
mu0 = mu - min(mu);
mu0 = max(mu0, 0);
mu_norm = (mu0 + lambda_eps) ./ (max(mu0) + 2*lambda_eps);
mu_norm = min(max(mu_norm, lambda_eps), 1 - lambda_eps);

switch lower(string(prior_type))
    case "log"
        base = -1 ./ log(mu_norm);
    case "reference_log"
        if any(mu <= 0 | mu >= 1)
            error('seal_GBF_SourceImaging:InvalidReferenceEigenvalues', ...
                'reference_log requires eigenvalues strictly between 0 and 1.');
        end
        base = -1 ./ log(mu);
    case "identity"
        base = ones(K,1);
    case "power"
        base = (mu0 + lambda_eps) .^ power_exp;
        base = base ./ max(median(base(base>0)), ridge);
    case "exponential"
        mu_scale = mu0 ./ max(max(mu0), lambda_eps);
        base = exp(exp_scale * mu_scale);
    otherwise
        error('Unknown PriorType: %s', prior_type);
end
D = beta_vec .* max(real(base), ridge);
D = max(D, ridge);
end

function Cn = make_noise_covariance(noise_cov, nChan)
if isempty(noise_cov)
    Cn = eye(nChan);
elseif isscalar(noise_cov)
    Cn = real(double(noise_cov)) * eye(nChan);
else
    Cn = double(noise_cov);
    if ~isequal(size(Cn), [nChan nChan])
        error('NoiseCovariance must be scalar or nChan x nChan.');
    end
end
end

function A = symmetrize_spd(A, ridge)
A = (A + A')/2;
scale = trace(A)/size(A,1);
if ~isfinite(scale) || scale <= 0 || any(~isfinite(A(:)))
    error('seal_GBF_SourceImaging:InvalidCovariance', ...
        'Covariance must be finite with positive mean variance.');
end
[~, status] = chol(A);
if status ~= 0 || rcond(full(A)) < ridge
    % Keep the loading in the matrix's units, and apply it only once.
    A = A + ridge * scale * eye(size(A));
    [~, status] = chol(A);
    if status ~= 0
        A = A + 1e-6 * scale * eye(size(A));
    end
end
end

function Ainv = inv_spd(A)
R = chol(A, 'lower');
Ainv = R' \ (R \ eye(size(A)));
end
