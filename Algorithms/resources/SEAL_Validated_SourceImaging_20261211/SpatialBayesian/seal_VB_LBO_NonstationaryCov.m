function [Source_Estimate, Parameters] = seal_VB_LBO_NonstationaryCov(Data, L, Phi, eigenvalues, sourceSpaceInfo, varargin)
%SEAL_VB_LBO_NONSTATIONARYCOV Collapsed VB / variational-Laplace ESI model
% with an LBO-derived physiological correlation prior and a smooth,
% nonstationary cortical variance field.
%
% Model
% -----
%   Y = L * X + E
%   E(:,t) ~ N(0, sigma2 * Cn0)
%
%   X(:,t) | beta,tau ~ N(0, Cs(beta,tau))
%   Cs(beta,tau) = tau * D(beta) * R0 * D(beta)
%   D(beta) = diag(exp(0.5 * B * beta))
%
%   beta ~ N(0, Qbeta^{-1})
%   tau    ~ InvGamma(a_tau, b_tau)
%   sigma2 ~ InvGamma(a_n, b_n)
%
% R0 is a unit-diagonal cortical correlation matrix induced by the fixed
% LBO spectral prior used by the GBF model.  R0 is represented by a low-rank
% factor M0 such that R0 = M0*M0'; the full nSource x nSource covariance is
% never formed.
%
% The latent source X is analytically integrated out during hyperparameter
% learning:
%   Y(:,t) ~ N(0, SigmaY)
%   SigmaY = L*Cs*L' + sigma2*Cn0.
%
% beta, log(tau), and log(sigma2) are updated by damped Fisher scoring on the
% collapsed sensor-space negative log posterior.  The Fisher matrix also
% provides a principled measure of visibility / recoverability of the
% variance-field modes.
%
% This is a collapsed empirical-Bayes / variational-Laplace implementation,
% rather than a conjugate mean-field VB algorithm.  After convergence,
% q(beta,log(tau),log(sigma2)) is approximated by a Gaussian around the mode
% using the Fisher-plus-prior curvature.
%
% Usage
% -----
%   [Source, Param] = seal_VB_LBO_NonstationaryCov( ...
%       Data, L, Phi, eigenvalues, sourceSpaceInfo, ...
%       'VarianceRank', 50, ...
%       'PriorType', 'log', ...
%       'MaxIterations', 100);
%
% Required inputs
% ---------------
%   Data            : [nChan x nTime] sensor data.
%   L               : [nChan x nSource] lead-field matrix.
%   Phi             : [nSource x nLBO] LBO eigenvectors / GBF basis.
%   eigenvalues     : [nLBO x 1] eigenvalues associated with Phi.
%   sourceSpaceInfo : structure; retained for SEAL-compatible interface.
%                     If it contains VertexAreas or VertArea, these can be
%                     used as variance-basis centering weights.
%
% Main options
% ------------
%   'VarianceBasis'            : [] or [nSource x P]. If empty, low-order
%                                non-constant columns of Phi are used.
%   'VarianceBasisEigenvalues' : [] or [P x 1]. Used only for beta prior.
%   'VarianceRank'             : number of variance-envelope modes. Default 50.
%   'VarianceWeights'          : [] or [nSource x 1] positive centering weights.
%   'NormalizeVarianceBasis'   : true/false. Default true; unit RMS columns.
%
%   'PriorType'                : GBF base-correlation spectral precision:
%                                'log' | 'reference_log' | 'identity' |
%                                'power' | 'exponential'. Default 'log'.
%   'Beta'                     : scalar or [nLBO x 1] GBF beta. Default 1.
%   'PowerExponent'            : for 'power'. Default 1.
%   'ExpScale'                 : for 'exponential'. Default 1.
%   'LambdaEps'                : eigenvalue stabilization. Default 1e-6.
%
%   'BetaPriorKappa'           : scalar precision multiplier. Default [] => P.
%   'BetaPriorEta'             : spectral growth exponent for beta prior.
%                                Default 1.
%   'BetaPriorRefEigenvalue'   : reference eigenvalue; default median positive.
%   'BetaPriorPrecision'       : [] | scalar | vector(P) | matrix(P,P).
%                                If supplied, overrides Kappa/Eta construction.
%
%   'NoiseCovariance'          : [] | scalar | [nChan x nChan]. Treated as
%                                covariance SHAPE Cn0. Default I.
%   'NormalizeNoiseCovariance' : normalize mean diagonal of Cn0 to 1. Default true.
%
%   'InitialTau'               : initial global source power. Default data-driven.
%   'InitialNoiseScale'        : initial sigma2. Default 10%% sensor variance.
%   'InitialBeta'              : [] | [P x 1]. Default zeros.
%   'UpdateTau'                : true/false. Default true.
%   'UpdateNoiseScale'         : true/false. Default true.
%
%   'TauPriorShape'            : InvGamma shape a_tau. Default 1e-3.
%   'TauPriorScale'            : InvGamma scale b_tau. Default [] => a_tau*tau0.
%   'NoisePriorShape'          : InvGamma shape a_n. Default 1e-3.
%   'NoisePriorScale'          : InvGamma scale b_n. Default [] => a_n*sigma20.
%
%   'LogVarianceMin'           : lower clamp for B*beta. Default -8.
%   'LogVarianceMax'           : upper clamp for B*beta. Default  8.
%   'MaxIterations'            : default 100.
%   'Tolerance'                : relative objective tolerance. Default 1e-6.
%   'GradientTolerance'        : default 1e-5.
%   'FisherDamping'            : relative diagonal damping. Default 1e-6.
%   'MaxLineSearch'            : default 20.
%   'MinStep'                  : default 1e-6.
%   'Ridge'                    : numerical ridge. Default 1e-8.
%   'Verbose'                  : true/false. Default true.
%
% Outputs
% -------
%   Source_Estimate : [nSource x nTime] posterior mean E[X|Y,theta_hat].
%   Parameters      : fitted hyperparameters, posterior uncertainty,
%                     recoverability/Fisher quantities, diagnostics, etc.
%
% Notes
% -----
% 1) The constant spatial mode is removed from the variance-envelope basis
%    to avoid the scale ambiguity between beta and tau.
% 2) R0 controls physiological spatial correlation; exp(B*beta) controls
%    nonstationary marginal variance.  Their roles are deliberately separated.
% 3) The full R0 or Cs is never explicitly formed.

%% ------------------------- Input parsing --------------------------------
p = inputParser;
p.CaseSensitive = false;
p.KeepUnmatched = true;

addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'Phi', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'eigenvalues', @(x) isnumeric(x) && isvector(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'VarianceBasis', [], @(x) isempty(x) || (isnumeric(x) && ismatrix(x)));
addParameter(p, 'VarianceBasisEigenvalues', [], @(x) isempty(x) || (isnumeric(x) && isvector(x)));
addParameter(p, 'VarianceRank', 50, @(x) isscalar(x) && x >= 1);
addParameter(p, 'VarianceWeights', [], @(x) isempty(x) || (isnumeric(x) && isvector(x)));
addParameter(p, 'NormalizeVarianceBasis', true, @(x) islogical(x) || ismember(x,[0,1]));

addParameter(p, 'Beta', 1, @(x) isnumeric(x) && (isscalar(x) || isvector(x)));
addParameter(p, 'PriorType', 'log', @(x) ischar(x) || isstring(x));
addParameter(p, 'PowerExponent', 1, @(x) isscalar(x) && x >= 0);
addParameter(p, 'ExpScale', 1, @(x) isscalar(x) && x > 0);
addParameter(p, 'LambdaEps', 1e-6, @(x) isscalar(x) && x > 0);

addParameter(p, 'BetaPriorKappa', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'BetaPriorEta', 1, @(x) isscalar(x) && x >= 0);
addParameter(p, 'BetaPriorRefEigenvalue', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'BetaPriorPrecision', [], @(x) isempty(x) || isnumeric(x));

addParameter(p, 'NoiseCovariance', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'NormalizeNoiseCovariance', true, @(x) islogical(x) || ismember(x,[0,1]));

addParameter(p, 'InitialTau', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'InitialNoiseScale', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'InitialBeta', [], @(x) isempty(x) || (isnumeric(x) && isvector(x)));
addParameter(p, 'UpdateTau', true, @(x) islogical(x) || ismember(x,[0,1]));
addParameter(p, 'UpdateNoiseScale', true, @(x) islogical(x) || ismember(x,[0,1]));

addParameter(p, 'TauPriorShape', 1e-3, @(x) isscalar(x) && x >= 0);
addParameter(p, 'TauPriorScale', [], @(x) isempty(x) || (isscalar(x) && x >= 0));
addParameter(p, 'NoisePriorShape', 1e-3, @(x) isscalar(x) && x >= 0);
addParameter(p, 'NoisePriorScale', [], @(x) isempty(x) || (isscalar(x) && x >= 0));

addParameter(p, 'LogVarianceMin', -8, @(x) isscalar(x) && isfinite(x));
addParameter(p, 'LogVarianceMax',  8, @(x) isscalar(x) && isfinite(x));
addParameter(p, 'MaxIterations', 100, @(x) isscalar(x) && x >= 1);
addParameter(p, 'Tolerance', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'GradientTolerance', 1e-5, @(x) isscalar(x) && x > 0);
addParameter(p, 'FisherDamping', 1e-6, @(x) isscalar(x) && x >= 0);
addParameter(p, 'MaxLineSearch', 20, @(x) isscalar(x) && x >= 1);
addParameter(p, 'MinStep', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'Ridge', 1e-8, @(x) isscalar(x) && x > 0);
addParameter(p, 'Verbose', true, @(x) islogical(x) || ismember(x,[0,1]));

parse(p, Data, L, Phi, eigenvalues, sourceSpaceInfo, varargin{:});
opt = p.Results;

if opt.LogVarianceMin >= opt.LogVarianceMax
    error('LogVarianceMin must be smaller than LogVarianceMax.');
end

%% ------------------------- Dimensions / checks --------------------------
Y = double(Data);
G = double(L);
Phi = double(Phi);
mu = double(eigenvalues(:));

[nChan, nTime] = size(Y);
[nChanL, nSource] = size(G);
[nSourcePhi, nLBO] = size(Phi);

if nChanL ~= nChan
    error('size(L,1) must match size(Data,1).');
end
if nSourcePhi ~= nSource
    error('size(Phi,1) must match size(L,2).');
end
if numel(mu) ~= nLBO
    error('numel(eigenvalues) must match size(Phi,2).');
end
if any(~isfinite(Y(:))) || any(~isfinite(G(:))) || any(~isfinite(Phi(:)))
    error('Data, L, and Phi must contain finite values.');
end

%% ------------------- Fixed physiological correlation R0 -----------------
% The GBF-style precision defines the spectral SHAPE.  We convert it to
% variance, form a factor of C0, then normalize vertex-wise marginal variance
% to obtain a unit-diagonal correlation factor M0 such that R0=M0*M0'.
base_prec = make_gbf_prior_precision(mu, opt.Beta, opt.PriorType, ...
    opt.LambdaEps, opt.PowerExponent, opt.ExpScale, opt.Ridge);
base_var = 1 ./ max(base_prec(:), opt.Ridge);

C0_factor = Phi .* sqrt(base_var(:))';              % nSource x nLBO
diag_C0 = sum(C0_factor.^2, 2);
diag_C0 = max(real(diag_C0), opt.Ridge);
std_C0 = sqrt(diag_C0);
M0 = C0_factor ./ std_C0;                           % R0 = M0*M0', diag(R0)=1

% Numerical check of unit diagonal, without constructing R0.
diag_R0 = sum(M0.^2, 2);

%% ---------------------- Variance-envelope basis B -----------------------
[B, beta_mu, beta_basis_info] = build_variance_basis( ...
    Phi, mu, sourceSpaceInfo, nSource, opt);
Pbeta = size(B, 2);
if Pbeta < 1
    error('Variance-envelope basis is empty after removing the constant component.');
end

Qbeta = build_beta_prior_precision(beta_mu, Pbeta, opt);
Qbeta = symmetrize_spd(Qbeta, opt.Ridge);

%% --------------------------- Noise shape Cn0 ----------------------------
Cn0 = make_noise_covariance(opt.NoiseCovariance, nChan, opt.Ridge);
Cn0 = symmetrize_spd(Cn0, opt.Ridge);
if logical(opt.NormalizeNoiseCovariance)
    noise_scale0 = trace(Cn0) / max(nChan,1);
    noise_scale0 = max(real(noise_scale0), opt.Ridge);
    Cn0 = Cn0 / noise_scale0;
else
    noise_scale0 = 1;
end

%% --------------------------- Initialization -----------------------------
Sy = (Y * Y') / max(nTime,1);
Sy = (Sy + Sy') / 2;
mean_sensor_var = max(real(trace(Sy) / max(nChan,1)), opt.Ridge);

if isempty(opt.InitialNoiseScale)
    sigma2_0 = max(0.10 * mean_sensor_var, opt.Ridge);
else
    sigma2_0 = double(opt.InitialNoiseScale);
end

% beta=0 => D=I and sensor source covariance = tau*(G*M0)*(G*M0)'.
A0 = G * M0;
S0_sensor = A0 * A0';
source_gain = max(real(trace(S0_sensor)), opt.Ridge);

if isempty(opt.InitialTau)
    residual_trace = real(trace(Sy) - sigma2_0 * trace(Cn0));
    if residual_trace <= 0
        tau_0 = max(mean_sensor_var / max(source_gain/nChan, opt.Ridge), opt.Ridge);
    else
        tau_0 = max(residual_trace / source_gain, opt.Ridge);
    end
else
    tau_0 = double(opt.InitialTau);
end

if isempty(opt.InitialBeta)
    beta0 = zeros(Pbeta,1);
else
    beta0 = double(opt.InitialBeta(:));
    if numel(beta0) ~= Pbeta
        error('InitialBeta must have length size(VarianceBasis,2) = %d.', Pbeta);
    end
end

rho0 = log(max(tau_0, opt.Ridge));
eta0 = log(max(sigma2_0, opt.Ridge));
theta = [beta0; rho0; eta0];

% Weak scale priors centered in gradient at initialization when scale omitted.
a_tau = double(opt.TauPriorShape);
if isempty(opt.TauPriorScale)
    b_tau = a_tau * tau_0;
else
    b_tau = double(opt.TauPriorScale);
end

a_n = double(opt.NoisePriorShape);
if isempty(opt.NoisePriorScale)
    b_n = a_n * sigma2_0;
else
    b_n = double(opt.NoisePriorScale);
end

active_param = true(Pbeta+2,1);
active_param(Pbeta+1) = logical(opt.UpdateTau);
active_param(Pbeta+2) = logical(opt.UpdateNoiseScale);

%% ---------------------- Collapsed Fisher-scoring loop -------------------
ObjectiveHistory = nan(opt.MaxIterations,1);
GradientNormHistory = nan(opt.MaxIterations,1);
StepNormHistory = nan(opt.MaxIterations,1);
LineSearchStepHistory = nan(opt.MaxIterations,1);
TauHistory = nan(opt.MaxIterations,1);
NoiseScaleHistory = nan(opt.MaxIterations,1);
LogVarianceRangeHistory = nan(opt.MaxIterations,2);
FisherConditionHistory = nan(opt.MaxIterations,1);

if opt.Verbose
    fprintf(['Running SEAL collapsed LBO nonstationary-covariance model: ', ...
        'nChan=%d, nSource=%d, nLBO=%d, nVarModes=%d, nTime=%d\n'], ...
        nChan, nSource, nLBO, Pbeta, nTime);
end

for iter = 1:opt.MaxIterations
    [obj, grad, Fisher, state] = evaluate_collapsed_model( ...
        theta, Y, Sy, G, M0, B, Cn0, Qbeta, ...
        a_tau, b_tau, a_n, b_n, opt, true);

    ObjectiveHistory(iter) = obj;
    GradientNormHistory(iter) = norm(grad(active_param));
    TauHistory(iter) = state.tau;
    NoiseScaleHistory(iter) = state.sigma2;
    LogVarianceRangeHistory(iter,:) = [min(state.logv), max(state.logv)];

    % Fisher + prior curvature. beta Gaussian prior curvature is Qbeta.
    Hprior = zeros(Pbeta+2);
    Hprior(1:Pbeta,1:Pbeta) = Qbeta;
    Hprior(Pbeta+1,Pbeta+1) = b_tau * exp(-theta(Pbeta+1));
    Hprior(Pbeta+2,Pbeta+2) = b_n * exp(-theta(Pbeta+2));

    H = Fisher + Hprior;
    H = (H + H')/2;

    ia = find(active_param);
    Haa = H(ia,ia);
    gaa = grad(ia);

    damp_scale = max(real(trace(Haa))/max(numel(ia),1), 1);
    Haa = Haa + opt.FisherDamping * damp_scale * eye(numel(ia));
    Haa = symmetrize_spd(Haa, opt.Ridge);

    FisherConditionHistory(iter) = safe_condition_number(Haa);

    % Fisher-scoring / natural-Newton direction.
    delta_active = Haa \ gaa;
    delta = zeros(Pbeta+2,1);
    delta(ia) = delta_active;

    % Backtracking line search on the exact collapsed objective.
    step = 1.0;
    accepted = false;
    theta_old = theta;
    obj_old = obj;
    descent = dot(grad, delta);

    for ls = 1:opt.MaxLineSearch
        theta_try = theta_old - step * delta;
        [obj_try, ~, ~, ~] = evaluate_collapsed_model( ...
            theta_try, Y, Sy, G, M0, B, Cn0, Qbeta, ...
            a_tau, b_tau, a_n, b_n, opt, false);

        % Armijo-like decrease; if numerical curvature is imperfect, at least
        % require strict objective decrease.
        armijo_rhs = obj_old - 1e-4 * step * max(descent,0);
        if isfinite(obj_try) && (obj_try < obj_old || obj_try <= armijo_rhs)
            theta = theta_try;
            accepted = true;
            break;
        end
        step = step * 0.5;
        if step < opt.MinStep
            break;
        end
    end

    if ~accepted
        theta = theta_old;
        step = 0;
    end

    StepNormHistory(iter) = norm(step * delta(active_param));
    LineSearchStepHistory(iter) = step;

    if opt.Verbose && (iter == 1 || mod(iter,5) == 0 || ~accepted)
        fprintf(['  Iter %3d: J=%.6e, |g|=%.3e, tau=%.3e, sigma2=%.3e, ', ...
            'logv=[%.2f %.2f], step=%.3g\n'], ...
            iter, obj, GradientNormHistory(iter), state.tau, state.sigma2, ...
            min(state.logv), max(state.logv), step);
    end

    if ~accepted
        if opt.Verbose
            fprintf('  Line search could not find a decreasing step; stopping.\n');
        end
        break;
    end

    if iter > 1
        rel_obj = abs(ObjectiveHistory(iter)-ObjectiveHistory(iter-1)) / ...
            max(abs(ObjectiveHistory(iter)), 1);
        if rel_obj < opt.Tolerance || GradientNormHistory(iter) < opt.GradientTolerance
            if opt.Verbose
                fprintf('Converged at iter %d (relative objective %.3e, gradient %.3e).\n', ...
                    iter, rel_obj, GradientNormHistory(iter));
            end
            break;
        end
    elseif GradientNormHistory(iter) < opt.GradientTolerance
        if opt.Verbose
            fprintf('Converged at iter %d (gradient %.3e).\n', iter, GradientNormHistory(iter));
        end
        break;
    end
end

nIter = iter;
ObjectiveHistory = ObjectiveHistory(1:nIter);
GradientNormHistory = GradientNormHistory(1:nIter);
StepNormHistory = StepNormHistory(1:nIter);
LineSearchStepHistory = LineSearchStepHistory(1:nIter);
TauHistory = TauHistory(1:nIter);
NoiseScaleHistory = NoiseScaleHistory(1:nIter);
LogVarianceRangeHistory = LogVarianceRangeHistory(1:nIter,:);
FisherConditionHistory = FisherConditionHistory(1:nIter);

%% ------------------------- Final posterior ------------------------------
[obj_final, grad_final, Fisher_final, st] = evaluate_collapsed_model( ...
    theta, Y, Sy, G, M0, B, Cn0, Qbeta, ...
    a_tau, b_tau, a_n, b_n, opt, true);

% Posterior source mean, using Cs*G'*SigmaY^{-1} without forming Cs.
% Cs = tau * M*M', A = G*M.
solvedPosterior = solve_spd(st.SigmaY, [Y, st.A], opt.Ridge);
PY = solvedPosterior(:, 1:nTime);
Source_Estimate = st.tau * st.M * (st.A' * PY);

% Conditional source posterior diagonal:
% diag(Cs - Cs G' SigmaY^{-1} G Cs)
PA = solvedPosterior(:, nTime+1:end);
diag_Cs = st.tau * sum(st.M.^2, 2);
if nLBO > nChan && isreal(st.M) && isreal(st.A) && isreal(PA)
    % A real quadratic diagonal is unchanged by symmetrizing A'*PA.
    diag_reduction = st.tau^2 * sum((st.M * st.A') .* (st.M * PA'), 2);
else
    Ht = st.A' * PA;
    Ht = (Ht + Ht')/2;
    diag_reduction = st.tau^2 * sum((st.M * Ht) .* st.M, 2);
end
SourcePosteriorVarianceDiag = max(real(diag_Cs - diag_reduction), 0);

% Expected posterior source power over the analyzed time window.
SourcePosteriorPower = mean(Source_Estimate.^2, 2) + SourcePosteriorVarianceDiag;

% Variational-Laplace covariance of hyperparameters.
Hprior_final = zeros(Pbeta+2);
Hprior_final(1:Pbeta,1:Pbeta) = Qbeta;
Hprior_final(Pbeta+1,Pbeta+1) = b_tau * exp(-theta(Pbeta+1));
Hprior_final(Pbeta+2,Pbeta+2) = b_n * exp(-theta(Pbeta+2));
Hfinal = Fisher_final + Hprior_final;
Hfinal = symmetrize_spd(Hfinal, opt.Ridge);
HyperparameterCovariance = inv_spd(Hfinal, opt.Ridge);
BetaCovariance = HyperparameterCovariance(1:Pbeta,1:Pbeta);

% Measurement-only Fisher information for beta modes (visibility).
Fbeta = Fisher_final(1:Pbeta,1:Pbeta);
Fbeta = (Fbeta + Fbeta')/2;
VisibilityPerMode = max(real(diag(Fbeta)), 0);

% Generalized recoverability spectrum: Fbeta*u = zeta*Qbeta*u.
[RecoverabilityModes, RecoverabilityEigenvalues] = generalized_recoverability(Fbeta, Qbeta, opt.Ridge);

%% ------------------------------ Output ----------------------------------
Parameters = struct();
Parameters.Method = 'SEAL-VB-LBO-NonstationaryCov-Collapsed';
Parameters.Inference = 'Collapsed empirical Bayes / variational Laplace with Fisher scoring';
Parameters.ModelEquation = 'Y=L*X+E; X_t~N(0,tau*D(beta)*R0*D(beta)); logdiag(D^2)=B*beta';
Parameters.SourcePosteriorMean = Source_Estimate;
Parameters.SourcePosteriorVarianceDiag = SourcePosteriorVarianceDiag;
Parameters.SourcePosteriorPower = SourcePosteriorPower;

Parameters.Beta = theta(1:Pbeta);
Parameters.LogTau = theta(Pbeta+1);
Parameters.Tau = exp(theta(Pbeta+1));
Parameters.LogNoiseScale = theta(Pbeta+2);
Parameters.NoiseScale = exp(theta(Pbeta+2));
Parameters.NoiseCovarianceShape = Cn0;
Parameters.NoiseCovariance = Parameters.NoiseScale * Cn0;

Parameters.LogVarianceField = st.logv;
Parameters.VarianceField = exp(st.logv);
Parameters.VarianceBasis = B;
Parameters.VarianceBasisEigenvalues = beta_mu;
Parameters.VarianceBasisInfo = beta_basis_info;
Parameters.BetaPriorPrecision = Qbeta;
Parameters.BetaPosteriorCovariance = BetaCovariance;

Parameters.BaseLBOPriorPrecision = base_prec;
Parameters.BaseLBOPriorVariance = base_var;
Parameters.BaseCorrelationFactor = M0;
Parameters.BaseCorrelationDiagonal = diag_R0;

Parameters.SensorCovariance = st.SigmaY;
Parameters.SampleSensorCovariance = Sy;
Parameters.FisherInformation = Fisher_final;
Parameters.BetaFisherInformation = Fbeta;
Parameters.VisibilityPerVarianceMode = VisibilityPerMode;
Parameters.RecoverabilityModes = RecoverabilityModes;
Parameters.RecoverabilityEigenvalues = RecoverabilityEigenvalues;
Parameters.HyperparameterCovariance = HyperparameterCovariance;
Parameters.FinalGradient = grad_final;
Parameters.FinalObjective = obj_final;

Parameters.ObjectiveHistory = ObjectiveHistory;
Parameters.GradientNormHistory = GradientNormHistory;
Parameters.StepNormHistory = StepNormHistory;
Parameters.LineSearchStepHistory = LineSearchStepHistory;
Parameters.TauHistory = TauHistory;
Parameters.NoiseScaleHistory = NoiseScaleHistory;
Parameters.LogVarianceRangeHistory = LogVarianceRangeHistory;
Parameters.FisherConditionHistory = FisherConditionHistory;
Parameters.NumIterationsPerformed = nIter;
Parameters.OptionsPassed = opt;
Parameters.NoiseShapeNormalizationFactor = noise_scale0;
Parameters.TauPriorShape = a_tau;
Parameters.TauPriorScale = b_tau;
Parameters.NoisePriorShape = a_n;
Parameters.NoisePriorScale = b_n;

% Sensor-space data-fit diagnostic from posterior mean.
Residual = Y - G * Source_Estimate;
Parameters.DataFit = Residual;
Parameters.NRMSE_sensor = norm(Residual,'fro') / max(norm(Y,'fro'), eps);

if opt.Verbose
    fprintf(['SEAL nonstationary-covariance finished: iter=%d, J=%.6e, ', ...
        'tau=%.3e, sigma2=%.3e, sensor NRMSE=%.4g\n'], ...
        nIter, obj_final, Parameters.Tau, Parameters.NoiseScale, Parameters.NRMSE_sensor);
end
end

%% ========================================================================
function [obj, grad, Fisher, st] = evaluate_collapsed_model(theta, Y, Sy, G, M0, B, Cn0, Qbeta, ...
    a_tau, b_tau, a_n, b_n, opt, need_derivatives)
%EVALUATE_COLLAPSED_MODEL Collapsed sensor-space objective, gradient, Fisher.

Pbeta = size(B,2);
beta = theta(1:Pbeta);
rho = theta(Pbeta+1);
eta = theta(Pbeta+2);

tau = exp(rho);
sigma2 = exp(eta);

logv_raw = B * beta;
logv = min(max(logv_raw, opt.LogVarianceMin), opt.LogVarianceMax);
% Exact derivative of the clamped transform away from the kink.
clamp_active = double(logv_raw > opt.LogVarianceMin & logv_raw < opt.LogVarianceMax);

row_scale = exp(0.5 * logv);
M = M0 .* row_scale;                    % D(beta)*M0
A = G * M;                              % sensor-space physiological factor
Ssource = tau * (A * A');
Snoise = sigma2 * Cn0;
SigmaY = symmetrize_spd(Ssource + Snoise, opt.Ridge);

[Rchol, ok] = chol_spd(SigmaY, opt.Ridge);
if ~ok
    obj = inf;
    grad = nan(Pbeta+2,1);
    Fisher = nan(Pbeta+2);
    st = struct();
    return;
end

logdetSigma = 2 * sum(log(diag(Rchol)));
P_Sy = Rchol' \ (Rchol \ Sy);
data_term = trace(P_Sy);
T = size(Y,2);

% Priors in transformed coordinates rho=log(tau), eta=log(sigma2).
prior_beta = 0.5 * beta' * Qbeta * beta;
prior_tau = a_tau * rho + b_tau * exp(-rho);
prior_noise = a_n * eta + b_n * exp(-eta);

obj = 0.5 * T * (logdetSigma + real(data_term)) + ...
    prior_beta + prior_tau + prior_noise;

st = struct();
st.tau = tau;
st.sigma2 = sigma2;
st.logv = logv;
st.logv_raw = logv_raw;
st.M = M;
st.A = A;
st.Ssource = Ssource;
st.Snoise = Snoise;
st.SigmaY = SigmaY;

if ~need_derivatives
    grad = [];
    Fisher = [];
    return;
end

% P = SigmaY^{-1}; Ay = P - P*Sy*P.
Pmat = Rchol' \ (Rchol \ eye(size(SigmaY)));
Pmat = (Pmat + Pmat')/2;
Ay = Pmat - Pmat * Sy * Pmat;
Ay = (Ay + Ay')/2;

nParam = Pbeta + 2;
grad = zeros(nParam,1);
deriv_mats = cell(nParam,1);

% beta derivatives. dM/dbeta_j = 0.5*diag(B_j .* clamp_active)*M.
for j = 1:Pbeta
    bj = B(:,j) .* clamp_active;
    dM = 0.5 * (M .* bj);
    dA = G * dM;
    Sj = tau * (dA * A' + A * dA');
    Sj = (Sj + Sj')/2;
    deriv_mats{j} = Sj;
    grad(j) = 0.5 * T * real(trace(Ay * Sj));
end
grad(1:Pbeta) = grad(1:Pbeta) + Qbeta * beta;

% rho=log(tau): derivative is source sensor covariance itself.
deriv_mats{Pbeta+1} = Ssource;
grad(Pbeta+1) = 0.5 * T * real(trace(Ay * Ssource)) + ...
    a_tau - b_tau * exp(-rho);

% eta=log(sigma2): derivative is noise sensor covariance itself.
deriv_mats{Pbeta+2} = Snoise;
grad(Pbeta+2) = 0.5 * T * real(trace(Ay * Snoise)) + ...
    a_n - b_n * exp(-eta);

% Fisher information: F_ab = T/2 tr(P Sa P Sb).
% Whiten each derivative Z_a = R^{-1} Sa R^{-T}; then F=T/2*vec(Z)'vec(Z).
Mchan = size(SigmaY,1);
Zflat = zeros(Mchan*Mchan, nParam);
for a = 1:nParam
    Za = Rchol \ deriv_mats{a} / Rchol';
    Za = (Za + Za')/2;
    Zflat(:,a) = Za(:);
end
Fisher = 0.5 * T * (Zflat' * Zflat);
Fisher = (Fisher + Fisher')/2;
end

%% ========================================================================
function [B, beta_mu, info] = build_variance_basis(Phi, mu, sourceSpaceInfo, nSource, opt)
%BUILD_VARIANCE_BASIS Low-dimensional, non-constant spatial basis for log variance.

weights = opt.VarianceWeights;
if isempty(weights)
    if isfield(sourceSpaceInfo, 'VertexAreas') && numel(sourceSpaceInfo.VertexAreas) == nSource
        weights = sourceSpaceInfo.VertexAreas(:);
    elseif isfield(sourceSpaceInfo, 'VertArea') && numel(sourceSpaceInfo.VertArea) == nSource
        weights = sourceSpaceInfo.VertArea(:);
    elseif isfield(sourceSpaceInfo, 'VertexArea') && numel(sourceSpaceInfo.VertexArea) == nSource
        weights = sourceSpaceInfo.VertexArea(:);
    else
        weights = ones(nSource,1);
    end
else
    weights = double(weights(:));
    if numel(weights) ~= nSource
        error('VarianceWeights must have nSource elements.');
    end
end
weights = max(real(weights), 0);
if sum(weights) <= 0
    weights = ones(nSource,1);
end
weights = weights / sum(weights);

if isempty(opt.VarianceBasis)
    mu0 = real(mu(:));
    mu_min = min(mu0);
    tol_const = max(1e-10, 1e-8 * max(abs(mu0)));
    candidates = find(mu0 > mu_min + tol_const);
    if isempty(candidates)
        candidates = 2:size(Phi,2);
    end
    P = min(round(opt.VarianceRank), numel(candidates));
    idx = candidates(1:P);
    B = Phi(:,idx);
    beta_mu = mu0(idx);
    source_name = 'low-order non-constant LBO modes';
    selected_idx = idx(:);
else
    B = double(opt.VarianceBasis);
    if size(B,1) ~= nSource
        error('VarianceBasis must have nSource rows.');
    end
    P = size(B,2);
    if isempty(opt.VarianceBasisEigenvalues)
        beta_mu = nan(P,1);
    else
        beta_mu = double(opt.VarianceBasisEigenvalues(:));
        if numel(beta_mu) ~= P
            error('VarianceBasisEigenvalues must match size(VarianceBasis,2).');
        end
    end
    source_name = 'user-provided';
    selected_idx = [];
end

% Remove weighted constant component to eliminate beta/tau scale ambiguity.
weighted_mean = weights' * B;
B = B - ones(nSource,1) * weighted_mean;

% Drop numerically degenerate columns.
col_rms = sqrt(weights' * (B.^2));
valid = col_rms > 1e-12;
B = B(:,valid);
beta_mu = beta_mu(valid);
if ~isempty(selected_idx)
    selected_idx = selected_idx(valid);
end
col_rms = col_rms(valid);

if logical(opt.NormalizeVarianceBasis)
    B = B ./ max(col_rms, 1e-12);
    col_rms_after = sqrt(weights' * (B.^2));
else
    col_rms_after = col_rms;
end

info = struct();
info.Source = source_name;
info.SelectedLBOIndices = selected_idx;
info.CenteringWeights = weights;
info.OriginalWeightedRMS = col_rms(:);
info.FinalWeightedRMS = col_rms_after(:);
info.NumModes = size(B,2);
end

%% ========================================================================
function Qbeta = build_beta_prior_precision(beta_mu, Pbeta, opt)
%BUILD_BETA_PRIOR_PRECISION Prior precision for log-variance coefficients.

if ~isempty(opt.BetaPriorPrecision)
    q = double(opt.BetaPriorPrecision);
    if isscalar(q)
        Qbeta = q * eye(Pbeta);
    elseif isvector(q)
        q = q(:);
        if numel(q) ~= Pbeta
            error('BetaPriorPrecision vector must have length P.');
        end
        Qbeta = diag(q);
    else
        if ~isequal(size(q), [Pbeta Pbeta])
            error('BetaPriorPrecision matrix must be P x P.');
        end
        Qbeta = q;
    end
    return;
end

if isempty(opt.BetaPriorKappa)
    kappa = max(Pbeta,1);  % with unit-RMS B columns, keeps prior log-variance scale moderate
else
    kappa = double(opt.BetaPriorKappa);
end

if isempty(beta_mu) || any(~isfinite(beta_mu))
    qshape = ones(Pbeta,1);
else
    mu0 = max(real(beta_mu(:)),0);
    positive = mu0(mu0 > 0);
    if isempty(opt.BetaPriorRefEigenvalue)
        if isempty(positive)
            mu_ref = 1;
        else
            mu_ref = median(positive);
        end
    else
        mu_ref = double(opt.BetaPriorRefEigenvalue);
    end
    mu_ref = max(mu_ref, eps);
    qshape = (1 + mu0 / mu_ref) .^ opt.BetaPriorEta;
    qshape = qshape / max(median(qshape), eps);
end

Qbeta = diag(kappa * qshape);
end

%% ========================================================================
function D = make_gbf_prior_precision(mu, beta, prior_type, lambda_eps, power_exp, exp_scale, ridge)
%MAKE_GBF_PRIOR_PRECISION Match the spectral precision convention used by
% seal_GBF_SourceImaging.

mu = real(mu(:));
K = numel(mu);
if isscalar(beta)
    beta_vec = repmat(double(beta), K, 1);
else
    beta_vec = double(beta(:));
    if numel(beta_vec) ~= K
        error('Beta must be scalar or length nLBO.');
    end
end
beta_vec = max(beta_vec, ridge);

mu0 = mu - min(mu);
mu0 = max(mu0, 0);
mu_norm = (mu0 + lambda_eps) ./ (max(mu0) + 2*lambda_eps);
mu_norm = min(max(mu_norm, lambda_eps), 1-lambda_eps);

switch lower(string(prior_type))
    case "log"
        base = -1 ./ log(mu_norm);
    case "reference_log"
        if any(mu <= 0 | mu >= 1)
            error('reference_log requires eigenvalues strictly between 0 and 1.');
        end
        base = -1 ./ log(mu);
    case "identity"
        base = ones(K,1);
    case "power"
        base = (mu0 + lambda_eps) .^ power_exp;
        nz = base(base>0);
        if isempty(nz), nz = 1; end
        base = base ./ max(median(nz), ridge);
    case "exponential"
        mu_scale = mu0 ./ max(max(mu0), lambda_eps);
        base = exp(exp_scale * mu_scale);
    otherwise
        error('Unknown PriorType: %s', prior_type);
end
D = beta_vec .* max(real(base), ridge);
D = max(D, ridge);
end

%% ========================================================================
function Cn = make_noise_covariance(noise_cov, nChan, ridge)
if isempty(noise_cov)
    Cn = eye(nChan);
elseif isscalar(noise_cov)
    Cn = max(real(noise_cov), ridge) * eye(nChan);
else
    Cn = double(noise_cov);
    if ~isequal(size(Cn), [nChan nChan])
        error('NoiseCovariance must be scalar or nChan x nChan.');
    end
end
end

%% ========================================================================
function A = symmetrize_spd(A, ridge)
A = (A + A')/2;
scale = max(real(trace(A))/max(size(A,1),1), 1);
A = A + ridge * scale * eye(size(A));
end

%% ========================================================================
function X = solve_spd(A, B, ridge)
A = (A + A')/2;
scale = max(real(trace(A))/max(size(A,1),1),1);
[R, err] = chol(A, 'lower');
if err ~= 0
    A = A + ridge * scale * eye(size(A));
    [R, err] = chol(A, 'lower');
end
if err ~= 0
    A = A + 1e-6 * scale * eye(size(A));
    R = chol(A, 'lower');
end
X = R' \ (R \ B);
end

%% ========================================================================
function Ainv = inv_spd(A, ridge)
Ainv = solve_spd(A, eye(size(A)), ridge);
Ainv = (Ainv + Ainv')/2;
end

%% ========================================================================
function [R, ok] = chol_spd(A, ridge)
A = (A + A')/2;
scale = max(real(trace(A))/max(size(A,1),1), 1);
[R, err] = chol(A, 'lower');
if err ~= 0
    [R, err] = chol(A + ridge * scale * eye(size(A)), 'lower');
end
if err ~= 0
    [R, err] = chol(A + 1e-6 * scale * eye(size(A)), 'lower');
end
ok = (err == 0);
end

%% ========================================================================
function c = safe_condition_number(A)
try
    c = cond(A);
    if ~isfinite(c), c = inf; end
catch
    c = inf;
end
end

%% ========================================================================
function [U, zeta] = generalized_recoverability(F, Q, ridge)
%GENERALIZED_RECOVERABILITY Solve F*u=zeta*Q*u robustly.
F = (F + F')/2;
Q = symmetrize_spd(Q, ridge);
try
    [U, D] = eig(F, Q);
    zeta = real(diag(D));
    [zeta, ord] = sort(zeta, 'descend');
    U = real(U(:,ord));
catch
    % Fallback through whitening.
    [R, err] = chol(Q, 'lower');
    if err ~= 0
        U = eye(size(F));
        zeta = nan(size(F,1),1);
        return;
    end
    Fw = R \ F / R';
    Fw = (Fw + Fw')/2;
    [V,D] = eig(Fw);
    zeta = real(diag(D));
    [zeta, ord] = sort(zeta,'descend');
    V = real(V(:,ord));
    U = R' \ V;
end
end
