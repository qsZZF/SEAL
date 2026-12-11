function [Source_Estimate, Parameters] = seal_VB_LBO_VisibilityCov(Data, L, Phi, eigenvalues, sourceSpaceInfo, varargin)
%SEAL_VB_LBO_VISIBILITYCOV Variational-Bayes LBO covariance source imaging.
%
% Model
% -----
%   Y = L * X + E
%   X = M_g * A_g + sum_r M_r * Z_r
%
%   A_g(:,t) | tau_g  ~ N(0, tau_g I)
%   Z_r(:,t) | gamma_r ~ N(0, gamma_r I)
%   E(:,t) | sigma2    ~ N(0, sigma2 * Cn0)
%
% The global factor M_g is constructed from the LBO spectral prior used by
% the GBF model. Local factors M_r are localized, low-rank versions of an
% LBO covariance with a shorter correlation length (controlled by LocalEta).
%
% Hyperpriors
% -----------
%   tau_g  ~ InvGamma(a_g0, b_g0)
%   gamma_r ~ InvGamma(a_r0(I_r), b_r0(I_r))
%   sigma2 ~ InvGamma(a_n0, b_n0)
%
% Visibility I_r does NOT change the mean of the local source prior.
% Instead it changes only its concentration: poorly visible components have
% a tighter hyperprior, while well-visible components are allowed to adapt
% more strongly to the data.
%
% Mean-field VB factorization
% ---------------------------
%   q(A_g, {Z_r}) q(tau_g) prod_r q(gamma_r) q(sigma2)
%
% q(A_g,{Z_r}) is kept JOINT Gaussian. The implementation uses sensor-space
% Woodbury identities, so the full latent covariance is never formed.
%
% IMPORTANT
% ---------
% This first implementation assumes one fixed source orientation, i.e.
% size(Phi,1) == size(L,2). Multi-orientation support can be added by
% expanding the LBO factors consistently with the source ordering.
%
% Inputs
% ------
% Data            : [nChan x nTime]
% L               : [nChan x nSource] lead field
% Phi             : [nSource x nBasis] LBO eigenbasis
% eigenvalues     : [nBasis x 1] LBO eigenvalues
% sourceSpaceInfo : struct; VertConn is used when LocalMasks are not given
%
% Key options
% -----------
% 'PriorType'              : 'log'|'reference_log'|'identity'|'power'|'exponential'
% 'Beta'                   : scalar or nBasis-vector multiplying GBF precision
% 'LocalEta'               : 0<eta<=1; local precision = global_precision.^eta
%                            eta<1 permits relatively more middle/high spatial frequency
% 'LocalMasks'             : [nSource x nLocal] nonnegative region masks
% 'LocalCenters'           : centers used to build k-hop masks when LocalMasks=[]
% 'LocalRadiusHops'        : k-hop radius for automatically built masks
% 'LocalMaskSigmaHops'     : Gaussian taper scale in hops
% 'LocalRank'              : low rank retained for each local covariance component
% 'UseVisibilityPrior'     : true/false
% 'VisibilityCMin/CMax'    : concentration range for visibility-gated IG prior
% 'LocalGammaMean'         : prior mean of every local gamma; [] -> data-scaled
% 'GlobalTauMean'          : prior mean of tau_g; [] -> data-scaled
% 'NoiseScaleMean'         : prior mean of sigma2; [] -> data-scaled
% 'NoiseCovariance'        : [] | scalar | [nChan x nChan]; treated as Cn0 shape
%
% Outputs
% -------
% Source_Estimate  : posterior mean [nSource x nTime]
% Parameters       : posterior hyperparameters, visibility, factors and history

%% ------------------------- Input parsing ---------------------------------
p = inputParser;
p.CaseSensitive = false;
addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'Phi', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'eigenvalues', @(x) isnumeric(x) && isvector(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'MaxIterations', 100, @(x) isscalar(x) && x > 0);
addParameter(p, 'Tolerance', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'Ridge', 1e-8, @(x) isscalar(x) && x > 0);
addParameter(p, 'Verbose', true, @(x) islogical(x) || ismember(x,[0,1]));

% LBO spectral prior, aligned with seal_GBF_SourceImaging.
addParameter(p, 'PriorType', 'log', @(x) ischar(x) || isstring(x));
addParameter(p, 'Beta', 1, @(x) isnumeric(x) && (isscalar(x) || isvector(x)));
addParameter(p, 'PowerExponent', 1, @(x) isscalar(x) && x >= 0);
addParameter(p, 'ExpScale', 1, @(x) isscalar(x) && x > 0);
addParameter(p, 'LambdaEps', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'NormalizeGlobalTrace', true, @(x) islogical(x) || ismember(x,[0,1]));

% Local covariance construction.
addParameter(p, 'LocalEta', 0.5, @(x) isscalar(x) && x > 0 && x <= 1);
addParameter(p, 'LocalMasks', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'LocalCenters', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'LocalRadiusHops', 2, @(x) isscalar(x) && x >= 0);
addParameter(p, 'LocalMaskSigmaHops', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'LocalRank', 3, @(x) isscalar(x) && x >= 1);
addParameter(p, 'LocalEnergyKeep', 0.995, @(x) isscalar(x) && x > 0 && x <= 1);
addParameter(p, 'MinLocalFactorNorm', 1e-10, @(x) isscalar(x) && x > 0);

% Visibility-gated hyperprior.
addParameter(p, 'UseVisibilityPrior', true, @(x) islogical(x) || ismember(x,[0,1]));
addParameter(p, 'VisibilityCMin', 1, @(x) isscalar(x) && x > 0);
addParameter(p, 'VisibilityCMax', 50, @(x) isscalar(x) && x > 0);
addParameter(p, 'VisibilityI0', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'VisibilityTauRef', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'VisibilityGammaRef', [], @(x) isempty(x) || (isscalar(x) && x > 0));

% IG hyperprior means/concentrations. IG(a,b): mean=b/(a-1), E[1/x]=a/b.
addParameter(p, 'GlobalTauMean', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'GlobalConcentration', 1, @(x) isscalar(x) && x > 0);
addParameter(p, 'LocalGammaMean', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'NoiseScaleMean', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'NoiseConcentration', 1, @(x) isscalar(x) && x > 0);
addParameter(p, 'NoiseCovariance', [], @(x) isempty(x) || isnumeric(x));

% Damping in log-domain for expected precisions.
addParameter(p, 'RhoHyper', 1.0, @(x) isscalar(x) && x > 0 && x <= 1);

parse(p, Data, L, Phi, eigenvalues, sourceSpaceInfo, varargin{:});
opt = p.Results;

%% ------------------------- Dimensions/checks ------------------------------
Y = double(Data);
L = double(L);
Phi = double(Phi);
mu = double(eigenvalues(:));
[nChan, nTime] = size(Y);
[nChanL, nSource] = size(L);
[nSourcePhi, nBasis] = size(Phi);

if nChanL ~= nChan
    error('size(L,1) must match size(Data,1).');
end
if nSourcePhi ~= nSource
    error(['This implementation assumes one fixed source orientation: ', ...
           'size(Phi,1) must equal size(L,2).']);
end
if numel(mu) ~= nBasis
    error('numel(eigenvalues) must match size(Phi,2).');
end

%% ------------------------- Noise shape ------------------------------------
Cy = (Y * Y') / max(nTime,1);
Cn0 = make_noise_shape(opt.NoiseCovariance, nChan, opt.Ridge);
% Separate shape from scalar scale for identifiability.
noise_shape_scale = max(trace(Cn0)/max(nChan,1), opt.Ridge);
Cn0 = Cn0 / noise_shape_scale;
Cn0 = symmetrize_spd(Cn0, opt.Ridge);
Cn0i = inv_spd(Cn0, opt.Ridge);

%% ------------------------- Global LBO covariance factor -------------------
prior_prec = make_gbf_prior_precision(mu, opt.Beta, opt.PriorType, ...
    opt.LambdaEps, opt.PowerExponent, opt.ExpScale, opt.Ridge);
prior_prec = max(real(prior_prec(:)), opt.Ridge);

global_var_shape = 1 ./ prior_prec;
Mg = Phi .* sqrt(global_var_shape(:))';
if opt.NormalizeGlobalTrace
    ng = norm(Mg, 'fro');
    if ng < opt.Ridge
        error('Degenerate global LBO covariance factor.');
    end
    Mg = Mg / ng; % trace(Mg*Mg') = 1
end
Fg = L * Mg;
Kg = size(Mg,2);

%% ------------------------- Local masks/factors ----------------------------
if isempty(opt.LocalMasks)
    if ~isfield(sourceSpaceInfo, 'VertConn') || isempty(sourceSpaceInfo.VertConn)
        error('sourceSpaceInfo.VertConn is required when LocalMasks is empty.');
    end
    centers = opt.LocalCenters;
    if isempty(centers)
        centers = 1:nSource;
        if opt.Verbose && nSource > 1000
            warning(['LocalCenters is empty, so all %d source locations are used as local centers. ', ...
                     'For faster experiments, pass a reduced LocalCenters set or atlas masks.'], nSource);
        end
    end
    if isempty(opt.LocalMaskSigmaHops)
        mask_sigma = max(double(opt.LocalRadiusHops)/2, 1);
    else
        mask_sigma = opt.LocalMaskSigmaHops;
    end
    LocalMasks = build_khop_gaussian_masks(sourceSpaceInfo.VertConn, centers, ...
        round(opt.LocalRadiusHops), mask_sigma);
    local_centers = centers(:);
else
    LocalMasks = double(opt.LocalMasks);
    if size(LocalMasks,1) ~= nSource
        error('LocalMasks must have nSource rows.');
    end
    local_centers = opt.LocalCenters(:);
    if ~isempty(local_centers) && numel(local_centers) ~= size(LocalMasks,2)
        warning('LocalCenters length does not match LocalMasks columns; centers stored as empty.');
        local_centers = [];
    end
end

% Local spectral covariance is deliberately smoother than a sparse point prior,
% but less strongly low-pass than the global branch when LocalEta < 1.
local_prec = prior_prec .^ opt.LocalEta;
local_var_shape = 1 ./ max(local_prec, opt.Ridge);
BaseLocal = Phi .* sqrt(local_var_shape(:))';

[Mlocal, Flocal, local_rank, valid_local, local_factor_energy] = ...
    build_local_lowrank_factors(BaseLocal, LocalMasks, L, round(opt.LocalRank), ...
        opt.LocalEnergyKeep, opt.MinLocalFactorNorm, opt.Ridge);
LocalMasks = LocalMasks(:, valid_local);
if ~isempty(local_centers)
    local_centers = local_centers(valid_local);
end
nLocal = numel(Mlocal);

if nLocal == 0
    warning('No valid local covariance components were constructed; running global-only VB.');
end

%% ------------------------- Data-scaled hyperprior centers -----------------
FgFg = Fg * Fg';
traceFg = real(trace(FgFg));
data_power = max(real(trace(Cy)), opt.Ridge);
if isempty(opt.GlobalTauMean)
    tau0_mean = max(data_power / max(traceFg, opt.Ridge), opt.Ridge);
else
    tau0_mean = opt.GlobalTauMean;
end
if isempty(opt.LocalGammaMean)
    gamma0_mean = max(0.1 * tau0_mean, opt.Ridge);
else
    gamma0_mean = opt.LocalGammaMean;
end
if isempty(opt.NoiseScaleMean)
    noise0_mean = max(1e-2 * trace(Cy)/max(nChan,1), opt.Ridge);
else
    noise0_mean = opt.NoiseScaleMean;
end

% Global IG prior.
aG0 = 2 + opt.GlobalConcentration;
bG0 = (aG0 - 1) * tau0_mean;

% Noise IG prior.
aN0 = 2 + opt.NoiseConcentration;
bN0 = (aN0 - 1) * noise0_mean;

%% ------------------------- Visibility -------------------------------------
if isempty(opt.VisibilityTauRef), tau_ref = tau0_mean; else, tau_ref = opt.VisibilityTauRef; end
if isempty(opt.VisibilityGammaRef), gamma_ref = gamma0_mean; else, gamma_ref = opt.VisibilityGammaRef; end

visibility_info = zeros(nLocal,1);
if nLocal > 0
    Sbase = Cn0 + tau_ref * FgFg;
    Sbase = symmetrize_spd(Sbase, opt.Ridge);
    logdet_base = chol_logdet_local(Sbase, opt.Ridge);
    for r = 1:nLocal
        Sr = Flocal{r} * Flocal{r}';
        visibility_info(r) = 0.5 * max(chol_logdet_local( ...
            Sbase + gamma_ref * Sr, opt.Ridge) - logdet_base, 0);
    end
end

if isempty(opt.VisibilityI0)
    pos = visibility_info(visibility_info > 0 & isfinite(visibility_info));
    if isempty(pos), I0 = 1; else, I0 = median(pos); end
else
    I0 = opt.VisibilityI0;
end
I0 = max(I0, opt.Ridge);
visibility_rho = visibility_info ./ (visibility_info + I0);
visibility_rho(~isfinite(visibility_rho)) = 0;

if opt.UseVisibilityPrior
    c_local = opt.VisibilityCMin + ...
        (opt.VisibilityCMax - opt.VisibilityCMin) .* (1 - visibility_rho);
else
    c_local = ones(nLocal,1) * opt.VisibilityCMin;
end
% Shape > 2 ensures finite variance. The mean is fixed at gamma0_mean for ALL regions.
aR0 = 2 + c_local;
bR0 = (aR0 - 1) * gamma0_mean;

%% ------------------------- Initialize q(hyperparameters) ------------------
% Start from the hyperprior itself.
aG = aG0; bG = bG0;
aR = aR0; bR = bR0;
aN = aN0; bN = bN0;

precG = aG / bG;                    % E_q[1/tau_g]
precR = aR ./ bR;                   % E_q[1/gamma_r]
precN = aN / bN;                    % E_q[1/sigma2]

history.cost = [];
history.sensor_nrmse = [];
history.tau_eff = [];
history.noise_eff = [];
history.gamma_min = [];
history.gamma_med = [];
history.gamma_max = [];
history.relchg = [];

if opt.Verbose
    fprintf(['Running VB-LBO-VisibilityCov: nChan=%d, nSource=%d, nBasis=%d, ', ...
             'nLocal=%d, T=%d\n'], nChan, nSource, nBasis, nLocal, nTime);
end

% Long real records need only sensor sufficient statistics during learning.
useSensorStatistics = nTime >= nChan && isreal(Y) && isreal(L) && ...
    isreal(Phi) && isreal(Cn0);
dataNorm = max(norm(Y, 'fro'), eps);

%% ========================= VB iterations ==================================
for iter = 1:opt.MaxIterations
    old_log_prec = [log(max(precG,opt.Ridge)); log(max(precR,opt.Ridge)); log(max(precN,opt.Ridge))];

    % q(latents): expected precisions define the effective Gaussian prior variances.
    vg = 1 / max(precG, opt.Ridge);
    vr = 1 ./ max(precR, opt.Ridge);
    vn = 1 / max(precN, opt.Ridge);

    % Sensor-space prior covariance Ssrc = F * Gamma_eff * F'.
    Ssrc = vg * FgFg;
    for r = 1:nLocal
        Ssrc = Ssrc + vr(r) * (Flocal{r} * Flocal{r}');
    end
    Ssrc = (Ssrc + Ssrc') / 2;

    SigmaY = Ssrc + vn * Cn0;
    SigmaY = symmetrize_spd(SigmaY, opt.Ridge);
    invSigmaY = inv_spd(SigmaY, opt.Ridge);
    % P*Cy*P squares the conditioning; retain the original order before
    % roundoff amplification approaches sqrt(eps).
    preserveSourceOrder = rcond(SigmaY) < eps^(1/4);
    useStatisticsThisIteration = useSensorStatistics && ~preserveSourceOrder;
    if useStatisticsThisIteration
        meanSensorCovariance = invSigmaY * Cy * invSigmaY';
        globalMeanEnergy = nTime * vg^2 * sum(FgFg .* meanSensorCovariance.', 'all');
    else
        invSigmaY_Y = invSigmaY * Y;
        Ag_bar = vg * (Fg' * invSigmaY_Y);
        globalMeanEnergy = sum(Ag_bar(:).^2);
    end

    % Marginal mean energies and covariance traces suffice for hyperparameters.
    trSigmaAg = max(real(vg * Kg - vg^2 * ...
        sum(conj(Fg) .* (invSigmaY * Fg), 'all')), 0);

    localMeanEnergy = zeros(nLocal,1);
    trSigmaZ = zeros(nLocal,1);
    if preserveSourceOrder
        Source_Estimate = Mg * Ag_bar;
    end
    for r = 1:nLocal
        Fr = Flocal{r};
        kr = local_rank(r);
        if useStatisticsThisIteration
            localMeanEnergy(r) = nTime * vr(r)^2 * ...
                sum(Fr .* (meanSensorCovariance * Fr), 'all');
        else
            localMean = vr(r) * (Fr' * invSigmaY_Y);
            localMeanEnergy(r) = sum(localMean(:).^2);
            if preserveSourceOrder
                Source_Estimate = Source_Estimate + Mlocal{r} * localMean;
            end
        end
        trSigmaZ(r) = max(real(vr(r) * kr - vr(r)^2 * ...
            sum(conj(Fr) .* (invSigmaY * Fr), 'all')), 0);
    end

    % Source reconstruction is needed only for the final returned posterior.
    if useStatisticsThisIteration
        residualTransform = eye(nChan) - Ssrc * invSigmaY;
        residualCovariance = nTime * residualTransform * Cy * residualTransform';
        residual_energy = real(sum(Cn0i .* residualCovariance.', 'all'));
        residualNorm = sqrt(max(real(trace(residualCovariance)), 0));
    else
        if preserveSourceOrder
            residual = Y - L * Source_Estimate;
        else
            residual = Y - Ssrc * invSigmaY_Y;
        end
        residual_energy = real(sum(sum(residual .* (Cn0i * residual))));
        residualNorm = norm(residual, 'fro');
    end

    %% ---- q(tau_g): conjugate inverse-Gamma update -----------------------
    aG_new = aG0 + 0.5 * Kg * nTime;
    Eg_energy = globalMeanEnergy + nTime * trSigmaAg;
    bG_new = bG0 + 0.5 * max(real(Eg_energy), 0);
    precG_new = aG_new / max(bG_new, opt.Ridge);

    %% ---- q(gamma_r): visibility-gated IG update -------------------------
    aR_new = aR0 + 0.5 * local_rank(:) * nTime;
    bR_new = bR0;
    for r = 1:nLocal
        Er_energy = localMeanEnergy(r) + nTime * trSigmaZ(r);
        bR_new(r) = bR0(r) + 0.5 * max(real(Er_energy), 0);
    end
    precR_new = aR_new ./ max(bR_new, opt.Ridge);

    %% ---- q(sigma2): expected residual + posterior uncertainty -----------
    % Exact sensor-space posterior source uncertainty:
    %   F Sigma_latent F' = Ssrc - Ssrc * inv(SigmaY) * Ssrc.
    sensor_post_unc = Ssrc - Ssrc * invSigmaY * Ssrc;
    sensor_post_unc = (sensor_post_unc + sensor_post_unc') / 2;
    uncertainty_energy = nTime * max(real(trace(Cn0i * sensor_post_unc)), 0);

    aN_new = aN0 + 0.5 * nChan * nTime;
    bN_new = bN0 + 0.5 * (residual_energy + uncertainty_energy);
    precN_new = aN_new / max(bN_new, opt.Ridge);

    %% ---- Damped hyperparameter update in log precision -----------------
    rho = opt.RhoHyper;
    precG = exp((1-rho)*log(max(precG,opt.Ridge)) + rho*log(max(precG_new,opt.Ridge)));
    if nLocal > 0
        precR = exp((1-rho)*log(max(precR,opt.Ridge)) + rho*log(max(precR_new,opt.Ridge)));
    end
    precN = exp((1-rho)*log(max(precN,opt.Ridge)) + rho*log(max(precN_new,opt.Ridge)));

    aG = aG_new; bG = bG_new;
    aR = aR_new; bR = bR_new;
    aN = aN_new; bN = bN_new;

    %% ---- Monitoring -----------------------------------------------------
    % This is a marginal negative-log-likelihood proxy, not the full ELBO.
    cost = nTime * (chol_logdet_local(SigmaY, opt.Ridge) + real(trace(Cy * invSigmaY)));
    sensor_nrmse = residualNorm / dataNorm;

    new_log_prec = [log(max(precG,opt.Ridge)); log(max(precR,opt.Ridge)); log(max(precN,opt.Ridge))];
    relchg = norm(new_log_prec - old_log_prec) / max(norm(old_log_prec),1);

    history.cost(end+1) = cost;
    history.sensor_nrmse(end+1) = sensor_nrmse;
    history.tau_eff(end+1) = 1/precG;
    history.noise_eff(end+1) = 1/precN;
    if nLocal > 0
        geff = 1./precR;
        history.gamma_min(end+1) = min(geff);
        history.gamma_med(end+1) = median(geff);
        history.gamma_max(end+1) = max(geff);
    else
        history.gamma_min(end+1) = NaN;
        history.gamma_med(end+1) = NaN;
        history.gamma_max(end+1) = NaN;
    end
    history.relchg(end+1) = relchg;

    if opt.Verbose && (iter == 1 || mod(iter,10)==0)
        fprintf(['  Iter %3d: proxy=%.4g, NRMSE=%.4g, tauEff=%.3e, ', ...
                 'noiseEff=%.3e, relchg=%.3e\n'], ...
                 iter, cost, sensor_nrmse, 1/precG, 1/precN, relchg);
    end

    if iter > 1 && relchg < opt.Tolerance
        if opt.Verbose
            fprintf('Converged at iter %d.\n', iter);
        end
        break;
    end
end

%% ------------------------- Final posterior --------------------------------
% Recompute q(latents) using final expected precisions.
vg = 1/max(precG,opt.Ridge);
vr = 1./max(precR,opt.Ridge);
vn = 1/max(precN,opt.Ridge);
Ssrc = vg * FgFg;
for r = 1:nLocal
    Ssrc = Ssrc + vr(r) * (Flocal{r} * Flocal{r}');
end
SigmaY = symmetrize_spd(Ssrc + vn*Cn0, opt.Ridge);
invSigmaY = inv_spd(SigmaY, opt.Ridge);
invSigmaY_Y = invSigmaY * Y;
Ag_bar = vg * Fg' * invSigmaY_Y;
Source_Estimate = Mg * Ag_bar;
Zbar = cell(nLocal,1);
for r = 1:nLocal
    Zbar{r} = vr(r) * Flocal{r}' * invSigmaY_Y;
    Source_Estimate = Source_Estimate + Mlocal{r} * Zbar{r};
end
Ymean = L * Source_Estimate;

% Posterior source variance diagonal without forming a full nSource x nSource matrix.
prior_var_diag = vg * sum(Mg.^2,2);
GCs = vg * Fg * Mg'; % G * C_s, [nChan x nSource]
for r = 1:nLocal
    prior_var_diag = prior_var_diag + vr(r) * sum(Mlocal{r}.^2,2);
    GCs = GCs + vr(r) * Flocal{r} * Mlocal{r}';
end
Btmp = invSigmaY * GCs;
post_var_diag = max(real(prior_var_diag - sum(GCs .* Btmp,1)'), 0);

%% ------------------------- Outputs ----------------------------------------
Parameters = struct();
Parameters.Method = 'SEAL-VB-LBO-VisibilityCov';
Parameters.ModelEquation = 'Y = L*(Mg*Ag + sum_r Mr*Zr) + E';
Parameters.SourcePosteriorMean = Source_Estimate;
Parameters.SourcePosteriorVarianceDiag = post_var_diag;
Parameters.SensorPrediction = Ymean;
Parameters.SensorResidual = Y - Ymean;
Parameters.SensorNRMSE = norm(Y-Ymean,'fro') / max(norm(Y,'fro'),eps);

Parameters.GlobalFactor = Mg;
Parameters.GlobalEffectiveLeadfield = Fg;
Parameters.GlobalLatentMean = Ag_bar;
Parameters.GlobalPriorPrecisionShape = prior_prec;
Parameters.GlobalSpectralVarianceShape = global_var_shape;
Parameters.GlobalTauShape = aG;
Parameters.GlobalTauScale = bG;
Parameters.GlobalTauPosteriorMean = bG / max(aG-1,1+eps);
Parameters.GlobalTauEffectiveVariance = 1/precG; % 1/E[1/tau]
Parameters.GlobalTauExpectedPrecision = precG;

Parameters.LocalMasks = LocalMasks;
Parameters.LocalCenters = local_centers;
Parameters.LocalFactors = Mlocal;
Parameters.LocalEffectiveLeadfields = Flocal;
Parameters.LocalRanks = local_rank;
Parameters.LocalFactorEnergyRetained = local_factor_energy;
Parameters.LocalEta = opt.LocalEta;
Parameters.LocalLatentMean = Zbar;
Parameters.GammaPriorShape0 = aR0;
Parameters.GammaPriorScale0 = bR0;
Parameters.GammaShape = aR;
Parameters.GammaScale = bR;
Parameters.GammaPosteriorMean = bR ./ max(aR-1,1+eps);
Parameters.GammaEffectiveVariance = 1./precR; % 1/E[1/gamma]
Parameters.GammaExpectedPrecision = precR;

Parameters.VisibilityInformation = visibility_info;
Parameters.VisibilityRho = visibility_rho;
Parameters.VisibilityI0 = I0;
Parameters.VisibilityConcentration = c_local;
Parameters.VisibilityTauRef = tau_ref;
Parameters.VisibilityGammaRef = gamma_ref;

Parameters.NoiseShapeCovariance = Cn0;
Parameters.NoiseShapeScaleRemoved = noise_shape_scale;
Parameters.NoiseShape = aN;
Parameters.NoiseScale = bN;
Parameters.NoisePosteriorMeanScale = bN / max(aN-1,1+eps);
Parameters.NoiseEffectiveScale = 1/precN;
Parameters.NoiseExpectedPrecision = precN;

Parameters.History = history;
Parameters.NumIterationsPerformed = iter;
Parameters.OptionsPassed = opt;

if opt.Verbose
    fprintf('SEAL-VB-LBO-VisibilityCov finished: iter=%d, sensor NRMSE=%.4g\n', ...
        iter, Parameters.SensorNRMSE);
end
end

%% ========================================================================
function prior_prec = make_gbf_prior_precision(mu, beta, prior_type, lambda_eps, power_exp, exp_scale, ridge)
% Same spectral-precision convention as the reference GBF implementation.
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
        base = (mu0 + lambda_eps).^power_exp;
        medp = median(base(base>0));
        if isempty(medp), medp = 1; end
        base = base / max(medp, ridge);
    case "exponential"
        mu_scale = mu0 / max(max(mu0), lambda_eps);
        base = exp(exp_scale * mu_scale);
    otherwise
        error('Unknown PriorType: %s', prior_type);
end
prior_prec = beta_vec .* max(real(base), ridge);
prior_prec = max(prior_prec, ridge);
end

%% ========================================================================
function Cn0 = make_noise_shape(noise_cov, nChan, ridge)
if isempty(noise_cov)
    Cn0 = eye(nChan);
elseif isscalar(noise_cov)
    Cn0 = max(real(noise_cov), ridge) * eye(nChan);
else
    Cn0 = double(noise_cov);
    if ~isequal(size(Cn0), [nChan nChan])
        error('NoiseCovariance must be scalar or nChan x nChan.');
    end
end
Cn0 = symmetrize_spd(Cn0, ridge);
end

%% ========================================================================
function Masks = build_khop_gaussian_masks(VertConn, centers, hops, sigma_hops)
A = sparse(double(VertConn ~= 0));
A = sparse(double((A + A') > 0));
A = A - spdiags(diag(A), 0, size(A,1), size(A,1));
N = size(A,1);
centers = round(centers(:));
if any(centers < 1 | centers > N)
    error('LocalCenters contains invalid source indices.');
end
R = numel(centers);
Masks = zeros(N,R);
for r = 1:R
    c = centers(r);
    dist = inf(N,1);
    dist(c) = 0;
    frontier = false(N,1); frontier(c) = true;
    visited = frontier;
    for h = 1:hops
        nbr = any(A(:,frontier),2);
        nbr = nbr & ~visited;
        dist(nbr) = h;
        visited = visited | nbr;
        frontier = nbr;
        if ~any(frontier), break; end
    end
    keep = isfinite(dist);
    w = zeros(N,1);
    w(keep) = exp(-0.5 * (dist(keep)/max(sigma_hops,eps)).^2);
    Masks(:,r) = w;
end
end

%% ========================================================================
function [Mcell, Fcell, ranks, valid, energy_keep] = build_local_lowrank_factors(BaseLocal, Masks, L, rank_max, energy_target, min_norm, ridge)
R0 = size(Masks,2);
Mcell = cell(R0,1);
Fcell = cell(R0,1);
ranks = zeros(R0,1);
energy_keep = zeros(R0,1);
valid = false(R0,1);
for r = 1:R0
    mask = max(real(Masks(:,r)),0);
    raw = BaseLocal .* mask;
    nr = norm(raw,'fro');
    if nr < min_norm
        continue;
    end

    % Thin SVD gives the best low-rank approximation to Q_r = raw*raw'.
    [U,S,~] = svd(raw,'econ');
    s = diag(S);
    if isempty(s) || s(1) < min_norm
        continue;
    end
    e = cumsum(s.^2) / max(sum(s.^2), ridge);
    k_energy = find(e >= energy_target, 1, 'first');
    if isempty(k_energy), k_energy = numel(s); end
    kr = min([rank_max, k_energy, numel(s)]);
    Mr = U(:,1:kr) * diag(s(1:kr));

    % Unit-trace covariance normalization: trace(Mr*Mr') = ||Mr||_F^2 = 1.
    nMr = norm(Mr,'fro');
    if nMr < min_norm
        continue;
    end
    Mr = Mr / nMr;

    Mcell{r} = Mr;
    Fcell{r} = L * Mr;
    ranks(r) = kr;
    energy_keep(r) = e(kr);
    valid(r) = true;
end
Mcell = Mcell(valid);
Fcell = Fcell(valid);
ranks = ranks(valid);
energy_keep = energy_keep(valid);
end

%% ========================================================================
function A = symmetrize_spd(A, ridge)
A = (A + A')/2;
scale = max(real(trace(A))/max(size(A,1),1), 1);
A = A + ridge * scale * eye(size(A));
end

%% ========================================================================
function Ainv = inv_spd(A, ridge)
A = symmetrize_spd(A, ridge);
[R,err] = chol(A,'lower');
if err ~= 0
    A = A + 1e-6 * max(real(trace(A))/max(size(A,1),1),1) * eye(size(A));
    R = chol(A,'lower');
end
Ainv = R' \ (R \ eye(size(A)));
end

%% ========================================================================
function val = chol_logdet_local(A, ridge)
A = symmetrize_spd(A, ridge);
[R,err] = chol(A,'lower');
if err ~= 0
    A = A + 1e-6 * max(real(trace(A))/max(size(A,1),1),1) * eye(size(A));
    R = chol(A,'lower');
end
val = 2 * sum(log(max(diag(R), realmin)));
end
