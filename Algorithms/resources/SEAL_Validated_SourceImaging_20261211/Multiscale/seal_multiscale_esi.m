function [Source_Estimate, Parameters] = seal_multiscale_esi(Data, L, sourceSpaceInfo, opts)
%SEAL_MULTISCALE_ESI Multiscale variational Bayesian EEG/MEG source imaging.
%   A SINGLE MATLAB FILE. All modules are local functions below this entry point.
%   The four models are selected using two fields of opts:
%      opts.SpatialModel  : 'continuous' | 'discrete'
%      opts.TemporalModel : 'ard' | 'full'
%   Example:
%      opts = struct('SpatialModel','discrete','TemporalModel','full');
%      [S,P] = seal_multiscale_esi(Data,L,sourceSpaceInfo,opts);
%      plot(P.ELBOHistory); title('Full ELBO (higher is better)');
%   To compare all four, run this function in a 2-by-2 for-loop, setting
%   the two options each time. Fix rng(seed) before each call for fairness.
%   Source_Estimate is N x T; Parameters is a results struct.
%   All dependencies are core MATLAB functions (no separate .m files).
%
%   Required:
%     Data            M x T EEG/MEG data (baseline corrected, consistent reference)
%                     T=1 is supported; do not temporally demean a single snapshot.
%     L               M x N lead field
%     sourceSpaceInfo  struct with sparse .VertConn (V x V)
%
%   Four model variants; do NOT rank across families using ELBO values.
%   Compare held-out prediction or source recovery against ground truth.
%   Only two settings select the four model configurations:
%     opts.SpatialModel  = 'continuous' (default) or 'discrete'
%     opts.TemporalModel = 'ard' (default) or 'full'
%
%   Optional: NumComponents=4, Scales=0:2, MaxIter=100, Tol=1e-5,
%     Effective NumComponents=min(requested, retained sensors, time points).
%     UseFloor=true, PriorFloor=1e-3, DirichletAlpha=1,
%     NoiseCovariance=[], UpdateNoiseCovariance=1, SpatialSteps=3, Verbose=true.
%   GammaUpdate='mm' (default), 'pg', or 'theta-mm' (continuous, DirichletAlpha=1).
%   KernelNormalization='sensor' or 'none'.
%   InitMode='uniform', 'mne', or 'matched'; BlockCorrelation=0.95.
%   'matched' starts normalized/raw runs at the same sensor covariance F.
%   Graph-hop 2 is cumulative (distance <= 2) in SEAL. On Cortex_FS_5k
%   this has the SAME support as STARTS A^2+I, but not on every graph.
%   For a matched fixed-2-hop kernel comparison with STARTS, use:
%   opts.Scales=2; opts.BlockCorrelation=0.99;
%   opts.KernelNormalization='none'; opts.SourcePenalty=0;
%   SourcePenalty=0 (default) disables source-variance shrinkage. Values >0
%   add a fixed, gain-aware penalty on tr(C_X), calibrated at initialization.
%   For SourcePenalty>0, UseFloor=true is required: scaling the covariance
%   gauge would otherwise change the penalty. See PenalizedObjectiveHistory.
%   MM is scale-equivariant for gamma; the full ELBO is always monitored.
%   UpdateNoiseCovariance: 0 fixes supplied noise; 1 learns analysis-space diagonal noise.
%   Full supplied covariance is whitened internally in the retained sensor space.
%   Internal scaling is undone in source, Gamma, noise and ELBO outputs.
%
%   Parameters.ELBOHistory is the FULL ELBO (higher is better),
%   including temporal Gaussian KL and normalized spatial scale priors.
%   Parameters.NegativeELBOHistory is the original negative ELBO.
%   PenalizedObjectiveHistory = NegativeELBOHistory + spatial MAP penalty.
%   Only the latter is optimized when SourcePenalty > 0; this is NOT an
%   unpenalized variational ELBO and is not comparable across strengths.
%   The spatial factor q(X) is eliminated analytically when evaluated.
%
%   Revision 13 (2026-11-16): disable threshold pruning by default; retain
%   boundary reactivation for zeros introduced by the covariance updates.
%   Revision 12 (2026-11-14): calibrate initial spatial power to the actual
%   kernel and temporal-factor energy, including unnormalized fixed-hop kernels.
%   Compute posterior covariance without subtractive cancellation at high SNR.
%   Fixed hop matches STARTS's spatial prior (for matching graph support/rho),
%   not its component-factorized posterior or its optimization trajectory.
%   Revision 11 (2026-11-11): restore the component cap, check inactive scales
%   before convergence, allow unobservable data, and restore rollback diagnostics.
%   Revision 10 (2026-11-08): nonconvex prior solver repair, initialization
%   checks, reference/noise coordinates, reversible active-set pruning.
%   Additional options:
%     SensorProjection='none' | 'average-reference' (explicit EEG opt-in).
%     NoiseCovariance may be full; positive definite on the retained space.
%     Known correlated noise is whitened internally. UpdateNoiseCovariance=0
%     preserves it; =1 learns diagonal noise in the resulting analysis basis.
%     KernelStorage='auto' | 'dense' | 'factor'. Auto stores the smaller form.
%     CandidateSolver='auto' | 'chol' | 'eigen'. Auto uses low-rank label
%     updates where possible, with shared base eigendecomposition per center.
%     PruneRelative=0 disables threshold pruning by default. Explicit positive
%     thresholds enable removals that must not increase the objective.
%     ReactivateEvery=5 still revisits zeros introduced by covariance updates.
%     ParameterTol=1e-4 supplements Tol; convergence is not global optimality.
%     InitMaxRetries=5, InitTolerance=1e-12.
%   PriorFloor is an explicit trace/floor model constraint, not exact ARD
%   deletion. TemporalCovariance is the PRIOR; TemporalPosteriorCovariance
%   stores Cphi. Neither is the final source-signal uncertainty of Eq. (15).
%   NoiseCovariance output is mapped to input channels. ELBO is expressed
%   in the retained orthonormal sensor coordinates, including whitening and
%   RMS Jacobians. Gamma uses analysis-space kernel normalization when sensor
%   normalization is selected. SensorTransform acts before RMS scaling.
%   Save this file as seal_multiscale_esi.m. Only base MATLAB is required.

Y = Data;
if nargin < 4 || isempty(opts), opts = struct(); end
assert(isstruct(opts) && isscalar(opts), 'opts must be a scalar struct.');
opts = fill_defaults(opts);
validateattributes(Data,{'single','double'},{'real','finite','2d','nonempty'},mfilename,'Data');
validateattributes(L,{'single','double'},{'real','finite','2d','nonempty'},mfilename,'L');
Y=double(Y); L=double(L);
[M,T] = size(Y);
[M2,~] = size(L);
assert(M == M2, 'Y and L have incompatible sizes.');
assert(all(isfinite(Y(:))) && all(isfinite(L(:))), 'Inputs must be finite.');
assert(isfield(sourceSpaceInfo,'VertConn'), 'Missing VertConn.');
assert(ismember(opts.SpatialModel, {'continuous','discrete'}), 'Unknown SpatialModel.');
assert(ismember(opts.TemporalModel, {'ard','full'}), 'Unknown TemporalModel.');
assert(all(opts.Scales >= 0 & opts.Scales == floor(opts.Scales)), 'Scales must be nonnegative integers.');
assert(opts.PriorFloor > 0 && opts.PriorFloor < 1, 'PriorFloor must be in (0,1).');

[Y,L,inputNoise,sensor] = esi_sensor_coordinates(Y,L,opts);
[M,T] = size(Y);
% Scale by RMS (rather than maximum artifact amplitude) for robustness.
leadfieldScale=max(abs(L(:)));
if leadfieldScale==0
    error('seal_multiscale_esi:ZeroLeadfield','Lead field is identically zero.');
end
maxY=max(abs(Y(:)));
if maxY==0
    % Zero data contains no information about physical voltage units.
    % When noise is known, its standard deviation defines a scale that
    % transforms correctly under Data -> a*Data, Cn -> a^2*Cn.
    if isempty(inputNoise)
        error('seal_multiscale_esi:ZeroDataNeedsNoise', ...
            'Zero Data requires an explicit positive NoiseCovariance to define a physical scale.');
    end
    dataScale=sqrt(max(inputNoise));
else
    dataScale=maxY*sqrt(mean((Y(:)/maxY).^2));
    if ~isempty(inputNoise)
        dataScale=max(dataScale,sqrt(max(inputNoise)));
    end
end
assert(isfinite(dataScale) && dataScale>0, ...
    'seal_multiscale_esi:InvalidDataScale', 'Invalid internal data scale.');
if ~opts.UpdateNoiseCovariance && isempty(inputNoise)
    error('seal_multiscale_esi:MissingNoise', ...
        'Fixed noise requires an explicit NoiseCovariance.');
end
Y=Y/dataScale; L=L/leadfieldScale;

K = min([opts.NumComponents,M,T]);
estimatedDenseBytes = 8*double(size(sourceSpaceInfo.VertConn,1))*numel(opts.Scales)*M*M;
if strcmp(opts.KernelStorage,'dense') && estimatedDenseBytes > 2e9
    warning('seal_multiscale_esi:KernelMemory', ...
        'Dense kernel storage exceeds 2 GB; consider KernelStorage=auto.');
end
[patches, Kernels] = esi_build_kernels(L, sourceSpaceInfo.VertConn, ...
    opts.Scales, opts.BlockCorrelation, opts.KernelNormalization,opts.KernelStorage);
I = size(Kernels,1); S = size(Kernels,2);
if isscalar(opts.DirichletAlpha)
    alphaDir = opts.DirichletAlpha*ones(1,S);
else
    assert(numel(opts.DirichletAlpha)==S, 'DirichletAlpha needs S entries.');
    alphaDir = reshape(opts.DirichletAlpha,1,S);
end
assert(all(alphaDir >= 1), 'DirichletAlpha must be >=1 (untruncated MAP).');
if strcmp(opts.GammaUpdate,'theta-mm')
    assert(strcmp(opts.SpatialModel,'continuous') && all(alphaDir==1), ...
        'theta-mm requires continuous scale weights and DirichletAlpha=1.');
end

if isempty(inputNoise)
    dataPower = mean(sum(Y.^2,2)) / T;
    noiseVar = max(0.1*dataPower, 1e-12);
    noise = noiseVar * ones(M,1);
else
    noise = (inputNoise/dataScale)/dataScale;
end
noiseFloor = max(1e-12, 1e-7*mean(diag(Y*Y'/T)));
if opts.UpdateNoiseCovariance, noise = max(noise, noiseFloor); end
assert(all(isfinite(noise) & noise>0),'seal_multiscale_esi:NoiseDynamicRange', ...
    'Noise variances are outside the supported dynamic range after scaling.');
fixedNoise=noise;

% Nonzero temporal SVD initialization in the noise-whitened sensor space.
Yw = bsxfun(@rdivide, Y, sqrt(noise));
[~,D,W] = svd(Yw,'econ');
r0 = min(K, sum(diag(D) > 1e-10*max(diag(D))));
Phi = 1e-3*randn(K,T);
for k = 1:r0
    Phi(k,:) = sqrt(D(k,k))*W(:,k)';
end
Cphi = 0.1*eye(K);
Prior = eye(K);

% Uniform positive center-amplitude initialization; kernels optionally
% carry sensor-energy normalization. Matched mode rescales raw amplitudes.
dataPower = mean(sum(Y.^2,2))/T;
gamma = ones(I,1)*max(0.1*dataPower/max(I*K,1), 1e-12);
if strcmp(opts.InitMode,'mne')
    % Low-cost source-energy initialization; retain equal total initial power.
    nOrient=size(L,2)/I;
    mu=L'*((L*L'+10*mean(noise)*eye(M))\Y);
    e=reshape(mean(mu.^2,2),nOrient,I);
    energy=sum(e,1)';
    energy=energy+0.05*max(energy);
    if any(energy>0), gamma=gamma.*(energy/max(mean(energy),realmin)); end
end
for i=1:I
    if all(cellfun(@(kernel) kernel.trace==0, Kernels(i,:)))
        gamma(i)=0;
    end
end
scaleWeights = ones(I,S)/S;
labels = ceil(S/2)*ones(I,1);
if strcmp(opts.InitMode,'matched') && ...
        strcmp(opts.KernelNormalization,'none')
    % Reparameterize a uniform NORMALIZED-kernel initialization so the
    % unnormalized run begins at exactly the same F=LC_XL'.
    for i=1:I
        if gamma(i)==0, continue; end
        if strcmp(opts.SpatialModel,'discrete')
            gamma(i)=gamma(i)/patches{i,labels(i)}.sensorTrace;
        else
            theta=zeros(1,S);
            for j=1:S
                if ~patches{i,j}.unobservable
                    theta(j)=gamma(i)/S/patches{i,j}.sensorTrace;
                end
            end
            gamma(i)=sum(theta);
            if gamma(i)>0, scaleWeights(i,:)=theta/gamma(i); end
        end
    end
end
% Dirichlet shape > 1 assigns zero density at an exact zero weight.
% Its MAP initialization therefore must stay in the simplex interior.
% Uniform Dirichlet (all alpha=1) permits exact zeros, as in theta-mm.
if strcmp(opts.SpatialModel,'continuous') && any(alphaDir>1)
    scaleWeights=max(scaleWeights,1e-8);
    scaleWeights=bsxfun(@rdivide,scaleWeights,sum(scaleWeights,2));
end

F = esi_sensor_cov(Kernels,gamma,scaleWeights,labels,opts.SpatialModel);
% Match E[||L*X*Phi||_F^2] at the initial temporal mean, not the number of kernels.
initialEnergy = trace(F)*sum(Phi(:).^2);
if initialEnergy>0 && any(Y(:))
    powerScale = sum(Y(:).^2)/initialEnergy;
    gamma = powerScale*gamma;
    F = powerScale*F;
end
sp = esi_spatial(Y, Phi, Cphi, F, noise);
[Phi,sp,initialization] = esi_check_initialization(Y,Phi,Cphi,sp,noise,opts);
initialization.PriorMeanEnergyRatio = trace(F)*sum(Phi(:).^2)/max(sum(Y(:).^2),realmin);
% Gain-aware spatial covariance penalty rates are calibrated ONCE at the
% initial sensor posterior; not recomputed inside optimization.
penaltyRates = esi_source_rates(patches,Kernels,sp,noise,opts.SourcePenalty);
oldELBO = esi_elbo(Y, Phi, Cphi, Prior, noise, sp, scaleWeights, labels, alphaDir, opts.SpatialModel);
oldObj = oldELBO+esi_source_cost(gamma,scaleWeights,labels,penaltyRates,opts.SpatialModel);
history = oldELBO;
objectiveHistory = oldObj;
converged=false; stopReason='MaxIter'; stableCount=0;
parameterHistory = zeros(0,1);
activeHistory = nnz(gamma);
priorDiagnostics = struct('ProjectedGradient',NaN,'PairwiseChecked',false);
prunedHistory = zeros(0,1); reactivatedHistory = zeros(0,1);

for it = 1:opts.MaxIter
    old.gamma = gamma; old.scaleWeights = scaleWeights; old.labels = labels;
    old.Phi = Phi; old.Cphi = Cphi; old.Prior = Prior; old.noise = noise;
    old.sp = sp;
    old.priorDiagnostics = priorDiagnostics;

    % 1. Coordinate-optimal q(X) is already represented by sp.
    % 2. Coordinate-optimal q(Phi), with q(X) held fixed.
    [Phi,Cphi] = esi_temporal(Y,sp,noise,Prior);
    Sphi = Phi*Phi' + T*Cphi;

    % 3. Empirical-Bayes temporal M-step: two explicit alternatives.
    if opts.UseFloor
        [Prior,priorDiagnostics] = esi_prior_update(Sphi, Prior, opts.TemporalModel, opts.PriorFloor, T);
    else
        if strcmp(opts.TemporalModel,'ard')
            Prior = diag(diag(Sphi)/T);
        else
            Prior = (Sphi/T + (Sphi/T)')/2;
        end
        % Exact scale gauge: all spatial and temporal moments are transformed.
        a = K/trace(Prior);
        Prior = a*Prior;
        gamma = gamma/a;
        Phi = sqrt(a)*Phi;
        Cphi = a*Cphi;
    end

    % 4. Profile out q(X) for each spatial hyperparameter candidate.
    checkInactive = mod(it-1,opts.ReactivateEvery)==0;
    [gamma,scaleWeights,labels,activeStats] = esi_spatial_opt(Y,Kernels,noise,Phi,Cphi, ...
        gamma,scaleWeights,labels,alphaDir,opts.SpatialModel,opts.SpatialSteps, ...
        opts.GammaUpdate,penaltyRates,opts,checkInactive);
    F = esi_sensor_cov(Kernels,gamma,scaleWeights,labels,opts.SpatialModel);
    sp = esi_spatial(Y,Phi,Cphi,F,noise);

    % 5. Closed-form diagonal noise M-step, with a fixed positive floor.
    if opts.UpdateNoiseCovariance
        R = Y-sp.U*Phi;
        Sn = R*R' + T*sp.U*Cphi*sp.U';
        for r=1:K
            Sn = Sn + sp.d(r)*sp.Sigma(:,:,r);
        end
        noise = max(diag(Sn)/T, noiseFloor);
    end

    % 6. Complete negative ELBO after refreshing the spatial posterior.
    sp = esi_spatial(Y,Phi,Cphi,F,noise);
    ELBO = esi_elbo(Y,Phi,Cphi,Prior,noise,sp,scaleWeights,labels,alphaDir,opts.SpatialModel);
    obj = ELBO + esi_source_cost(gamma,scaleWeights,labels,penaltyRates,opts.SpatialModel);
    if obj > oldObj + 1e-9*M*T
        warning('seal_multiscale_esi:ELBOIncrease', ...
            'Penalized objective increased at iteration %d. Restoring previous iterate.',it);
        stopReason='ELBOIncrease';
        gamma=old.gamma; scaleWeights=old.scaleWeights; labels=old.labels;
        Phi=old.Phi; Cphi=old.Cphi; Prior=old.Prior; noise=old.noise; sp=old.sp;
        priorDiagnostics=old.priorDiagnostics;
        break;
    end
    history(end+1,1) = ELBO; %#ok<AGROW>
    objectiveHistory(end+1,1) = obj; %#ok<AGROW>
    parameterChange = max([esi_relative_change(sp.F,old.sp.F), ...
        esi_relative_change(noise,old.noise), ...
        esi_relative_change(Prior,old.Prior), ...
        esi_relative_change(sp.U*Phi,old.sp.U*old.Phi), ...
        esi_relative_change(gamma,old.gamma), ...
        esi_relative_change(scaleWeights,old.scaleWeights), ...
        double(any(labels~=old.labels))]);
    parameterHistory(end+1,1)=parameterChange;
    activeHistory(end+1,1)=nnz(gamma);
    prunedHistory(end+1,1)=activeStats.Pruned;
    reactivatedHistory(end+1,1)=activeStats.Reactivated;
    change = abs(oldObj-obj)/(M*T); % invariant to additive constants
    if opts.Verbose && (it==1 || mod(it,10)==0)
        fprintf('[%s/%s] iter %3d  physical negELBO = %.7g  penalized = %.7g  gain/(MT) = %.2e\n', ...
            opts.SpatialModel,opts.TemporalModel,it, ...
            ELBO+M*T*log(dataScale)+T*sensor.LogVolume, ...
            obj+M*T*log(dataScale)+T*sensor.LogVolume,change);
    end
    oldELBO=ELBO;
    oldObj=obj;
    if change<opts.Tol && parameterChange<opts.ParameterTol && it>=15
        stableCount=stableCount+1;
    else, stableCount=0;
    end
    inactive=gamma==0;
    previouslyInactive=old.gamma==0;
    if strcmp(opts.SpatialModel,'continuous') && all(alphaDir==1)
        inactive=bsxfun(@times,gamma,scaleWeights)==0;
        previouslyInactive=bsxfun(@times,old.gamma,old.scaleWeights)==0;
    end
    % A boundary created after this iteration's scan has not been checked yet.
    boundaryChecked=checkInactive && ~any(inactive(:) & ~previouslyInactive(:));
    needsBoundaryCheck=opts.SpatialSteps>0 && any(inactive(:));
    if stableCount>=5 && (boundaryChecked || ~needsBoundaryCheck)
        converged=true;stopReason='Tolerance';break;
    end
end

[Xbar,Source] = esi_reconstruct(L,patches,gamma,scaleWeights,labels,opts.SpatialModel,sp,Phi,noise);
collapsed=norm(L*Source,'fro') < 1e-5*max(norm(Y,'fro'),eps);
% Restore physical units; the data-density Jacobian shifts the negative bound.
Xbar=(Xbar*dataScale)/leadfieldScale;
Source=(Source*dataScale)/leadfieldScale;
coordinateOffset=M*T*log(dataScale)+T*sensor.LogVolume;
history=history+coordinateOffset;
objectiveHistory=objectiveHistory+coordinateOffset;
Parameters.PenalizedObjectiveHistory=objectiveHistory;
Parameters.PenalizedObjective=objectiveHistory(end);
Parameters.SourcePenalty=opts.SourcePenalty;
Parameters.SourcePenaltyValue=objectiveHistory(end)-history(end);
Parameters.SpatialFactors = Xbar;
Parameters.TemporalFactors = Phi;
if strcmp(opts.KernelNormalization,'sensor')
    Parameters.Gamma = (gamma*dataScale)*dataScale;
else
    Parameters.Gamma = (gamma*dataScale/leadfieldScale)* ...
                       (dataScale/leadfieldScale);
end
if strcmp(opts.SpatialModel,'continuous')
    Parameters.ScaleWeights = scaleWeights;
else
    Parameters.ScaleLabels = labels;
end
Parameters.TemporalCovariance = Prior;
Parameters.TemporalPosteriorCovariance = Cphi;
if ~opts.UpdateNoiseCovariance && ~isempty(inputNoise)
    Parameters.NoiseCovariance=diag(inputNoise);
else
    Parameters.NoiseCovariance=diag((noise*dataScale)*dataScale);
end
if ~opts.UpdateNoiseCovariance, assert(isequal(noise,fixedNoise)); end
Parameters.AnalysisNoiseCovariance=Parameters.NoiseCovariance;
Parameters.NoiseCovariance=sensor.BackTransform*Parameters.AnalysisNoiseCovariance*sensor.BackTransform';
Parameters.SensorTransform=sensor.Transform;
Parameters.SensorBackTransform=sensor.BackTransform;
Parameters.SensorProjection=opts.SensorProjection;
Parameters.NoiseWhitened=sensor.Whitened;
Parameters.LikelihoodDimension=M;
Parameters.ELBOCoordinateSystem='orthonormal retained sensor coordinates';
Parameters.GammaCoordinateSystem='analysis coordinates before RMS scaling';
Parameters.UpdateNoiseCovariance=opts.UpdateNoiseCovariance;
Parameters.DataScale=dataScale;
Parameters.LeadfieldScale=leadfieldScale;
Parameters.ELBOHistory = -history;             % full ELBO, maximize
Parameters.NegativeELBOHistory = history;     % negative ELBO, minimize
Parameters.NegativeELBO = history(end);
Parameters.ELBO = -history(end);
Parameters.NumIterations = numel(history)-1;
Parameters.SpatialModel = opts.SpatialModel;
Parameters.TemporalModel = opts.TemporalModel;
Parameters.Scales = opts.Scales;
Parameters.CollapsedToZero = collapsed;
Parameters.Converged=converged;
Parameters.StopReason=stopReason;
Parameters.GammaUpdate=opts.GammaUpdate;
Parameters.KernelNormalization=opts.KernelNormalization;
Parameters.InitMode=opts.InitMode;
Parameters.NumComponents=K;
Parameters.Initialization=initialization;
Parameters.ParameterChangeHistory=parameterHistory;
Parameters.ActiveCenterHistory=activeHistory;
Parameters.PrunedCenterHistory=prunedHistory;
Parameters.ReactivatedCenterHistory=reactivatedHistory;
Parameters.PriorSolverDiagnostics=priorDiagnostics;
Parameters.PriorFloor=opts.PriorFloor;
Parameters.UseFloor=opts.UseFloor;
Parameters.KernelStorage=opts.KernelStorage;
Parameters.CandidateSolver=opts.CandidateSolver;
Parameters.PruneRelative=opts.PruneRelative;
Parameters.WhitenedObservableCovarianceNorm=norm(bsxfun(@rdivide, ...
    bsxfun(@rdivide,sp.F,sqrt(noise)),sqrt(noise)'),'fro');
if collapsed
    warning('seal_multiscale_esi:SourceCollapse', ...
        'Estimated source activity is close to zero.');
end
Source_Estimate = Source;
end

function opts = fill_defaults(opts)
def = struct('SpatialModel','continuous','TemporalModel','ard', ...
    'NumComponents',4,'Scales',0:2,'MaxIter',100,'Tol',1e-5, ...
    'UseFloor',true,'PriorFloor',1e-3,'DirichletAlpha',1, ...
    'NoiseCovariance',[],'UpdateNoiseCovariance',1,'SpatialSteps',3,'Verbose',true,...
    'GammaUpdate','mm','KernelNormalization','sensor',...
    'InitMode','uniform','BlockCorrelation',0.95,'SourcePenalty',0, ...
    'SensorProjection','none','KernelStorage','auto','CandidateSolver','auto', ...
    'PruneRelative',0,'ReactivateEvery',5,'ParameterTol',1e-4, ...
    'InitMaxRetries',5,'InitTolerance',1e-12);
names = fieldnames(def);
unknown=setdiff(fieldnames(opts),names);
if ~isempty(unknown)
    error('seal_multiscale_esi:UnknownOption','Unknown option(s): %s.',strjoin(unknown,', '));
end
for j=1:numel(names)
    if ~isfield(opts,names{j}) || isempty(opts.(names{j}))
        opts.(names{j}) = def.(names{j});
    end
end
opts.SpatialModel = lower(char(opts.SpatialModel));
opts.TemporalModel = lower(char(opts.TemporalModel));
opts.GammaUpdate=lower(char(opts.GammaUpdate));
opts.KernelNormalization=lower(char(opts.KernelNormalization));
opts.InitMode=lower(char(opts.InitMode));
opts.SensorProjection=lower(char(opts.SensorProjection));
opts.KernelStorage=lower(char(opts.KernelStorage));
opts.CandidateSolver=lower(char(opts.CandidateSolver));
assert(ismember(opts.SensorProjection,{'none','average-reference'}),'Unknown SensorProjection.');
assert(ismember(opts.KernelStorage,{'auto','dense','factor'}),'Unknown KernelStorage.');
assert(ismember(opts.CandidateSolver,{'auto','eigen','chol'}),'Unknown CandidateSolver.');
validateattributes(opts.PruneRelative,{'numeric'},{'real','finite','scalar','>=',0,'<',1});
validateattributes(opts.ParameterTol,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(opts.ReactivateEvery,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(opts.InitMaxRetries,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
validateattributes(opts.InitTolerance,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(opts.PriorFloor,{'numeric'},{'real','finite','scalar','positive','<',1});
assert(ismember(opts.GammaUpdate,{'mm','pg','theta-mm'}),'Unknown GammaUpdate.');
assert(ismember(opts.KernelNormalization,{'sensor','none'}), ...
    'Unknown KernelNormalization.');
assert(ismember(opts.InitMode,{'uniform','mne','matched'}),'Unknown InitMode.');
validateattributes(opts.BlockCorrelation,{'numeric'}, ...
    {'real','finite','scalar','>=',0,'<',1});
validateattributes(opts.NumComponents,{'numeric'}, ...
    {'real','finite','scalar','integer','positive'});
assert(isscalar(opts.UseFloor) && ismember(opts.UseFloor,[0,1]), ...
    'UseFloor must be a scalar logical or 0/1.');
assert(isscalar(opts.Verbose) && ismember(opts.Verbose,[0,1]), ...
    'Verbose must be a scalar logical or 0/1.');
assert(opts.NumComponents>=1 && opts.NumComponents==floor(opts.NumComponents),'Invalid NumComponents.');
validateattributes(opts.SourcePenalty,{'numeric'}, ...
    {'real','finite','scalar','nonnegative'});
if opts.SourcePenalty>0 && ~opts.UseFloor
    error('seal_multiscale_esi:GaugePriorConflict', ...
        'SourcePenalty requires UseFloor=true (constrained temporal prior).');
end
validateattributes(opts.MaxIter,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
validateattributes(opts.SpatialSteps,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
validateattributes(opts.Tol,{'numeric'},{'real','finite','scalar','nonnegative'});
validateattributes(opts.Scales,{'numeric'},{'real','finite','vector','nonempty','integer','nonnegative'});
assert(numel(unique(opts.Scales))==numel(opts.Scales), ...
    'Scales must not contain duplicate hop orders.');
validateattributes(opts.DirichletAlpha,{'numeric'},{'real','finite','vector','nonempty','positive'});
assert(isscalar(opts.UpdateNoiseCovariance) && ismember(opts.UpdateNoiseCovariance,[0 1]), ...
    'seal_multiscale_esi:InvalidNoiseMode','UpdateNoiseCovariance must be 0 (fixed) or 1 (diagonal).');
end


%% =========================================================================
%% LOCAL MODULE: ESI BUILD KERNELS
%% =========================================================================
function [patches,Kernels] = esi_build_kernels(L,VertConn,scales,rho,normalization,storage)
%ESI_BUILD_KERNELS Graph-hop patches and their normalized sensor kernels.
%   Uses an equicorrelated patch covariance (same spirit as STARTS).
%   Stores patch indices and normalization, not dense N x N matrices.
[M,N] = size(L);
V = size(VertConn,1);
assert(size(VertConn,2)==V && mod(N,V)==0, 'Invalid connectivity/lead-field dimensions.');
nd = N/V; % usually 1 or 3 orientations per cortical vertex
A = spones(sparse(VertConn)+sparse(VertConn)');
A = A - spdiags(diag(A),0,V,V);
kernelFloor=eps*max(sum(L.^2,1))/M;
I=V; S=numel(scales);
patches=cell(I,S); Kernels=cell(I,S);
for i=1:I
    for s=1:S
        active=false(V,1); active(i)=true;
        frontier=i;
        for hop=1:scales(s)
            next=find(any(A(frontier,:),1))';
            next=next(~active(next));
            active(next)=true;
            frontier=next;
            if isempty(frontier), break; end
        end
        verts=find(active);
        cols=reshape(bsxfun(@plus,nd*(verts(:)-1),1:nd)',[],1);
        B=L(:,cols);
        % K = L*Q*L', Q = kron((1-rho)I + rho*11', I_nd).
        Z=zeros(M,nd);
        for o=1:nd
            Z(:,o)=sum(B(:,o:nd:end),2);
        end
        c=((1-rho)*sum(B(:).^2)+rho*sum(Z(:).^2))/M;
        if c <= kernelFloor
            unobservable=true;
            normConstant=1;
        else
            unobservable=false;
            if strcmp(normalization,'sensor'), normConstant=c;
            else, normConstant=1;
            end
        end
        patch.cols=cols;
        patch.nd=nd;
        patch.rho=rho;
        patch.norm=normConstant;
        if unobservable, patch.sensorTrace=1;
        else, patch.sensorTrace=c;
        end
        patch.unobservable=unobservable;
        patches{i,s}=patch;
        kernel.factor=[]; kernel.dense=[]; kernel.trace=0; kernel.dimension=M;
        if ~unobservable
            H=[sqrt(1-rho)*B,sqrt(rho)*Z]/sqrt(normConstant);
            kernel.trace=sum(H(:).^2);
            if strcmp(storage,'factor') || (strcmp(storage,'auto') && size(H,2)<M)
                kernel.factor=H;
            else
                kernel.dense=H*H';
            end
        end
        Kernels{i,s}=kernel;
    end
end
end


%% =========================================================================
%% LOCAL MODULE: ESI SENSOR COV
%% =========================================================================
function F = esi_sensor_cov(Kernels,gamma,scaleWeights,labels,spatialModel)
%ESI_SENSOR_COV F = L*C_X*L', assembled without forming C_X.
[I,S] = size(Kernels);
M=Kernels{1,1}.dimension;
F=zeros(M);
for i=1:I
    if gamma(i)==0, continue; end
    if strcmp(spatialModel,'discrete')
        F=F+gamma(i)*esi_kernel_matrix(Kernels{i,labels(i)});
    else
        for s=1:S
            if scaleWeights(i,s)>0
                F=F+gamma(i)*scaleWeights(i,s)*esi_kernel_matrix(Kernels{i,s});
            end
        end
    end
end
F=(F+F')/2;
end


%% =========================================================================
%% LOCAL MODULE: ESI SPATIAL
%% =========================================================================
function sp = esi_spatial(Y,Phi,Cphi,F,noise)
%ESI_SPATIAL Optimal mean-field spatial factor in rotated sensor space.
%   Corresponds to Eq. (11)-(12); supports singular source covariance.
[M,T] = size(Y); %#ok<ASGLU>
K=size(Phi,1);
E=Phi*Phi' + T*Cphi;
[V,D]=eig((E+E')/2);
[d,order]=sort(diag(D),'descend');
V=V(:,order);
b=Y*Phi'*V;
Urot=zeros(M,K);
Sigma=zeros(M,M,K);
Cn=diag(noise);
for r=1:K
    Cr=Cn+d(r)*F;
    Urot(:,r)=F*(Cr\b(:,r));
    % F-F*(F+Cn/d)^-1*F loses small posterior variances at high SNR.
    Sigma(:,:,r)=F*(Cr\Cn);
    Sigma(:,:,r)=(Sigma(:,:,r)+Sigma(:,:,r)')/2;
end
sp.F=F;
sp.V=V;
sp.d=d;
sp.b=b;
sp.U=Urot*V';
sp.Sigma=Sigma; % K rotated M x M covariance blocks, not K^2 blocks
end


%% =========================================================================
%% LOCAL MODULE: ESI TEMPORAL
%% =========================================================================
function [Phi,Cphi] = esi_temporal(Y,sp,noise,Prior)
%ESI_TEMPORAL Coordinate-optimal time-point Gaussian factors.
[M,~]=size(Y);
K=size(Prior,1);
Cn=diag(noise);
delta=zeros(K,1);
for r=1:K
    delta(r)=sum(diag(sp.Sigma(:,:,r))./noise);
end
Delta=sp.V*diag(delta)*sp.V';
P=Prior\eye(K) + sp.U'*(Cn\sp.U) + Delta;
Cphi=P\eye(K);
Cphi=(Cphi+Cphi')/2;
Phi=Cphi*(sp.U'*(Cn\Y));
end


%% =========================================================================
%% LOCAL MODULE: ESI PRIOR UPDATE
%% =========================================================================
function [PriorNew,diagnostics] = esi_prior_update(Sphi,PriorOld,model,floorValue,T)
% Joint trace/floor M-step. Exact two-coordinate minimizations escape the
% symmetric stationary maximum missed by projected gradient alone.
K=size(Sphi,1);
if strcmp(model,'full')
    [R,D]=eig((Sphi+Sphi')/2);
    [statistics,order]=sort(diag(D),'descend');
    R=R(:,order);
    previous=sort(eig((PriorOld+PriorOld')/2),'descend');
else
    R=eye(K);
    statistics=diag(Sphi);
    previous=diag(PriorOld);
end
% Divide by T: identical minimizer, less dependence on window length.
statistics=statistics/T;
starts=[previous(:),ones(K,1),statistics(:)];
% Deterministic asymmetric starts, including simplex vertices. These remain
% distinct even when Sphi and PriorOld are isotropic.
for index=1:K
    vertex=floorValue*ones(K,1);
    vertex(index)=K-(K-1)*floorValue;
    starts(:,end+1)=vertex; %#ok<AGROW>
end
best=project_floor_simplex(previous,floorValue,K);
bestCost=prior_cost(best,statistics,1);
for index=1:size(starts,2)
    candidate=project_floor_simplex(starts(:,index),floorValue,K);
    candidate=esi_prior_pair_descent(candidate,statistics,floorValue);
    candidateCost=prior_cost(candidate,statistics,1);
    if candidateCost<bestCost
        best=candidate;
        bestCost=candidateCost;
    end
end
PriorNew=R*diag(best)*R';
PriorNew=(PriorNew+PriorNew')/2;
newCost=0.5*(logdet_spd(PriorNew)+trace(PriorNew\(Sphi/T)));
oldCost=0.5*(logdet_spd(PriorOld)+trace(PriorOld\(Sphi/T)));
if newCost>oldCost+1e-12*(1+abs(oldCost))
    PriorNew=PriorOld;
    best=diag(R'*PriorOld*R);
end
gradient=0.5*(1./best-statistics./best.^2);
diagnostics.ProjectedGradient=norm(best-project_floor_simplex(best-gradient,floorValue,K),inf);
diagnostics.PairwiseChecked=true;
diagnostics.GlobalOptimalityCertified=(K<=2);
end

function lambda=esi_prior_pair_descent(lambda,statistics,floorValue)
% For a pair with sum h, the stationary points solve a cubic. Compare ALL
% real feasible roots, both endpoints and the current point. K>2 is a
% multi-start coordinate solver, not a claim of a global nonconvex solution.
K=numel(lambda);
for sweep=1:100
    previous=lambda;
    for first=1:K-1
        for second=first+1:K
            total=lambda(first)+lambda(second);
            if total<=2*floorValue*(1+1e-12), continue; end
            a=statistics(first); b=statistics(second);
            coefficients=[2,-3*total-a+b,total^2+2*a*total,-a*total^2];
            stationary=roots(coefficients);
            valid=abs(imag(stationary))<=1e-9*(1+abs(real(stationary)));
            stationary=real(stationary(valid));
            stationary=stationary(stationary>=floorValue & stationary<=total-floorValue);
            candidates=[lambda(first);floorValue;total-floorValue;stationary(:)];
            costs=0.5*(log(candidates)+a./candidates+ ...
                log(total-candidates)+b./(total-candidates));
            [minimum,index]=min(costs);
            if minimum<costs(1)-1e-14*(1+abs(costs(1)))
                lambda(first)=candidates(index);
                lambda(second)=total-candidates(index);
            end
        end
    end
    if norm(lambda-previous,inf)<1e-9*(1+norm(lambda,inf)), break; end
end
end

function z=project_floor_simplex(x,floorValue,total)
% Project onto z>=floorValue, sum(z)=total.
x=x(:)-floorValue;
m=numel(x); budget=total-m*floorValue;
u=sort(x,'descend');
criterion=u-(cumsum(u)-budget)./(1:m)';
j=find(criterion>0,1,'last');
if isempty(j)
    z=(total/m)*ones(m,1);
else
    theta=(sum(u(1:j))-budget)/j;
    z=max(x-theta,0)+floorValue;
end
end

function J=prior_cost(lambda,s,T)
J=0.5*sum(T*log(lambda)+s./lambda);
end

function v=logdet_spd(A)
R=chol((A+A')/2);
v=2*sum(log(diag(R)));
end


%% =========================================================================
%% LOCAL MODULE: ESI COLLAPSED
%% =========================================================================
function [J,GF,P,Q] = esi_collapsed(F,noise,d,b,needGradient)
%ESI_COLLAPSED Profiled spatial negative ELBO and sensor gradient.
%   J = .5 sum_r [logdet(Cr)-logdet(Cn)-br'*Cn^-1*F*Cr^-1*br].
M=size(F,1); K=numel(d);
I=eye(M); Cn=diag(noise);
logdetCn=sum(log(noise));
J=0;
GF=zeros(M);P=zeros(M);Q=zeros(M);
for r=1:K
    Cr=Cn+d(r)*F;
    R=chol((Cr+Cr')/2); % upper triangular
    z=R\(R'\b(:,r));
    logdetCr=2*sum(log(diag(R)));
    J=J+0.5*(logdetCr-logdetCn-b(:,r)'*(F*z./noise));
    if needGradient
        invCr=R\(R'\I);
        P=P+d(r)*invCr;
        Q=Q+z*z';
        GF=GF+0.5*(d(r)*invCr-z*z');
    end
end
GF=(GF+GF')/2;
end


%% =========================================================================
%% LOCAL MODULE: ESI SPATIAL OPT
%% =========================================================================
function [gamma,scaleWeights,labels,stats] = esi_spatial_opt(Y,Kernels,noise,Phi,Cphi, ...
        gamma,scaleWeights,labels,alphaDir,spatialModel,nSteps,gammaUpdate,penaltyRates,opts,checkInactive)
%ESI_SPATIAL_OPT Collapsed MAP updates of gamma, scaleWeights or hard scale labels.
%   Uses MM (or projected-gradient) amplitudes and exponentiated-gradient simplex
%   steps; discrete labels use exact coordinate enumeration.
[I,S]=size(Kernels);
T=size(Y,2);
[V,D]=eig((Phi*Phi'+T*Cphi));
[d,order]=sort(diag(D),'descend');
V=V(:,order);
b=Y*Phi'*V;
piFloor=1e-8; % numerical simplex floor for stable optimization

stats.Pruned=0; stats.Reactivated=0;
if checkInactive && nSteps>0
    [gamma,scaleWeights,labels,stats.Reactivated]=esi_reactivate( ...
        Kernels,noise,d,b,gamma,scaleWeights,labels,alphaDir,spatialModel,penaltyRates,opts);
end
for sweep=1:nSteps
    [gamma,numberPruned]=esi_prune(Kernels,noise,d,b,gamma,scaleWeights, ...
        labels,spatialModel,penaltyRates,opts);
    stats.Pruned=stats.Pruned+numberPruned;
    if strcmp(gammaUpdate,'theta-mm') && strcmp(spatialModel,'continuous')
        % Direct nonnegative covariance-component MM on theta(i,s)=gamma(i)*scaleWeights(i,s).
        % For uniform Dirichlet, this avoids slow alternating gamma/scaleWeights updates.
        assert(all(alphaDir==1), ...
            'theta-mm requires DirichletAlpha=1; use mm for other values.');
        F=esi_sensor_cov(Kernels,gamma,scaleWeights,labels,spatialModel);
        [J,~,P,Q]=esi_collapsed(F,noise,d,b,true);
        J=J+esi_source_cost(gamma,scaleWeights,labels,penaltyRates,spatialModel);
        theta=bsxfun(@times,gamma,scaleWeights);
        prop=theta;
        for ii=find(gamma>0)'
            for ss=1:S
                ki=Kernels{ii,ss};
                n=max(0,esi_kernel_trace(Q,ki));
                den=max(0,esi_kernel_trace(P,ki))+2*penaltyRates(ii,ss);
                if den>0
                    prop(ii,ss)=theta(ii,ss)*sqrt(n/den);
                end
            end
        end
        if all(isfinite(prop(:)))
            for trial=0:20
                if trial==0, cand=prop;
                else, cand=theta+2^(-trial)*(prop-theta);
                end
                gc=sum(cand,2);
                pc=scaleWeights;
                keep=gc>0;
                pc(keep,:)=bsxfun(@rdivide,cand(keep,:),gc(keep));
                Fc=esi_sensor_cov(Kernels,gc,pc,labels,spatialModel);
                Jc=esi_candidate(Fc,noise,d,b,opts.CandidateSolver)+ ...
                    esi_source_cost(gc,pc,labels,penaltyRates,spatialModel);
                if Jc<=J+1e-10*(1+abs(J))
                    gamma=gc;scaleWeights=pc;break;
                end
            end
        end
        continue;
    end
    if strcmp(spatialModel,'discrete')
        % Compare full penalized cost conditional on all OTHER labels.
        F=esi_sensor_cov(Kernels,gamma,scaleWeights,labels,spatialModel);
        Jbase=esi_candidate(F,noise,d,b,opts.CandidateSolver);
        for i=1:I
            if gamma(i)==0, continue; end
            current=labels(i);
            bestLabel=current;
            bestCost=Jbase+gamma(i)*penaltyRates(i,current);
            withoutI=F-gamma(i)*esi_kernel_matrix(Kernels{i,current});
            cache=[];
            if strcmp(opts.CandidateSolver,'auto') && S>1 && ...
                    any(cellfun(@(kernel) ~isempty(kernel.factor) && ...
                    size(kernel.factor,2)<kernel.dimension, Kernels(i,:)))
                cache=esi_label_cache(withoutI,noise,d,b);
            end
            for s=1:S
                if s==current, continue; end
                if ~isempty(cache) && cache.Valid && ~isempty(Kernels{i,s}.factor) && ...
                        size(Kernels{i,s}.factor,2)<size(F,1)
                    [candidateCost,validUpdate]=esi_label_score(cache,gamma(i),Kernels{i,s});
                    if ~validUpdate
                        Fc=withoutI+gamma(i)*esi_kernel_matrix(Kernels{i,s});
                        candidateCost=esi_candidate((Fc+Fc')/2,noise,d,b,'chol');
                    end
                else
                    Fc=withoutI+gamma(i)*esi_kernel_matrix(Kernels{i,s});
                    candidateCost=esi_candidate((Fc+Fc')/2,noise,d,b,opts.CandidateSolver);
                end
                Jc=candidateCost+ ...
                    gamma(i)*penaltyRates(i,s);
                if Jc < bestCost-1e-10*(1+abs(bestCost))
                    bestCost=Jc;bestLabel=s;
                end
            end
            if bestLabel~=current
                labels(i)=bestLabel;
                F=withoutI+gamma(i)*esi_kernel_matrix(Kernels{i,bestLabel});
                Jbase=bestCost-gamma(i)*penaltyRates(i,bestLabel);
            end
        end
    end

    % Update center amplitudes while holding each center's scale fixed.
    F=esi_sensor_cov(Kernels,gamma,scaleWeights,labels,spatialModel);
    [J,GF,P,Q]=esi_collapsed(F,noise,d,b,true);
    J=J+dirichlet_penalty(scaleWeights,alphaDir,spatialModel)+ ...
        esi_source_cost(gamma,scaleWeights,labels,penaltyRates,spatialModel);
    g=zeros(I,1); numer=zeros(I,1); denom=zeros(I,1);
    for i=find(gamma>0)'
        rate=esi_active_rate(i,scaleWeights,labels,penaltyRates,spatialModel);
        g(i)=esi_center_trace(GF,Kernels,i,scaleWeights,labels,spatialModel)+rate;
        numer(i)=max(0,esi_center_trace(Q,Kernels,i,scaleWeights,labels,spatialModel));
        denom(i)=max(0,esi_center_trace(P,Kernels,i,scaleWeights,labels,spatialModel))+2*rate;
    end
    if strcmp(gammaUpdate,'mm')
        % Majorization-minimization, equivariant to positive kernel scaling.
        gc=gamma;
        eligible=gamma>0 & denom>0;
        gc(eligible)=gamma(eligible).*sqrt( ...
            numer(eligible)./denom(eligible));
        % Exact zeros are permitted; periodic boundary checks can reactivate them.
        Fc=esi_sensor_cov(Kernels,gc,scaleWeights,labels,spatialModel);
        Jc=esi_candidate(Fc,noise,d,b,opts.CandidateSolver)+ ...
            dirichlet_penalty(scaleWeights,alphaDir,spatialModel)+ ...
            esi_source_cost(gc,scaleWeights,labels,penaltyRates,spatialModel);
        if Jc<=J+1e-10*(1+abs(J))
            gamma=gc;
        else
            % Numerical safeguard: backtrack along the candidate direction.
            for t=1:20
                frac=2^(-t);
                proposal=gamma+frac*(gc-gamma);
                Fp=esi_sensor_cov(Kernels,proposal,scaleWeights,labels,spatialModel);
                Jp=esi_candidate(Fp,noise,d,b,opts.CandidateSolver)+ ...
                    dirichlet_penalty(scaleWeights,alphaDir,spatialModel)+ ...
                    esi_source_cost(proposal,scaleWeights,labels,penaltyRates,spatialModel);
                if Jp<=J, gamma=proposal; break; end
            end
        end
    else
        step=max(max(gamma),1e-6)/max(max(abs(g)),1e-12);
        for trial=1:24
            gc=max(0,gamma-step*g);
            Fc=esi_sensor_cov(Kernels,gc,scaleWeights,labels,spatialModel);
            Jc=esi_candidate(Fc,noise,d,b,opts.CandidateSolver)+ ...
                dirichlet_penalty(scaleWeights,alphaDir,spatialModel)+ ...
                esi_source_cost(gc,scaleWeights,labels,penaltyRates,spatialModel);
            if Jc < J-1e-11*(1+abs(J))
                gamma=gc;
                break;
            end
            step=step/2;
        end
    end

    % A single scale has no mixture degree of freedom.
    if strcmp(spatialModel,'discrete') || S==1, continue; end

    % Update scale mixtures with the FULL Dirichlet gradient.
    F=esi_sensor_cov(Kernels,gamma,scaleWeights,labels,spatialModel);
    [J,GF]=esi_collapsed(F,noise,d,b,true);
    J=J+dirichlet_penalty(scaleWeights,alphaDir,spatialModel)+ ...
        esi_source_cost(gamma,scaleWeights,labels,penaltyRates,spatialModel);
    grad=zeros(I,S);
    for i=1:I
        for s=1:S
            grad(i,s)=-(alphaDir(s)-1)/max(scaleWeights(i,s),piFloor);
            if gamma(i)>0
                grad(i,s)=grad(i,s)+gamma(i)*(esi_kernel_trace(GF,Kernels{i,s})+penaltyRates(i,s));
            end
        end
    end
    step=1/max(max(abs(grad(:))),1e-12);
    for trial=1:24
        z=scaleWeights.*exp(max(-50,min(50,-step*grad)));
        z=bsxfun(@rdivide,z,sum(z,2));
        pc=z;
        for row=1:I
            if any(pc(row,:)<piFloor) && any(alphaDir>1)
                pc(row,:)=project_floor_simplex(pc(row,:)',piFloor,1)';
            end
        end
        Fc=esi_sensor_cov(Kernels,gamma,pc,labels,spatialModel);
        Jc=esi_candidate(Fc,noise,d,b,opts.CandidateSolver);
        Jc=Jc+dirichlet_penalty(pc,alphaDir,spatialModel)+ ...
            esi_source_cost(gamma,pc,labels,penaltyRates,spatialModel);
        if Jc < J-1e-11*(1+abs(J))
            scaleWeights=pc;
            break;
        end
        step=step/2;
    end
end
end

function penalty=dirichlet_penalty(scaleWeights,alphaDir,model)
% Only alpha>1 contributes a log(weight); alpha=1 contributes exactly 0,
% even when weight=0 (avoids the undefined floating-point 0*log(0)).
% Dirichlet normalizers, independent of scaleWeights, are added in esi_elbo.
if strcmp(model,'discrete')
    penalty=0;
else
    active=alphaDir>1;
    if ~any(active)
        penalty=0;
    else
        W=scaleWeights(:,active);
        if any(W(:)<=0)
            penalty=Inf; % boundary density vanishes for alpha>1
        else
            penalty=-sum(sum(bsxfun(@times,log(W),alphaDir(active)-1)));
        end
    end
end
end


%% =========================================================================
%% LOCAL MODULE: SOURCE-SPACE VARIANCE PENALTY
%% =========================================================================
function rates=esi_source_rates(patches,Kernels,sp,noise,strength)
[I,S]=size(patches);
rates=zeros(I,S);
if strength==0, return; end
sourceTrace=zeros(I,S); sensitivity=zeros(I,S);
[~,~,P,~]=esi_collapsed(sp.F,noise,sp.d,sp.b,true);
for i=1:I
    for s=1:S
        patch=patches{i,s};
        if patch.unobservable, continue; end
        % Diagonal of patch covariance is 1/norm regardless of rho.
        sourceTrace(i,s)=numel(patch.cols)/patch.norm;
        sensitivity(i,s)=max(0,esi_kernel_trace(P,Kernels{i,s}));
    end
end
positive=sourceTrace>0 & sensitivity>0;
if ~any(positive(:)), return; end
scale=median(sourceTrace(positive));
anchor=median(sensitivity(positive));
rates(positive)=strength*0.5*anchor*(sourceTrace(positive)/scale);
end

function val=esi_source_cost(gamma,scaleWeights,labels,rates,model)
if ~any(rates(:)), val=0; return; end
if strcmp(model,'discrete')
    I=numel(gamma);
    ind=sub2ind(size(rates),(1:I)',labels(:));
    val=sum(gamma(:).*rates(ind));
else
    val=sum(gamma(:).*sum(scaleWeights.*rates,2));
end
end

function val=esi_active_rate(i,scaleWeights,labels,rates,model)
if strcmp(model,'discrete'), val=rates(i,labels(i));
else, val=sum(scaleWeights(i,:).*rates(i,:)); end
end

%% =========================================================================
%% LOCAL MODULE: ESI ELBO
%% =========================================================================
function E = esi_elbo(Y,Phi,Cphi,Prior,noise,sp,scaleWeights,labels,alphaDir,spatialModel)
%ESI_ELBO COMPLETE negative ELBO after q(X) has been optimized.
% Eq. (34): Gaussian likelihood constant + profiled spatial term +
% temporal KL - log p(scale parameters), including prior normalizers.
[M,T]=size(Y); K=size(Phi,1);
[J,~]=esi_collapsed(sp.F,noise,sp.d,sp.b,false);
Sphi=Phi*Phi'+T*Cphi;
R1=chol((Prior+Prior')/2);
R2=chol((Cphi+Cphi')/2);
logdetPrior=2*sum(log(diag(R1)));
logdetCphi=2*sum(log(diag(R2)));
KLphi=0.5*(trace(Prior\Sphi)-T*K+T*logdetPrior-T*logdetCphi);

if strcmp(spatialModel,'continuous')
    % Dirichlet normalizer: log Gamma(sum a) - sum log Gamma(a).
    logDirNorm=gammaln(sum(alphaDir))-sum(gammaln(alphaDir));
    logSpatial=size(scaleWeights,1)*logDirNorm;
    active=alphaDir>1;
    if any(active)
        W=scaleWeights(:,active);
        if any(W(:)<=0)
            error('seal_multiscale_esi:ZeroScaleWeight', ...
                'An exact zero scale weight is invalid when its Dirichlet alpha>1.');
        end
        logSpatial=logSpatial+sum(sum( ...
            bsxfun(@times,log(W),alphaDir(active)-1)));
    end
    % For alpha=1, 0*log(0) means 0 in the Dirichlet log-density.
    % The all-ones prior still has a nonzero density normalizer for S>2.
else
    logSpatial=-numel(labels)*log(size(scaleWeights,2)); % uniform categorical
end
E=0.5*M*T*log(2*pi) + 0.5*T*sum(log(noise)) + ...
  0.5*sum(sum(bsxfun(@rdivide,Y.^2,noise))) + J + KLphi-logSpatial;
assert(isscalar(E) && isreal(E) && isfinite(E), ...
    'seal_multiscale_esi:InvalidELBO','Negative ELBO must be a finite real scalar.');
end


%% =========================================================================
%% LOCAL MODULE: ESI RECONSTRUCT
%% =========================================================================
function [Xbar,Source] = esi_reconstruct(L,patches,gamma,scaleWeights,labels,model,sp,Phi,noise)
%ESI_RECONSTRUCT Rebuild source-space posterior mean after convergence.
%   Xbar(:,r) = C_X*L'*(C_n+d_r*F)^-1*b_r in the rotated basis.
[M,N]=size(L);
[I,S]=size(patches);
CxLt=zeros(N,M);
for i=1:I
    if gamma(i)==0, continue; end
    if strcmp(model,'discrete')
        sel=labels(i);
    else
        sel=1:S;
    end
    for s=sel
        if strcmp(model,'discrete')
            weight=gamma(i);
        else
            weight=gamma(i)*scaleWeights(i,s);
        end
        if weight==0, continue; end
        p=patches{i,s};
        if p.unobservable, continue; end
        cols=p.cols; nd=p.nd;
        B=L(:,cols)';
        B=(1-p.rho)*B;
        for o=1:nd
            inds=o:nd:numel(cols);
            shared=sum(L(:,cols(inds)),2)';
            B(inds,:)=B(inds,:)+p.rho*repmat(shared,numel(inds),1);
        end
        CxLt(cols,:)=CxLt(cols,:)+(weight/p.norm)*B;
    end
end
K=numel(sp.d);
Xrot=zeros(N,K);
Cn=diag(noise);
for r=1:K
    Cr=Cn+sp.d(r)*sp.F;
    Xrot(:,r)=CxLt*(Cr\sp.b(:,r));
end
Xbar=Xrot*sp.V';
Source=Xbar*Phi;
end

function [Y,L,noise,sensor]=esi_sensor_coordinates(Y,L,opts)
% Work in an explicitly chosen orthonormal sensor subspace. Full known
% covariance is whitened inside that subspace before the diagonal solver.
M=size(Y,1);
U=eye(M);
if strcmp(opts.SensorProjection,'average-reference')
    assert(M>=2,'Average reference requires at least two channels.');
    U=zeros(M,M-1);
    for column=1:M-1
        U(1:column,column)=1/sqrt(column*(column+1));
        U(column+1,column)=-column/sqrt(column*(column+1));
    end
elseif norm(sum(L,1))<=1e-12*sqrt(M)*norm(L,'fro') && ...
        norm(sum(Y,1))<=1e-12*sqrt(M)*norm(Y,'fro') && norm(Y,'fro')>0
    warning('seal_multiscale_esi:ReferenceSubspace', ...
        'Y and L appear average referenced. Set SensorProjection=average-reference to remove the null sensor direction.');
end
sensor.Transform=U';
sensor.BackTransform=U;
sensor.LogVolume=0;
sensor.Whitened=false;
Y=U'*Y;
L=U'*L;
noise=[];
if isempty(opts.NoiseCovariance), return; end
covariance=opts.NoiseCovariance;
validateattributes(covariance,{'numeric'}, ...
    {'real','finite','size',[M M]},mfilename,'NoiseCovariance');
covariance=double(covariance);
if norm(covariance-covariance','fro')>1e-10*max(norm(covariance,'fro'),realmin)
    error('seal_multiscale_esi:InvalidNoiseCovariance','NoiseCovariance must be symmetric.');
end
covariance=(covariance+covariance')/2;
scale=max(abs(covariance(:)));
if scale==0 || min(eig(covariance)) < -1e-10*scale
    error('seal_multiscale_esi:InvalidNoiseCovariance','NoiseCovariance must be positive semidefinite.');
end
reduced=U'*covariance*U;
reduced=(reduced+reduced')/2;
% Preserve the diagonal/no-projection path exactly for existing callers.
if strcmp(opts.SensorProjection,'none') && nnz(covariance-diag(diag(covariance)))==0
    noise=diag(covariance);
    if any(noise<=0)
        error('seal_multiscale_esi:InvalidNoiseCovariance','Noise variances must be positive.');
    end
    return;
end
[factor,status]=chol(reduced,'lower');
if status~=0
    error('seal_multiscale_esi:NoiseRank', ...
        'Noise covariance must be positive definite on the retained subspace; additional rank reduction must be supplied externally.');
end
Y=factor\Y;
L=factor\L;
noise=ones(size(Y,1),1);
sensor.Transform=factor\U';
sensor.BackTransform=U*factor;
sensor.LogVolume=sum(log(diag(factor)));
sensor.Whitened=true;
end

function [Phi,sp,info]=esi_check_initialization(Y,Phi,Cphi,sp,noise,opts)
info.Retries=0;
info.Status='Observable';
info.InitialSensorMeanNorm=norm(sp.U,'fro');
info.SensorMeanNorm=info.InitialSensorMeanNorm;
if norm(Y,'fro')==0
    info.Status='ZeroData';
    return;
end
% F*Cn^-1*Y=0 cannot yield a nonzero spatial mean for any temporal start.
% Skip retries only; subsequent VB updates and uncertainty remain unchanged.
sensorDrive=bsxfun(@rdivide,Y,noise);
if norm(sp.F*sensorDrive,'fro') <= ...
        opts.InitTolerance*norm(sp.F,'fro')*norm(sensorDrive,'fro')
    info.Status='NoObservableData';
    return;
end
reference=max(norm(Y,'fro'),realmin);
for retry=0:opts.InitMaxRetries
    if norm(sp.F,'fro')>0 && norm(sp.U,'fro')>opts.InitTolerance*reference
        info.Retries=retry;
        info.SensorMeanNorm=norm(sp.U,'fro');
        return;
    end
    if retry==opts.InitMaxRetries, break; end
    % Perturb ALL rows, including rows populated by the SVD.
    amplitude=max(norm(Phi,'fro')/sqrt(numel(Phi)),1e-3);
    Phi=Phi+0.05*amplitude*randn(size(Phi));
    sp=esi_spatial(Y,Phi,Cphi,sp.F,noise);
end
info.Retries=opts.InitMaxRetries;
info.SensorMeanNorm=norm(sp.U,'fro');
info.Status='UnobservableAfterRetries';
error('seal_multiscale_esi:UnobservableInitialization', ...
    'No observable initial posterior mean after %d retries. Check reference, lead field, data and initial kernels.',opts.InitMaxRetries);
end

function matrix=esi_kernel_matrix(kernel)
if ~isempty(kernel.dense)
    matrix=kernel.dense;
elseif ~isempty(kernel.factor)
    matrix=kernel.factor*kernel.factor';
else
    matrix=zeros(kernel.dimension);
end
end

function value=esi_kernel_trace(G,kernel)
if ~isempty(kernel.dense)
    value=sum(sum(G.*kernel.dense));
elseif ~isempty(kernel.factor)
    product=G*kernel.factor;
    value=sum(sum(kernel.factor.*product));
else
    value=0;
end
end

function value=esi_center_trace(G,Kernels,index,weights,labels,model)
if strcmp(model,'discrete')
    value=esi_kernel_trace(G,Kernels{index,labels(index)});
else
    value=0;
    for scale=find(weights(index,:)>0)
        value=value+weights(index,scale)*esi_kernel_trace(G,Kernels{index,scale});
    end
end
end

function J=esi_candidate(F,noise,d,b,solver)
% Eq. (24): one eigendecomposition per candidate, shared over K modes.
% Cholesky remains an independent reference and numerical fallback.
if strcmp(solver,'chol') || (strcmp(solver,'auto') && numel(d)<=4)
    J=esi_collapsed(F,noise,d,b,false);
    return;
end
inverseStd=1./sqrt(noise);
A=bsxfun(@times,bsxfun(@times,F,inverseStd),inverseStd');
[W,D]=eig((A+A')/2);
eta=diag(D);
if min(eta)<-1e-10*max(1,max(abs(eta)))
    J=esi_collapsed(F,noise,d,b,false);
    return;
end
eta=max(eta,0);
z=W'*bsxfun(@times,b,inverseStd);
product=eta*d(:)';
J=0.5*sum(sum(log1p(product)-bsxfun(@times,z.^2,eta)./(1+product)));
end

function change=esi_relative_change(current,previous)
denominator=max([norm(current,'fro'),norm(previous,'fro'),1e-12]);
change=norm(current-previous,'fro')/denominator;
end

function [gamma,count]=esi_prune(Kernels,noise,d,b,gamma,weights,labels,model,rates,opts)
% Only accept exact removals that do not increase the current objective.
% No positive gamma floor and no permanent exclusion from reactivation.
count=0;
if opts.PruneRelative==0 || ~any(gamma>0), return; end
power=zeros(size(gamma));
for index=find(gamma>0)'
    if strcmp(model,'discrete')
        power(index)=gamma(index)*Kernels{index,labels(index)}.trace;
    else
        for scale=1:size(Kernels,2)
            power(index)=power(index)+gamma(index)*weights(index,scale)*Kernels{index,scale}.trace;
        end
    end
end
candidates=find(gamma>0 & power<=opts.PruneRelative*max(power));
if isempty(candidates), return; end
F=esi_sensor_cov(Kernels,gamma,weights,labels,model);
J=esi_collapsed(F,noise,d,b,false)+esi_source_cost(gamma,weights,labels,rates,model);
for index=candidates'
    proposal=gamma;
    proposal(index)=0;
    Fc=esi_sensor_cov(Kernels,proposal,weights,labels,model);
    Jc=esi_collapsed(Fc,noise,d,b,false)+esi_source_cost(proposal,weights,labels,rates,model);
    if Jc<=J
        gamma=proposal;
        J=Jc;
        count=count+1;
    end
end
end

function [gamma,weights,labels,count]=esi_reactivate( ...
        Kernels,noise,d,b,gamma,weights,labels,alphaDir,model,rates,opts)
% Boundary directional checks. Uniform continuous mixtures also reconsider
% zero theta components at active centers (theta-MM can create those zeros).
count=0;
uniform=all(alphaDir==1);
F=esi_sensor_cov(Kernels,gamma,weights,labels,model);
[J,gradient]=esi_collapsed(F,noise,d,b,true);
J=J+dirichlet_penalty(weights,alphaDir,model)+esi_source_cost(gamma,weights,labels,rates,model);
for index=1:numel(gamma)
    if strcmp(model,'continuous') && uniform
        scales=find(gamma(index)*weights(index,:)==0);
    elseif gamma(index)==0
        scales=1:size(Kernels,2);
    else
        continue;
    end
    if isempty(scales), continue; end
    bestSlope=0; chosen=0; candidateKernel=[];
    if strcmp(model,'continuous') && ~uniform
        candidateKernel=zeros(size(F));
        for scale=1:size(Kernels,2)
            candidateKernel=candidateKernel+weights(index,scale)*esi_kernel_matrix(Kernels{index,scale});
        end
        bestSlope=sum(sum(gradient.*candidateKernel))+sum(weights(index,:).*rates(index,:));
        chosen=1;
    else
        for scale=scales
            slope=esi_kernel_trace(gradient,Kernels{index,scale})+rates(index,scale);
            if slope<bestSlope
                bestSlope=slope;
                chosen=scale;
            end
        end
        if chosen>0, candidateKernel=esi_kernel_matrix(Kernels{index,chosen}); end
    end
    if bestSlope>=0 || chosen==0 || trace(candidateKernel)<=0, continue; end
    step=max(trace(F),1e-6)/trace(candidateKernel)*0.01;
    for trial=1:30
        gc=gamma; wc=weights; lc=labels;
        gc(index)=gamma(index)+step;
        if strcmp(model,'discrete')
            lc(index)=chosen;
        elseif uniform
            theta=gamma(index)*weights(index,:);
            theta(chosen)=theta(chosen)+step;
            wc(index,:)=theta/gc(index);
        end
        Fc=F+step*candidateKernel;
        Jc=esi_candidate(Fc,noise,d,b,opts.CandidateSolver)+ ...
            dirichlet_penalty(wc,alphaDir,model)+esi_source_cost(gc,wc,lc,rates,model);
        if Jc<J-1e-12*(1+abs(J))
            gamma=gc; weights=wc; labels=lc; F=Fc;
            [J,gradient]=esi_collapsed(F,noise,d,b,true);
            J=J+dirichlet_penalty(weights,alphaDir,model)+esi_source_cost(gamma,weights,labels,rates,model);
            count=count+1;
            break;
        end
        step=step/2;
    end
end
end

function cache=esi_label_cache(Fwithout,noise,d,b)
% One shared decomposition per center after removing its current kernel.
% Each new scale is then a positive low-rank update of this common base.
cache.InverseStd=1./sqrt(noise);
A=bsxfun(@times,bsxfun(@times,Fwithout,cache.InverseStd),cache.InverseStd');
[cache.V,D]=eig((A+A')/2);
eta=diag(D);
cache.Valid=min(eta)>=-1e-10*max(1,max(abs(eta)));
eta=max(eta,0);
cache.d=d(:);
cache.z=cache.V'*bsxfun(@times,b,cache.InverseStd);
products=eta*d(:)';
cache.InverseEigenvalues=1./(1+products);
cache.BaseObjective=0.5*sum(sum(log1p(products)- ...
    bsxfun(@times,cache.z.^2,eta).*cache.InverseEigenvalues));
end

function [J,valid]=esi_label_score(cache,gamma,kernel)
% Determinant lemma AND Woodbury quadratic correction. No M x M Cholesky
% per scale. Valid even for d=0 and singular Fwithout.
H=cache.V'*bsxfun(@times,sqrt(gamma)*kernel.factor,cache.InverseStd);
J=cache.BaseObjective;
valid=true;
for mode=1:numel(cache.d)
    weighted=bsxfun(@times,H,cache.InverseEigenvalues(:,mode));
    small=eye(size(H,2))+cache.d(mode)*(H'*weighted);
    [R,status]=chol((small+small')/2);
    if status~=0
        J=NaN;
        valid=false;
        return;
    end
    projected=weighted'*cache.z(:,mode);
    solved=R'\projected;
    J=J+sum(log(diag(R)))-0.5*(solved'*solved);
end
valid=isfinite(J);
end
