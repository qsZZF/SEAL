function [Source_Estimate, Parameters] = seal_FASTIRES(Data, L, sourceSpaceInfo, varargin)
%SEAL_FASTIRES Solves the ESI problem using the FAST-IRES algorithm.
% min alpha*||W_1 J||_1 + ||W_2 VJ||_1
%   s.t. trace[(b-LJA)'Cnoise^{-1}(b-LJA)]<= beta^2, A is temporal basis
%   function, J is spatial coefficients
%   [Source_Estimate, Parameters] = seal_FASTIRES(Data, L, sourceSpaceInfo, 'ParameterName', ParameterValue, ...)
%
%   Implements the FAST-IRES algorithm (modified from the code by Sohrabpour et al., 2017)
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints matrix of measured data.
%       L (double matrix): Nchannels x Nsources lead field matrix.
%       sourceSpaceInfo (struct): Struct with source space geometry. Required:
%           .EdgeOperator (sparse matrix): Nedges x Nsources_loc edge operator (V).
%
%   Optional Name-Value Pair Inputs:
%       'NoiseCovariance' (double matrix): Initial noise covariance matrix. Default: [].
%       'InitialTBFs' (matrix): Initial temporal basis functions (K x T). Default: [].
%       'NumTBFs' (integer): Explicit SVD rank if supplied. Omitted default 4
%                           expands only when required for noise-constraint feasibility.
%       'Alpha' (double or vector): Regularization parameter(s) for source sparsity. Default: 0.08.
%       'Lambda' (double): Fixed ADMM penalty in original coefficient units.
%                         Empty uses residual balancing in normalized coordinates.
%       'BettaTilda' (double): Squared whitened residual bound. Default: 99%% chi-square bound.
%       'Epsilon' (double): Reweighting stabilization parameter. Default: 1e-3.
%       'MaxIterations' (integer): Maximum weight revisions. Default: 10.
%       'MaxInnerIterationsX'/'MaxInnerIterationsY': Legacy work limits (20 each).
%                         Their product caps exact ADMM steps per outer block,
%                         and MaxIterations times that product caps total
%                         steps per alpha. Unused work carries to later blocks.
%       'MaxInnerIterationsProj' (integer): Maximum iterations for projection step. Default: 20.
%       'NumOrientations' (integer): Number of dipole orientations (1 or 3). Default: 3.
%       'Tolerance' (double): Relative tolerance for weight changes and ADMM
%                             residuals (inner tolerance capped at 1e-4).
%
%   Outputs:
%       Source_Estimate (double matrix): Nsources x Ntimepoints estimated source activity.
%       Parameters (struct): Contains:
%           .InverseOperator (matrix): Spatial mapping matrix.
%           .EdgeEstimate (matrix): Edge coefficients V*InverseOperator.
%           .LearnedAlpha (vector): Final regularization parameters.
%           .LearnedBettaTilda (double): Final noise power constraint.
%           .LearnedLambda (double): Initial ADMM penalty in coefficient units.
%           .FinalAdmmPenalty (vector): Last penalty for each alpha.
%           .CostHistory (vector): Cost function values per iteration.
%           .NumIterationsPerformed (integer): Weight revisions for the last alpha.
%           .ReweightingUpdates (vector): Accepted weight updates per alpha.
%
%   Reference: Sohrabpour et al., "Noninvasive Electromagnetic Source Imaging of Spatio-temporally Distributed Epileptogenic Brain Sources", 2020.
%   Solves the author's fixed-weight objective with a two-block ADMM split.
%   A work block can continue the previous weights when their solve is
%   incomplete. Only a converged fixed-weight solve can propose new weights.

%% --- Input Parsing ---
p = inputParser;
p.CaseSensitive = false;
p.KeepUnmatched = true;
addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'NoiseCovariance', [], @(x) ismatrix(x) && issymmetric(x));
addParameter(p, 'InitialTBFs', [], @(x) ismatrix(x));
addParameter(p, 'NumTBFs', 4, @positiveInteger);
addParameter(p, 'Alpha', 0.08, @(x) isvector(x) && all(x > 0));
addParameter(p, 'Lambda', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'BettaTilda', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(p, 'Epsilon', 1e-3, @(x) isscalar(x) && x > 0);
addParameter(p, 'MaxIterations', 10, @positiveInteger);
addParameter(p, 'MaxInnerIterationsX', 20, @positiveInteger);
addParameter(p, 'MaxInnerIterationsY', 20, @positiveInteger);
addParameter(p, 'MaxInnerIterationsProj', 20, @positiveInteger);
addParameter(p, 'NumOrientations', 3, @(x) isscalar(x) && ismember(x, [1, 3]));
addParameter(p, 'Tolerance', 1e-4, @(x) isscalar(x) && x > 0);

try
    parse(p, Data, L, sourceSpaceInfo, varargin{:});
catch ME
    disp('Error parsing inputs for seal_FASTIRES:');
    rethrow(ME);
end

Parameters.OptionsPassed = p.Results;
automaticRank=isempty(p.Results.InitialTBFs)&&ismember('NumTBFs',p.UsingDefaults);
maxIter = Parameters.OptionsPassed.MaxIterations;
numItX = Parameters.OptionsPassed.MaxInnerIterationsX;
numItY = Parameters.OptionsPassed.MaxInnerIterationsY;
numItProj = Parameters.OptionsPassed.MaxInnerIterationsProj;
epsilon = Parameters.OptionsPassed.Tolerance;
nd = Parameters.OptionsPassed.NumOrientations;
alpha = Parameters.OptionsPassed.Alpha;
lambda = Parameters.OptionsPassed.Lambda;
betta_tilda = Parameters.OptionsPassed.BettaTilda;
eps_reweight = Parameters.OptionsPassed.Epsilon;
Cnoise = Parameters.OptionsPassed.NoiseCovariance;
Phi = Parameters.OptionsPassed.InitialTBFs;
numTBFs = Parameters.OptionsPassed.NumTBFs;

%% --- Initialization ---
[nSensor, nSources_total] = size(L);
nSamp = size(Data, 2);
nSources_loc = nSources_total / nd;
validateattributes(Data,{'numeric'},{'real','finite','2d','nonempty'});
validateattributes(L,{'numeric'},{'real','finite','2d','nonempty'});
if size(Data,1)~=nSensor,error('seal_FASTIRES:DimensionMismatch','Data and leadfield rows must agree.');end

if mod(nSources_total, nd) ~= 0
    error('Lead field columns (%d) must be divisible by NumOrientations (%d).', nSources_total, nd);
end

% Initialize noise covariance
if isempty(Cnoise)
    % Robust diagonal noise estimate from MAD
    sigma_hat = median(abs(Data - median(Data,2)), 2) / 0.6745;
    referenceScale=max(sigma_hat);
    if referenceScale==0,referenceScale=max(abs(Data(:)));end
    if referenceScale==0,referenceScale=1;end % Noise scale is unidentified for exactly zero data.
    sigma_hat = max(sigma_hat, referenceScale*sqrt(eps));
    Cnoise = diag(max(sigma_hat.^2,realmin));
end

validateattributes(Cnoise,{'numeric'},{'real','finite','size',[nSensor nSensor]});
Cnoise = (Cnoise + Cnoise') / 2;
[noiseFactor,noiseStatus]=chol(Cnoise,'lower');
if noiseStatus~=0
    error('seal_FASTIRES:NoiseCovarianceNotPositiveDefinite', ...
        'Noise covariance must be positive definite; retain its valid noise subspace before calling FAST-IRES.');
end
Sigma_inv_half = noiseFactor\eye(nSensor);

% Compute normalized data and lead field
Data_norm = Sigma_inv_half * Data;
L_norm = Sigma_inv_half * L;
if isempty(betta_tilda),betta_tilda=chi2inv(0.99,nSensor*nSamp);end
roundoffAmplitude=64*eps(max(norm(Data_norm,'fro'),sqrt(betta_tilda)));
feasibilityTolerance=2*sqrt(betta_tilda)*roundoffAmplitude+roundoffAmplitude^2;
[U,spectrum,~]=svd(L_norm,'econ');singularValues=diag(spectrum);
observable=singularValues>max(size(L_norm))*eps(max(singularValues));
Uobservable=U(:,observable);
sensorReachable=Uobservable*(Uobservable'*Data_norm);
if isempty(Phi)
    [~,~,tD]=svd(Data_norm,'econ');
    requestedRank=min(numTBFs,size(tD,2));numTBFs=requestedRank;
    Phi=tD(:,1:numTBFs)';
    while automaticRank&&numTBFs<size(tD,2)&& ...
            norm(Data_norm-(sensorReachable*Phi')*Phi,'fro')^2>betta_tilda+feasibilityTolerance
        numTBFs=numTBFs+1;Phi=tD(:,1:numTBFs)';
    end
else
    validateattributes(Phi,{'numeric'},{'real','finite','2d','nonempty'});
    if size(Phi,2)~=nSamp,error('seal_FASTIRES:TemporalBasisShape','Temporal bases must have one column per sample.');end
    requestedRank=size(Phi,1);numTBFs=requestedRank;
end
[temporalRotation,temporalSpectrum,temporalBasis]=svd(Phi,'econ');
temporalSingularValues=diag(temporalSpectrum)';
temporalKeep=temporalSingularValues>max(size(Phi))*eps(max(temporalSingularValues));
temporalRotation=temporalRotation(:,temporalKeep);temporalBasis=temporalBasis(:,temporalKeep);
temporalSingularValues=temporalSingularValues(temporalKeep);
temporalInverse=(temporalBasis./temporalSingularValues)*temporalRotation';
minimumResidual=norm(Data_norm-(sensorReachable*temporalBasis)*temporalBasis','fro')^2;
if minimumResidual>betta_tilda+feasibilityTolerance
    error('seal_FASTIRES:InfeasibleConstraint', ...
        'Temporal/sensor subspaces leave residual energy %.6g, above allowance %.6g (K=%d). Increase explicit TBF rank or review the noise model.', ...
        minimumResidual,betta_tilda,numTBFs);
end
Parameters.EffectiveNumTBFs=numTBFs;
Parameters.AutomaticTBFExpansion=automaticRank&&numTBFs>requestedRank;
Parameters.MinimumResidualEnergy=minimumResidual;
Parameters.EffectiveTemporalRank=numel(temporalSingularValues);
projectionAllowance=max(betta_tilda-minimumResidual,0);
Parameters.AbsoluteConstraintTolerance=1e-7*betta_tilda+feasibilityTolerance;
Parameters.NoiseBoundBelowRoundoff=feasibilityTolerance>=betta_tilda;

% Edge operator
V = sourceSpaceInfo.EdgeOperator;
if nd>1&&size(V,2)==nSources_loc,V=kron(V,speye(nd));end
if size(V, 2) ~= nSources_total
    error('EdgeOperator must have %d columns for %d source locations.', nSources_loc, nSources_loc);
end
nEdges = size(V, 1);
if mod(nEdges,nd)~=0,error('seal_FASTIRES:EdgeOrientationShape','Edge rows must form orientation groups.');end

% X is projected in the metric of [I; V]. Factor once, and use the SVD of
% L/R to re-use the small joint lead-field/temporal spectrum projection.
V = sparse(V);
[metricFactor,metricStatus,perm] = chol(speye(nSources_total)+V'*V,'vector');
assert(metricStatus==0,'seal_FASTIRES:InvalidEdgeMetric','Cannot factor the edge metric.');
solveMetric = @(rhs) solvePermutedMetric(rhs,metricFactor,perm);
% An ill-conditioned metric can reorder singular values. Keep the sensor
% subspace already used for the feasibility calculation.
metricGain = (Uobservable'*L_norm(:,perm))/metricFactor;
[sensorRotation,metricS,~] = svd(metricGain,'econ');
metricU = Uobservable*sensorRotation;
metricValues = diag(metricS).^2;
gainForward = metricU'*L_norm;
gainBack = solveMetric(gainForward');
dataProjected = metricU'*Data_norm*temporalBasis;
project = @(x) projectCoefficients(x,gainForward,gainBack,metricValues, ...
    dataProjected,temporalSingularValues,temporalRotation, ...
    projectionAllowance,numItProj);

zeroOptimal = norm(Data_norm,'fro')^2<=betta_tilda;
start = zeros(nSources_total,numTBFs);
coefficientScale = 1;
if ~zeroOptimal
    start = project(start);
    coefficientScale = norm(start,'fro')/sqrt(numel(start));
    if coefficientScale==0 && minimumResidual>betta_tilda
        error('seal_FASTIRES:InfeasibleConstraint','The residual bound is below the fixed observable-space residual.');
    end
    assert(isfinite(coefficientScale)&&coefficientScale>0,'seal_FASTIRES:InvalidScale','Cannot scale the feasible coefficient iterate.');
end
% Preserve the original column weighting of the initial weighted problem.
gainScale = norm(L_norm,'fro')^2/nSensor;
ridge = L_norm' * pinv(L_norm*L_norm' + gainScale*eye(nSensor)) * (Data_norm*temporalInverse);
initialColumnWeights = columnWeights(ridge./(norms(L_norm)' + 1e-20));
adaptPenalty = isempty(lambda);
if adaptPenalty,lambda = 1/coefficientScale;end
penalty = lambda*coefficientScale;
start = start/coefficientScale;
projectScaled = @(x) project(coefficientScale*x)/coefficientScale;

%% Fixed-weight solves and reweighting
numAlpha = numel(alpha);
Source_Estimate = cell(1,numAlpha);
Parameters.InverseOperator = cell(1,numAlpha);
Parameters.EdgeEstimate = cell(1,numAlpha);
Parameters.CostHistory = cell(1,numAlpha);
Parameters.AdmmHistory = cell(1,numAlpha);
Parameters.TerminationReason = cell(numAlpha,1);
counts = zeros(numAlpha,1);
numericFields = {'ResidualEnergy','ResidualEnergyRatio','NumIterationsPerAlpha','AdmmIterations', ...
    'ReweightingUpdates','DampedWeightUpdates','ConvergedWeightBlocks','FinalAdmmPenalty', ...
    'PrimalResidualRatio','DualResidualRatio','SourceWeightRelativeChange','EdgeWeightRelativeChange', ...
    'AlphaRelativeChange','XStepIterations','XStepBudgetHits','AdmmBudgetHits','NumAdmmWorkBlocks'};
for field = numericFields,Parameters.(field{1}) = counts;end
logicalFields = {'ConstraintSatisfied','OuterConverged','InnerConverged','AdmmConverged','XStepConverged'};
for field = logicalFields,Parameters.(field{1}) = false(numAlpha,1);end
Parameters.ObjectiveType = 'Weighted source and edge L1 on the whitened noise ellipsoid';
Parameters.ConvergenceScope = 'Fixed-weight ADMM consensus and stationarity plus undamped reweighting fixed point';
Parameters.CoefficientScale = coefficientScale;
Parameters.AdmmWorkLimitPerBlock = numItX*numItY;
Parameters.AdmmWorkLimit = maxIter*Parameters.AdmmWorkLimitPerBlock;
Parameters.AdmmRelativeTolerance = min(epsilon,1e-4);
Parameters.AdmmHistoryColumns = {'weight_revision','projection_steps','primal_ratio','dual_ratio', ...
    'rho','penalty_updates','accelerations','source_weight_change','edge_weight_change','column_weight_change'};

for i_alpha = 1:numAlpha
    [x,info] = runReweighting(start,V,initialColumnWeights,alpha(i_alpha),nd, ...
        eps_reweight,epsilon,maxIter,Parameters.AdmmWorkLimitPerBlock,solveMetric, ...
        projectScaled,penalty,adaptPenalty,zeroOptimal);
    history = info.history;
    last = history(end,:);
    Parameters.AdmmHistory{i_alpha} = history;
    Parameters.CostHistory{i_alpha} = info.cost*coefficientScale;
    Parameters.ReweightingUpdates(i_alpha) = info.weightUpdates;
    Parameters.DampedWeightUpdates(i_alpha) = info.dampedUpdates;
    Parameters.ConvergedWeightBlocks(i_alpha) = info.convergedBlocks;
    Parameters.OuterConverged(i_alpha) = info.outerConverged;
    Parameters.InnerConverged(i_alpha) = info.innerConverged;
    Parameters.AdmmConverged(i_alpha) = info.innerConverged;
    Parameters.XStepConverged(i_alpha) = true;
    Parameters.XStepIterations(i_alpha) = double(~zeroOptimal);
    Parameters.AdmmBudgetHits(i_alpha) = info.budgetHits;
    Parameters.AdmmIterations(i_alpha) = sum(history(:,2));
    Parameters.NumAdmmWorkBlocks(i_alpha) = size(history,1);
    Parameters.NumIterationsPerAlpha(i_alpha) = last(1);
    Parameters.FinalAdmmPenalty(i_alpha) = last(5)/coefficientScale;
    Parameters.PrimalResidualRatio(i_alpha) = last(3);
    Parameters.DualResidualRatio(i_alpha) = last(4);
    Parameters.SourceWeightRelativeChange(i_alpha) = last(8);
    Parameters.EdgeWeightRelativeChange(i_alpha) = last(9);
    Parameters.AlphaRelativeChange(i_alpha) = last(10);
    Parameters.TerminationReason{i_alpha} = info.reason;
    x = x*coefficientScale;
    residualEnergy=norm(Data_norm-L_norm*x*Phi,'fro')^2;
    Parameters.ResidualEnergy(i_alpha)=residualEnergy;
    Parameters.ResidualEnergyRatio(i_alpha)=residualEnergy/betta_tilda;
    Parameters.ConstraintSatisfied(i_alpha)=residualEnergy<=betta_tilda+Parameters.AbsoluteConstraintTolerance;
    if ~Parameters.ConstraintSatisfied(i_alpha)
        error('seal_FASTIRES:ProjectionResidual','Returned iterate violates its residual bound.');
    end
    Source_Estimate{i_alpha} = x * Phi;
    Parameters.InverseOperator{i_alpha} = x;
    Parameters.EdgeEstimate{i_alpha} = V*x;
end

Parameters.LearnedAlpha = alpha(:);
if numAlpha==1
    Source_Estimate = Source_Estimate{1};
    Parameters.InverseOperator = Parameters.InverseOperator{1};
    Parameters.EdgeEstimate = Parameters.EdgeEstimate{1};
end
Parameters.LearnedBettaTilda = betta_tilda;
Parameters.LearnedLambda = lambda;
Parameters.LearnedNoiseCovariance = Cnoise;
Parameters.TemporalBasisFunctions = Phi;
Parameters.NumIterationsPerformed = Parameters.NumIterationsPerAlpha(end);
Parameters.Converged=Parameters.OuterConverged&Parameters.InnerConverged;
end

function [x,info] = runReweighting(start,V,column,alpha,nd,weightEps,tol,maxRevisions,maxSteps,solveMetric,project,rho,adaptPenalty,zeroOptimal)
% In the worst case there is a full block and a final partial block for
% each revision. Total projection work is capped separately below.
info = struct('history',zeros(2*maxRevisions,10),'cost',zeros(1,2*maxRevisions),'weightUpdates',0, ...
    'convergedBlocks',0,'dampedUpdates',0,'budgetHits',0,'innerConverged',false,'outerConverged',false);
if zeroOptimal
    x = start;
    info.history = [1 0 0 0 rho 0 0 0 0 0];
    info.cost = 0;
    info.innerConverged = true;
    info.outerConverged = true;
    info.reason = 'zero_optimal';
    return;
end
sourceWeights = ones(size(start));
edgeWeights = ones(size(V,1),size(start,2));
sourcePenalty = alpha*(sourceWeights.*column);
state = struct('point',[start;V*start],'penalty',rho);
previousColumnDelta = zeros(size(column));
remaining = maxRevisions*maxSteps;
block = 0;
edgeNorm = norm(V,inf);
while remaining>0
    block = block+1;
    [state,x,admm] = seal_fastires_admm(state,V,sourcePenalty,edgeWeights, ...
        solveMetric,project,min(maxSteps,remaining),min(tol,1e-4),adaptPenalty);
    remaining = remaining-admm.iterations;
    edges = V*x;
    info.cost(block) = sum(sourcePenalty.*abs(x),'all')+sum(edgeWeights.*abs(edges),'all');
    weightSource = x;
    weightEdges = edges;
    if admm.converged
        % The copies have exact sparsity and agree with x and V*x up to
        % the measured consensus tolerance. Reweighting a near-zero tail
        % in the feasible iterate would amplify it by up to 1/epsilon.
        weightSource = admm.sourceCopy;
        weightEdges = admm.edgeCopy;
    end
    sourceScale = max(abs(weightSource),[],'all');
    targetSource = groupWeights(weightSource,nd,weightEps,sourceScale);
    targetEdge = groupWeights(weightEdges,nd,weightEps,edgeNorm*sourceScale);
    targetColumn = columnWeights(weightSource);
    delta = targetColumn-column;
    changes = [relativeChange(sourceWeights,targetSource),relativeChange(edgeWeights,targetEdge), ...
        relativeChange(column,targetColumn)];
    info.history(block,:) = [info.weightUpdates+1 admm.iterations admm.primalRatio admm.dualRatio ...
        state.penalty admm.penaltyUpdates admm.accelerations changes];
    info.innerConverged = admm.converged;
    if ~admm.converged
        % Resume the same weighted problem. A feasible x alone is not
        % sufficient evidence for changing its objective.
        info.budgetHits = info.budgetHits+1;
        continue;
    end
    info.convergedBlocks = info.convergedBlocks+1;
    if all(changes<=tol)
        info.outerConverged = true;
        break;
    end
    if info.weightUpdates+1==maxRevisions || remaining==0,break;end
    if dot(delta,previousColumnDelta)<-.5*norm(delta)*norm(previousColumnDelta)
        % Damping only a reversal preserves the undamped fixed point and
        % avoids the two-cycle of the author column feedback.
        targetColumn = column + .5*delta;
        info.dampedUpdates = info.dampedUpdates+1;
    end
    previousColumnDelta = delta;
    newSourcePenalty = alpha*(targetSource.*targetColumn);
    n = size(start,1);
    sourceDual = clipDual(state.penalty*state.point(1:n,:),min(sourcePenalty,newSourcePenalty));
    edgeDual = clipDual(state.penalty*state.point(n+1:end,:),min(edgeWeights,targetEdge));
    state.point = [x+sourceDual/state.penalty;edges+edgeDual/state.penalty];
    sourcePenalty = newSourcePenalty;
    sourceWeights = targetSource;
    edgeWeights = targetEdge;
    column = targetColumn;
    info.weightUpdates = info.weightUpdates+1;
end
info.history = info.history(1:block,:);
info.cost = info.cost(1:block);
if info.outerConverged
    info.reason = 'converged';
elseif info.innerConverged && info.weightUpdates+1==maxRevisions
    info.reason = 'reweighting_iteration_budget';
else
    info.reason = 'admm_work_budget';
end
end

function clipped = clipDual(dual,limit)
clipped = max(-limit,min(dual,limit));
end

function value = relativeChange(from,to)
value = norm(to-from,'fro')/max(norm(from,'fro'),realmin);
end

function weights = columnWeights(x)
amplitude = sum(abs(x),1);
weights = amplitude/max(max(amplitude),realmin);
end

function weights = groupWeights(x,nd,epsilon,referenceScale)
if isempty(x),weights = x;return;end
amplitude = reshape(vecnorm(reshape(x,nd,[]),2,1),size(x,1)/nd,size(x,2));
% A column that is zero to arithmetic precision has uniform group weights.
amplitude = max(amplitude,max(realmin,64*eps(referenceScale)));
weights = repelem(1./(amplitude./max(amplitude,[],1)+epsilon),nd,1);
end

function x = solvePermutedMetric(rhs,R,perm)
x = zeros(size(rhs));
x(perm,:) = R\(R'\rhs(perm,:));
end

function x = projectCoefficients(x,front,back,d,data,temporalValues,temporalRotation,allowance,maxIterations)
residual = data - (front*x*temporalRotation).*temporalValues;
coordinates = projectionCoordinates(allowance,residual,d,temporalValues,maxIterations)*temporalRotation';
x = x + back*coordinates;
end

function correction = projectionCoordinates(allowance,residual,d,temporalValues,maxIterations)
% Euclidean projection after applying the square root of the graph metric.
if isempty(d)
    correction = zeros(size(residual));
    return;
end
if allowance==0
    % At zero slack the observable residual must be zero (lambda -> Inf).
    correction = (residual./d)./temporalValues;
    return;
end
jointSpectrum=d.*(temporalValues.^2);shape=size(jointSpectrum);
a=residual(:).^2;d=jointSpectrum(:);
if ~all(isfinite(a))||~isfinite(sum(a))
    error('seal_FASTIRES:NonfiniteProjection','Projection residual energy is not finite.');
end
if sum(a)<=allowance,correction=zeros(size(residual));return;end
% Solve in t=log(1+lambda*dmax). Positive bracketing excludes all negative
% poles; the logarithmic scale handles disparate leadfield singular values.
dmax=max(d);scaled=d/dmax;
logBound=max(0,0.5*(log(sum(a))-log(allowance)))-log(min(scaled));
upper=max(logBound,0)+log1p(exp(-abs(logBound)));
upper=upper+1; % A strict feasible upper bracket, without iterative searching.
fun=@(t)projectionEnergy(t,a,scaled)-allowance;
stopAtBudget=@(~,values,state)strcmp(state,'iter')&&values.iteration>=maxIterations;
options=optimset('OutputFcn',stopAtBudget,'Display','off','TolX',1e-12);
[t,value,exitflag]=fzero(fun,[0 upper],options);
if exitflag<=0 && abs(value)>1e-8*max(allowance,realmin)
    error('seal_FASTIRES:ProjectionNotConverged', ...
        'Positive projection solve stopped (exitflag=%d, budget=%d, relative energy error=%.3g).', ...
        exitflag,maxIterations,abs(value)/max(allowance,realmin));
end
t=t+8*eps(max(t,1));
weights=reshape(-expm1(-t)./(dmax*((1-scaled)*exp(-t)+scaled)),shape).*temporalValues;
correction = weights.*residual;
end

function energy=projectionEnergy(t,a,d)
left=log1p(-d);right=t+log(d);
logDenominator=max(left,right)+log1p(exp(-abs(left-right)));
energy=sum(a.*exp(-2*logDenominator));
end

function n = norms(X)
% Compute vector norms for each dipole orientation
    n = sqrt(sum(X.^2, 1));
end

function valid=positiveInteger(value)
valid=isnumeric(value)&&isscalar(value)&&isreal(value)&&isfinite(value)&&value>=1&&value==fix(value);
end
