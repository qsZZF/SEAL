function [S_final, Param_dMAP] = seal_dMAP(X, L, G_adj, varargin)
%SEAL_DMAP Dynamic MAP source imaging with diagonal covariance projection.
%   [S, Param] = seal_dMAP(X, L, G_adj, Name, Value, ...) uses the sparse
%   graph dynamics and sensor-domain innovations of the dMAP-EM model. It
%   projects source covariances to their diagonals to fit large source spaces.
%   InitialSourceCovDiag seeds the process variance in caller units, sets
%   the fixed inverse-gamma scale, and initializes the time-zero variance
%   at ten times that seed. The prior shape is 2. NumOrientations ties the
%   process variances within each location. max_iter counts Q updates.
%   FinalSourceCovDiag is the final process variance. The returned source,
%   FinalSmoothedCovDiag and last log posterior all use that Q.
%
%   Reference: Lamus et al., NeuroImage 63 (2012), equations 18 and 21–28.

[nChannels, nTimes] = size(X);
nSource = size(L,2);
p = inputParser;
addRequired(p,'X',@(v)isnumeric(v)&&ismatrix(v));
addRequired(p,'L',@(v)isnumeric(v)&&ismatrix(v));
addRequired(p,'G_adj',@(v)issparse(v)&&ismatrix(v));
addParameter(p,'NoiseCovariance',eye(nChannels),@ismatrix);
addParameter(p,'InitialSourceCovDiag',1e-3*ones(nSource,1),@isvector);
addParameter(p,'NumOrientations',1,@positiveInteger);
addParameter(p,'lambda_F',0.95,@finiteScalar);
addParameter(p,'alpha_F',0.51,@finiteScalar);
addParameter(p,'max_iter',15,@positiveInteger);
addParameter(p,'tol',1e-5,@(v)finiteScalar(v)&&v>=0);
parse(p,X,L,G_adj,varargin{:});
opts = p.Results;

validateattributes(X,{'numeric'},{'real','finite','nonempty'});
validateattributes(L,{'numeric'},{'real','finite','nonempty'});
nd = opts.NumOrientations;
nLocations = nSource/nd;
if size(L,1)~=nChannels || mod(nSource,nd)~=0 || ~isequal(size(G_adj),[nLocations,nLocations])
    error('seal_dMAP:DimensionMismatch','Data, lead field, orientations and adjacency dimensions must agree.');
end
validateattributes(opts.InitialSourceCovDiag,{'numeric'},{'real','finite','positive','numel',nSource});
validateattributes(opts.NoiseCovariance,{'numeric'},{'real','finite','size',[nChannels nChannels]});
X = double(X);
L = double(L);
R = double(opts.NoiseCovariance);
noiseTolerance = nChannels*eps(norm(R,'fro'));
if norm(R-R','fro')>noiseTolerance
    error('seal_dMAP:InvalidNoiseCovariance','Noise covariance must be symmetric positive semidefinite.');
end
R = (R+R')/2;
if any(eig(R)<-noiseTolerance)
    error('seal_dMAP:InvalidNoiseCovariance','Noise covariance must be symmetric positive semidefinite.');
end

F = buildFeedback(G_adj,opts.lambda_F,opts.alpha_F);
if nd>1, F = kron(F,speye(nd)); end
model = struct('F',F,'squareF',F.^2,'absF',abs(F),'identity',speye(nSource));
model.columnSums = full(sum(model.absF,1))';

initial = repelem(mean(reshape(double(opts.InitialSourceCovDiag),nd,[]),1)',nd);
initialState = 10*initial;
if any(~isfinite(initialState))
    error('seal_dMAP:InvalidInitialCovariance','Time-zero covariance exceeds the numeric range.');
end
priorShape = 2;
priorScale = initial;
theta = initial;
moments = expectation(X,L,R,model,initialState,theta);
history = zeros(opts.max_iter,1);
converged = false;

for iter = 1:opts.max_iter
    % Eq. 26 uses all T transitions, including x_0 -> x_1. Pool the
    % orientation moments before updating their shared variance.
    pooled = repelem(mean(reshape(moments.transitionSum,nd,[]),1)',nd);
    theta = (pooled + 2*priorScale)/(nTimes+2*(priorShape+1));
    if any(~isfinite(theta) | theta<=0)
        error('seal_dMAP:InvalidProcessCovariance','The process variance must be finite and positive.');
    end

    % Reuse this E-step for the next update and for the returned estimate.
    moments = expectation(X,L,R,model,initialState,theta);
    priorRatio = theta./priorScale;
    history(iter) = moments.logLikelihood - (priorShape+1)*sum(log(priorRatio)) - sum(1./priorRatio);
    if ~isfinite(history(iter))
        error('seal_dMAP:NonfiniteObjective','The Gaussian log posterior is not finite.');
    end
    fprintf('dMAP iteration %d: log posterior %.6g\n',iter,history(iter));
    if iter>1
        relativeChange = abs(history(iter)-history(iter-1))/max(1,abs(history(iter-1)));
        if relativeChange<opts.tol
            converged = true;
            break;
        end
    end
end

S_final = moments.source;
Param_dMAP.FinalSourceCovDiag = theta;
Param_dMAP.LogPosteriorHistory = history(1:iter);
Param_dMAP.FinalSmoothedCovDiag = moments.smoothedVariance;
Param_dMAP.FinalTransitionErrorSum = moments.transitionSum;
Param_dMAP.FinalLogLikelihood = moments.logLikelihood;
Param_dMAP.MinSmoothedVariance = min(moments.smoothedVariance,[],'all');
Param_dMAP.MinTransitionVariance = moments.minimumTransitionVariance;
Param_dMAP.MinimumBackwardScale = moments.minimumBackwardScale;
Param_dMAP.BackwardModel = 'Schur-bounded diagonal fixed-interval Gaussian approximation';
Param_dMAP.Converged = converged;
if converged
    Param_dMAP.TerminationReason = 'relative_log_posterior';
else
    Param_dMAP.TerminationReason = 'iteration_budget';
end
end

function result = expectation(X,L,R,model,initialState,theta)
[nChannels,nTimes] = size(X);
nSource = size(L,2);
F = model.F;
means = zeros(nSource,nTimes+1);
filtered = zeros(nSource,nTimes+1);
predicted = zeros(nSource,nTimes);
filtered(:,1) = initialState;
logLikelihood = 0;
for t = 1:nTimes
    pPred = model.squareF*filtered(:,t)+theta;
    meanPrediction = F*means(:,t);
    sqrtVariance = sqrt(pPred);
    weightedLead = L.*sqrtVariance';
    [factor,status] = chol(weightedLead*weightedLead'+R,'lower');
    if status~=0
        error('seal_dMAP:InnovationNotPositiveDefinite','Innovation covariance must be positive definite.');
    end
    standardizedLead = factor\weightedLead;
    innovation = factor\(X(:,t)-L*meanPrediction);
    means(:,t+1) = meanPrediction + sqrtVariance.*(standardizedLead'*innovation);
    posteriorFraction = covarianceDifference(ones(nSource,1),sum(standardizedLead.^2,1)');
    filtered(:,t+1) = pPred.*posteriorFraction;
    predicted(:,t) = pPred;
    logLikelihood = logLikelihood - 0.5*(nChannels*log(2*pi)+2*sum(log(diag(factor)))+sum(innovation.^2));
end

source = zeros(nSource,nTimes);
variances = zeros(nSource,nTimes);
transitionSum = zeros(nSource,1);
nextMean = means(:,end);
nextVariance = filtered(:,end);
minimumBackwardScale = 1;
minimumTransitionVariance = inf;
for t = nTimes:-1:1
    source(:,t) = nextMean;
    variances(:,t) = nextVariance;
    pFilt = filtered(:,t);
    pPred = predicted(:,t);

    % Keep the projected two-time covariance positive semidefinite. The
    % absolute row sums bound F*diag(pFilt)*F' by diag(max(pPred,rowBound)).
    rowBound = model.absF*(pFilt.*model.columnSums);
    scale = sqrt(pPred./max(pPred,rowBound));
    minimumBackwardScale = min(minimumBackwardScale,min(scale));
    J = spdiags(pFilt,0,nSource,nSource)*F'*spdiags(scale./pPred,0,nSource,nSource);
    Jsquare = J.^2;
    previousMean = means(:,t)+J*(nextMean-F*means(:,t));
    conditionalVariance = covarianceDifference(pFilt,Jsquare*pPred);
    previousVariance = conditionalVariance+Jsquare*nextVariance;

    % Eq. 18 contracts the lag covariance D_next*J' with F. The same
    % covariance can be evaluated as F*C*F' + (I-F*J)*D_next*(I-F*J)'.
    FJ = F*J;
    conditionalTransition = covarianceDifference(model.squareF*pFilt,(FJ.^2)*pPred);
    delta = nextMean-F*previousMean;
    transitionVariance = conditionalTransition+((model.identity-FJ).^2)*nextVariance;
    transitionSum = transitionSum + delta.^2 + transitionVariance;
    minimumTransitionVariance = min(minimumTransitionVariance,min(transitionVariance));
    nextMean = previousMean;
    nextVariance = previousVariance;
end
result = struct('source',source,'smoothedVariance',variances,'transitionSum',transitionSum, ...
    'logLikelihood',logLikelihood,'minimumBackwardScale',minimumBackwardScale, ...
    'minimumTransitionVariance',minimumTransitionVariance);
end

function variance = covarianceDifference(a,b)
variance = a-b;
roundoff = 256*eps(1).*max(abs(a),abs(b));
if any(~isfinite(variance) | variance < -roundoff)
    error('seal_dMAP:InvalidConditionalCovariance','Conditional covariance has an invalid diagonal.');
end
variance = max(variance,0);
end

function F = buildFeedback(graph,lambda,alpha)
n = size(graph,1);
graph = spones(graph);
graph = graph-spdiags(diag(graph),0,n,n);
degree = full(sum(graph,2));
neighborWeight = lambda*(1-alpha)./max(degree,1);
F = lambda*alpha*speye(n)+spdiags(neighborWeight,0,n,n)*graph;
end

function tf = finiteScalar(value)
tf = isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
end

function tf = positiveInteger(value)
tf = finiteScalar(value) && value>=1 && value==fix(value);
end
