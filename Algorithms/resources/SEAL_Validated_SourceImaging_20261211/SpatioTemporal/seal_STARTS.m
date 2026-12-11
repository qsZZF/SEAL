function [Source_Estimate, Parameters] = seal_STARTS(Data, L, sourceSpaceInfo, varargin)
%SEAL_STARTS Solves the ESI problem using the STARTS framework.
%   [Source_Estimate, Parameters] = seal_STARTS(Data, L, sourceSpaceInfo, 'ParameterName', ParameterValue, ...)
%
%   This function implements the STARTS algorithm using an alternating
%   optimization scheme that aligns its structure with SBL algorithms like
%   Block Champagne. It models source activity as a product of spatial
%   weights (W) and temporal basis functions (Phi) and learns all parameters
%   within a Variational Bayes framework.
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints matrix of measured data (B).
%       L (double matrix): Nchannels x Nsources lead field matrix.
%       sourceSpaceInfo (struct): Struct with source space geometry. Required:
%           .VertConn (sparse matrix): Nsources x Nsources vertex connectivity.
%
%   Optional Name-Value Pair Inputs:
%       'NoiseCovariance' (double matrix): Initial noise covariance matrix. Default: [].
%       'InitialTBFs' (matrix): User-provided initial TBFs (K x T). If empty,
%                               TBFs are learned from data. Default: [].
%       'NumTBFs' (integer): Number of initial TBFs to extract from data
%                            via SVD if 'InitialTBFs' is not provided. Default: 4.
%       'MaxIterations' (integer): Maximum number of iterations. Default: 100.
%       'Tolerance' (double): Convergence tolerance for the cost function. Default: 1e-6.
%       'UpdateNoiseCovariance' (0, 1, 2): If 1 (diagonal) or 2(full structre), iteratively updates the
%                                          noise covariance matrix. Default: 1.
%       'NeighborOrder' (integer): Order of neighbors (k) for spatial blocks. Default: 1.
%       'BlockCorrelation' (double): Assumed correlation within a block. Default: 0.99.
%       'NumOrientations' (integer): Number of orientations per source location. Default: 1.
%       'PruneGammas' (double): Threshold for pruning spatial groups. Default: 1e-6.
%       'PruneAlphas' (double): Threshold for pruning temporal components. Default: 0.1.
%
%   Outputs:
%       Source_Estimate (double matrix): Nsources x Ntimepoints estimated source activity.
%       Parameters (struct): A struct containing detailed output:
%           .SpatialWeights_W (matrix): Final spatial weights in the factorized
%                                       source model S = W * Phi. This is not a
%                                       sensor-to-source inverse operator.
%           .TemporalBasisFunctions (matrix): The learned temporal basis Phi.
%           .LearnedGammas (vector): Final active-group spatial precisions.
%           .LearnedAlphas (vector): Final temporal hyperparameters.
%           .LearnedNoiseCovariance (matrix): Final noise covariance.
%           .CostHistory (vector): Full Gaussian ELBO of the active model.
%             Spatial covariances are profiled at the current parameters.
%             Pruning changes the active model; monotonicity across pruning
%             steps is not guaranteed. Older cost histories are not comparable.
%           .InitialSpatialPrecision (scalar): Input-power-calibrated precision scale.
%           .InitialGroupPrecisions (vector): Actual STED3-style perturbed initial precisions.
%           .NoiseFloor (scalar): 1e-8 times the initial mean noise variance.
%           .ActiveGroupIndices (vector): Locations represented by LearnedGammas.
%
%   STED3-style initialization: W starts at one. Spatial group precisions are
%   calibrated from the effective dictionary and initial temporal factors,
%   with a 0.1 percent Gaussian perturbation. Set rng(seed) before the call for
%   reproducible results. Default spatial/temporal pruning is 1e-6 / 0.1.
%   Noise modes 1/2 use current posterior moments, including spatial variance.
%   Mode 0 preserves the supplied noise covariance. No auxiliary sensor
%   sources are appended automatically; callers can supply an augmented model.
%   PruneGammas/PruneAlphas=0 disable pruning; Tolerance=0 runs the full budget.
%
%   Reference: Feng, F., et al. (2025). "STARTS: A self-adapted spatio-temporal
%              framework for automatic E/MEG source imaging". TMI.


%% --- Input Parsing ---
p = inputParser;
p.CaseSensitive = false;

addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'NoiseCovariance', [], @(x) ismatrix(x) && issymmetric(x));
addParameter(p, 'InitialTBFs', [], @(x) ismatrix(x));
addParameter(p, 'NumTBFs', 4, @(x) isscalar(x) && isfinite(x) && x > 0 && x==fix(x));
addParameter(p, 'MaxIterations', 100, @(x) isscalar(x) && isfinite(x) && x > 0 && x==fix(x));
addParameter(p, 'Tolerance', 1e-6, @(x) isscalar(x) && isfinite(x) && x >= 0);
addParameter(p, 'NeighborOrder', 1, @(x) isscalar(x) && isfinite(x) && x >= 0 && x==fix(x));
addParameter(p, 'BlockCorrelation', 0.99, @(x) isscalar(x) && x >= 0 && x < 1);
addParameter(p, 'NumOrientations', 1, @(x) isscalar(x) && ismember(x, [1, 3]));
addParameter(p, 'PruneGammas', 1e-6, @(x) isscalar(x) && x>=0 && x<1);
addParameter(p, 'PruneAlphas', 1e-1, @(x) isscalar(x) && x>=0 && x<1);
addParameter(p, 'UpdateNoiseCovariance', 1, @(x) ismember(x, [0,1,2]));

parse(p, Data, L, sourceSpaceInfo, varargin{:});

Parameters.OptionsPassed = p.Results;
maxIter = Parameters.OptionsPassed.MaxIterations;
epsilon = Parameters.OptionsPassed.Tolerance;
updateCn = Parameters.OptionsPassed.UpdateNoiseCovariance;
Knb = Parameters.OptionsPassed.NeighborOrder;
Rcorr = Parameters.OptionsPassed.BlockCorrelation;
nd = Parameters.OptionsPassed.NumOrientations;
Cnoise = Parameters.OptionsPassed.NoiseCovariance;
Phi = Parameters.OptionsPassed.InitialTBFs;
numTBFs = Parameters.OptionsPassed.NumTBFs;
prune_gamma_thr = Parameters.OptionsPassed.PruneGammas;
prune_alpha_thr = Parameters.OptionsPassed.PruneAlphas;

%% --- Initialization ---
[Nchannels, Nsources_total] = size(L);
Ntimepoints = size(Data, 2);
nSources_loc = Nsources_total / nd;
validateattributes(Data,{'numeric'},{'real','finite','2d','nonempty'});
validateattributes(L,{'numeric'},{'real','finite','2d','nonempty'});
if size(Data,1)~=Nchannels || mod(Nsources_total,nd)~=0 || ...
        ~isequal(size(sourceSpaceInfo.VertConn),[nSources_loc,nSources_loc])
    error('seal_STARTS:DimensionMismatch','Data, leadfield, orientations and adjacency dimensions must agree.');
end
dataEnergy=sum(Data(:).^2);

if isempty(Cnoise)
    if dataEnergy==0
        error('seal_STARTS:ZeroDataNeedsNoise','Zero data requires an explicit positive noise covariance.');
    end
    Cnoise = 1e-4 * trace(Data*Data'/Ntimepoints) * eye(Nchannels);
end
validateattributes(Cnoise,{'numeric'},{'real','finite','size',[Nchannels Nchannels]});
[~,noiseStatus]=chol(Cnoise);
if noiseStatus~=0
    error('seal_STARTS:InvalidNoiseCovariance','Noise covariance must be positive definite in the retained sensor space.');
end
noiseFloor=max(realmin,1e-8*trace(Cnoise)/Nchannels);

if ~isempty(Phi) && size(Phi, 2) ~= Ntimepoints
    error('seal_STARTS:InitialTBFsDimMismatch', ...
        'InitialTBFs must have the same number of columns as Data time points.');
end

if isempty(Phi)
    [~, ~, tD] = svd(Data, 'econ');
    Phi = tD(:, 1:min(numTBFs, size(tD, 2)))';
    numTBFs = size(Phi, 1);
else
    numTBFs = size(Phi, 1);
end
numW = numTBFs;
validateattributes(Phi,{'numeric'},{'real','finite','2d','nonempty'});
if ~any(Phi(:))
    error('seal_STARTS:InvalidTBFs','Initial temporal factors must have nonzero energy.');
end

MM = sourceSpaceInfo.VertConn;
if Knb == 0
    MM = sparse(nSources_loc,nSources_loc);
else
    MM = MM^Knb;
end


LF = L;
M = MM + speye(size(MM));
naSource = nSources_loc;


% Construct Spatial Grouping Matrix G
group_sizes_full = full(sum(M > 0, 2));
G = sparse(naSource, sum(group_sizes_full));
group_indices = cell(naSource, 1);
start_idx = 1;
for i = 1:naSource
    group_indices{i} = start_idx : (start_idx + group_sizes_full(i) - 1);
    start_idx = start_idx + group_sizes_full(i);
    tidx = find(M(i,:) > 0);
    if group_sizes_full(i) == 1
        G(tidx, group_indices{i}) = 1;
    else
        tempBlk = Rcorr*ones(group_sizes_full(i)) + eye(group_sizes_full(i))*(1-Rcorr);
        [U, S_eig] = eig(tempBlk);
        G(tidx, group_indices{i}) = U * sqrt(S_eig);
    end
end
if nd > 1
    G = kron(G, speye(nd));
    group_sizes_full = group_sizes_full * nd;
end
% Initialize active sets
active_sources_mask = true(naSource, 1);
group_sizes_active = group_sizes_full;
active_group_cols = 1:sum(group_sizes_full);
% Initialize hyperparameters
dictionary = LF * G;
if ~any(dictionary(:))
    error('seal_STARTS:ZeroLeadfield','The effective leadfield is identically zero.');
end
if dataEnergy==0, dataEnergy=Ntimepoints*trace(Cnoise); end
initialPrecision=sum(dictionary(:).^2)*sum(Phi(:).^2)/dataEnergy;
if ~isfinite(initialPrecision) || initialPrecision<=0
    error('seal_STARTS:InvalidInitialPrecision','Input power is outside the supported numerical range.');
end
Cgamma = initialPrecision * (ones(naSource,1) + 1e-3*randn(naSource,1));
Parameters.InitialGroupPrecisions=Cgamma;
activeGroupIndices=(1:naSource)';
alpha = ones(numW, 1);      % Temporal hyperparameters
C_phi = eye(numW)*1e-6;
W = ones(sum(group_sizes_full), numW);
%% --- Main Iterative Loop ---
cost = -inf;
costlist = zeros(1,maxIter);
fprintf('Running STARTS algorithm...\n');

for iter = 1:maxIter
    % --- Pruning Step ---
    if iter > 1
        % Prune temporal basis functions based on alpha
        new_tbfs_mask = 1./alpha > (max(1./alpha) * prune_alpha_thr);
        if ~all(new_tbfs_mask) && sum(new_tbfs_mask) > 0
            Phi = Phi(new_tbfs_mask, :);
            alpha = alpha(new_tbfs_mask);
            numW = size(Phi, 1);
            C_phi = C_phi(new_tbfs_mask, new_tbfs_mask);
            W = W(:,new_tbfs_mask);
        end

        % Prune spatial groups based on Cgamma
        new_sources_mask = 1./Cgamma > (max(1./Cgamma) * prune_gamma_thr);
        if ~all(new_sources_mask) && sum(new_sources_mask) > 0
            active_sources_mask = new_sources_mask;
            activeGroupIndices=activeGroupIndices(new_sources_mask);
            Cgamma = Cgamma(active_sources_mask);
            group_sizes_active = group_sizes_active(active_sources_mask);
            group_indices = group_indices(active_sources_mask);
            active_group_cols = cell2mat(group_indices');
            if nd > 1
                active_group_cols = nd * (repmat(active_group_cols, nd, 1)-1) + repmat((1:nd)', 1, length(active_group_cols));
                active_group_cols = active_group_cols(:);
            end

        end
    end

    % Rebuild effective leadfield for active sources

    W = W(active_group_cols,:);
    LFG = dictionary(:, active_group_cols);


    % --- Spatial Update Step (for W) ---
    gamma = repelem(Cgamma, group_sizes_active);
    gamma = gamma(:); % repelem returns a row when only one spatial group remains.
    FAF = LFG .* repmat(1./gamma',Nchannels,1) * LFG';
    diagCk = zeros(numW,1);
    for k = 1:numW
        tIdx = setdiff(1:numW,k);
        E_PhiPhiT_k = Phi(k,:) * Phi(k,:)' + Ntimepoints*C_phi(k,k);
        C_wk = FAF + Cnoise / E_PhiPhiT_k;
        Residual_k = Data * Phi(k,:).' - LFG * sum(W(:,tIdx).*repmat(Phi(k,:)*Phi(tIdx,:).'+Ntimepoints*C_phi(k,tIdx),size(LFG,2),1),2);
        W(:,k) =  repmat(1./gamma,1,Nchannels) .* LFG.' / C_wk * Residual_k / E_PhiPhiT_k;
        sensorCovariance = FAF - FAF / C_wk * FAF;
        diagCk(k) = trace(Cnoise \ sensorCovariance);
    end   

    % --- Temporal Update Step (for Phi) ---
    LW = LFG * W;
    CR = LW.' / Cnoise * LW;
    C_phi = (CR + diag(alpha + diagCk)) \ eye(numW);
    C_phi = (C_phi+C_phi')/2;
    Phi = C_phi * LW.'/ Cnoise * Data;  
    
    % --- M-Step: Update Spatial Hyperparameters Cgamma ---
    % Only the diagonal of LFG' / C_wk * LFG is needed by each group.
    spatial_sensitivity = zeros(size(LFG,2),1);
    for k = 1:numW
        E_PhiPhiT_k = Phi(k,:) * Phi(k,:)' + Ntimepoints*C_phi(k,k);
        C_wk = FAF + Cnoise / E_PhiPhiT_k;
        spatial_sensitivity = spatial_sensitivity + ...
            sum((LFG' / C_wk) .* LFG.', 2);
    end
    for i = 1:sum(active_sources_mask)
        if i == 1
            cols = 1:sum(group_sizes_active(i)) ;
        else
            cols = sum(group_sizes_active(1:i-1)) + 1 : sum(group_sizes_active(1:i));
        end
        mu = sum(spatial_sensitivity(cols));
        meanEnergy=sum(sum(W(cols,:).^2));
        if meanEnergy>0
            if mu<=0
                error('seal_STARTS:InvalidSensitivity','Observable posterior energy requires positive sensitivity.');
            end
            Cgamma(i) = sqrt(mu) / sqrt(meanEnergy);
        else
            % Finite posterior-moment update for zero means/unobservable groups.
            varianceEnergy=sum(max(numW./gamma(cols)-spatial_sensitivity(cols)./gamma(cols).^2,0));
            Cgamma(i)=numel(cols)*numW/(meanEnergy+varianceEnergy);
        end
    end
    if any(~isfinite(Cgamma) | Cgamma<=0)
        error('seal_STARTS:InvalidPrecision','Spatial precision update left the finite positive range.');
    end
    % --- M-Step: Update Temporal Hyperparameters alpha ---
    E_PhiPhiT_diag = diag(Phi * Phi') + Ntimepoints * diag(C_phi);
    alpha = Ntimepoints ./ E_PhiPhiT_diag;
    
    % The MM step profiles q(W)'s covariance at the new Phi/gamma. Refresh it
    % before using its moments in the noise M-step; keep the W means fixed.
    gamma=repelem(Cgamma,group_sizes_active);gamma=gamma(:);
    FAF=(LFG.*(1./gamma'))*LFG';
    temporalEnergy=sum(Phi.^2,2)+Ntimepoints*diag(C_phi);
    Residual = Data - LW * Phi;
    expectedResidual=Residual*Residual'+Ntimepoints*LW*C_phi*LW';
    if updateCn~=0
        for k=1:numW
            C_wk=FAF+Cnoise/temporalEnergy(k);
            sensorCovariance=FAF-FAF/C_wk*FAF;
            expectedResidual=expectedResidual+temporalEnergy(k)*sensorCovariance;
        end
        expectedResidual=(expectedResidual+expectedResidual')/2;
    end
    if updateCn == 1
        Cnoise=diag(max(noiseFloor,diag(expectedResidual)/Ntimepoints));
    elseif updateCn == 2
        [noiseVectors,noiseValues]=eig(expectedResidual/Ntimepoints);
        Cnoise=noiseVectors*diag(max(real(diag(noiseValues)),noiseFloor))*noiseVectors';
        Cnoise=(Cnoise+Cnoise')/2;
    end

    % Full active-model Gaussian ELBO, profiling q(W)'s covariances again
    % at the updated noise. alpha=T/diag(E[Phi*Phi']) makes its trace term TK.
    logdetNoise=chol_logdet(Cnoise);
    spatialLogdet=0;
    for k = 1:numW
        spatialLogdet=spatialLogdet+chol_logdet(Cnoise+temporalEnergy(k)*FAF)-logdetNoise;
    end
    spatialMeanPenalty=sum(sum(W.^2.*gamma));
    temporalTrace=trace(C_phi*(LW'/Cnoise*LW));
    cost_old = cost;
    residual_energy=sum(sum((Cnoise\Residual).*Residual));
    cost=-0.5*(residual_energy+spatialMeanPenalty+spatialLogdet+ ...
        Ntimepoints*(temporalTrace-sum(log(alpha))-chol_logdet(C_phi)+ ...
        logdetNoise+Nchannels*log(2*pi)));
    if ~isfinite(cost) || ~isreal(cost)
        error('seal_STARTS:InvalidELBO','The Gaussian ELBO must be finite and real.');
    end
    costlist(iter)=cost;
    
    if mod(iter,10) == 0
    fprintf('  Iter %d: Cost ~ %.4f, Change = %.6f\n', iter, cost, abs((cost - cost_old) / cost));
    end
    % ----- Recover W -----
    temp = zeros(sum(group_sizes_full), numW);
    temp(active_group_cols,:) = W;
    W = temp; 
    clear temp
    
    if abs((cost - cost_old) / cost) < epsilon && iter > 1
        fprintf('Convergence reached.\n');
        break;
    end
end


%% --- Final Outputs ---

SpatialWeights_W = G * W;

Source_Estimate = SpatialWeights_W * Phi;

Parameters.SpatialWeights_W = SpatialWeights_W;
Parameters.TemporalBasisFunctions = Phi;
Parameters.LearnedGammas = Cgamma;
Parameters.LearnedAlphas = alpha;
Parameters.LearnedNoiseCovariance = Cnoise;
Parameters.CostHistory = costlist(1:iter);
Parameters.NumIterationsPerformed = iter;
Parameters.InitialSpatialPrecision=initialPrecision;
Parameters.NoiseFloor=noiseFloor;
Parameters.ActiveGroupIndices=activeGroupIndices;
Parameters.ObjectiveType='Profiled mean-field Gaussian ELBO';

end

function logDet = chol_logdet(A)
% Calculates the log-determinant of a symmetric positive definite matrix
% using Cholesky factorization to avoid underflow/overflow.
    R = chol((A+A')/2);
    logDet = 2 * sum(log(diag(R)));
end
