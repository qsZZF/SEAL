function [Source_Estimate, Parameters] = seal_uSTAR(Data, L, sourceSpaceInfo, varargin)
%SEAL_USTAR Solves the ESI problem using the u-STAR or STAR framework.
%   [Source_Estimate, Parameters] = seal_uSTAR(Data, L, sourceSpaceInfo, 'ParameterName', ParameterValue, ...)
%
%   This function implements the u-STAR framework. It has two modes:
%   1. STAR Mode (Default): If no microstate maps are provided, it runs the
%      core STAR algorithm, which models source activity as S = W*Phi + E,
%      where W are spatial weights, Phi are temporal basis functions (TBFs),
%      and E is a residual source component. All parameters are learned via
%      a Variational Bayes scheme.
%   2. u-STAR Mode: If microstate maps are provided, the data is first
%      segmented into microstate periods. The STAR algorithm is then applied
%      to each segment independently, allowing the TBFs to adapt to the
%      dynamics of each microstate.
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints matrix of measured data (B).
%       L (double matrix): Nchannels x Nsources lead field matrix.
%       sourceSpaceInfo (struct): Struct with source space geometry. Required:
%           .VertConn (sparse matrix): Nsources x Nsources adjacent matrix.
%           .VertLoc (optional): if LAURA prior is used.
%
%   Optional Name-Value Pair Inputs:
%       'MicrostateMaps' (matrix): Nchannels x Nmaps matrix of microstate topographies.
%                                  Providing this enables u-STAR mode. Default: [].
%       'MicrostateOptions' (struct): Options for microstate segmentation, passed
%                                     to the 'seal_microsmooth' function.
%                                     e.g., .minTime=5, .polarity=0. Default: struct().
%       'InitialTBFs' (matrix): User-provided initial TBFs (K x T). If empty,
%                               TBFs are learned from data. Default: [].
%       'NumTBFs' (integer): Number of TBFs to extract from data via SVD
%                            if 'InitialTBFs' is not provided. Default: 4.
%       'MaxIterations' (integer): Maximum iterations for the core STAR algorithm. Default: 50.
%       'Tolerance' (double): Convergence tolerance for the cost function. Default: 1e-6.
%       'RunAlgorithm' (string): Algorithm type, 'STAR'/'sSTARTS'. Default:'STAR'.
%       'PriorType' (string): Prior type, 'Laplacian'/'LAURA'. Default:'Laplacian'.
%       'NumOrientations' (integer): Orientations per location (nd). Default: 1.
%       'CwkRegularization' (double): Relative diagonal loading applied to
%                                     C_wk/C_e before linear solves. Default: 1e-10.
%   Outputs:
%       Source_Estimate (double matrix): Nsources x Ntimepoints estimated source activity.
%       Parameters (struct): A struct containing detailed output:
%           .AlgorithmMode ('STAR' or 'u-STAR')
%           .SegmentResults (cell array): Contains detailed results for each
%                                         segment in u-STAR mode.
%           .FinalW (matrix): Spatial weights (for STAR mode).
%           .FinalPhi (matrix): Temporal basis functions (for STAR mode).
%           .FinalE (matrix): Residual source component (for STAR mode).
%           .CostHistory (vector): Finite free-energy history, or a terminal
%                                  NaN when numerical evaluation fails.
%           .Converged (logical): True only after a finite tolerance test.
%           .NumIterationsPerformed (integer): Number of attempted VB updates.
%           .NumericalStatus (char): Reason for convergence or termination.
%
%   Reference: Feng et al. (2022). "u-STAR: a novel framework for
%              spatio-temporal E/MEG source imaging optimized by microstates".


%% --- Input Parsing ---
p = inputParser;
p.CaseSensitive = false;
p.KeepUnmatched = true;

addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'MicrostateMaps', [], @ismatrix);
addParameter(p, 'MicrostateOptions', struct('minTime', 5, 'polarity', 0), @isstruct);
addParameter(p, 'InitialTBFs', [], @ismatrix);
addParameter(p, 'NumTBFs', 4, @(x) isscalar(x) && x > 0);
addParameter(p, 'MaxIterations', 50, @(x) isscalar(x) && x > 0);
addParameter(p, 'Tolerance', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'RunAlgorithm', 'STAR', @(x) isstring(x) || ischar(x));
addParameter(p, 'PriorType', 'Laplacian', @(x) isstring(x) || ischar(x));
addParameter(p, 'NumOrientations', 1, @isscalar);
addParameter(p, 'CwkRegularization', 1e-10, @(x) isscalar(x) && x >= 0);

try
    parse(p, Data, L, sourceSpaceInfo, varargin{:});
catch ME
    disp('Error parsing inputs for seal_uSTAR:');
    rethrow(ME);
end

Parameters.OptionsPassed = p.Results;
RunAlgorithm = p.Results.RunAlgorithm;
PriorType = p.Results.PriorType;
MSmap = p.Results.MicrostateMaps;
nd = p.Results.NumOrientations;

if strcmpi(PriorType,'LAURA') 
    fprintf('Construct local regressive prior.\n');
    VertConn = sourceSpaceInfo.VertConn; VertLoc = sourceSpaceInfo.Vertices;
    Nsources_locations = size(VertConn,1);
    dist_mat = inf(size(VertConn));
    for iter = 1:Nsources_locations
        t_dist = sqrt(sum((repmat(VertLoc(iter,:),Nsources_locations,1) - VertLoc).^2,2));
        dist_mat(VertConn(:,iter),iter) = t_dist(VertConn(:,iter));
    end
    D_min = min(min(dist_mat));
    dist_mat = dist_mat./sqrt(D_min);
    dist_mat = -dist_mat.^(-2);
    dist_mat(isinf(dist_mat)) = 0;
    dist_mat = dist_mat + diag((9 ./ sum(dist_mat<0,2)).*sum(-dist_mat,2));
    M_prior = sparse(dist_mat);
else
    % Construct spatial prior matrix M from VertConn (Graph Laplacian)
    fprintf('Construct Graph Laplacian prior.\n');
    VertConn = sourceSpaceInfo.VertConn;
    M_prior = spdiags(sum(VertConn, 2), 0, size(VertConn,1), size(VertConn,2)) - 0.9 * VertConn;
end

% Expand the Spatial Prior to handle 3D multi-oriented dipoles
if nd > 1
    M_prior = kron(M_prior, speye(nd));
end

if isempty(MSmap)
    %% --- STAR Mode ---
    [~,~,Dic] = svd(Data, 'econ');
    Phi = Dic(:, 1:min(p.Results.NumTBFs, size(Dic,2)))';
    opts = p.Results;
    opts.InitialTBFs = Phi;
    
    % Call the core STAR algorithm
    if strcmpi(RunAlgorithm, 'sSTARTS')
        Parameters.AlgorithmMode = 'sSTARTS';
        fprintf('No microstate maps provided. Running sSTARTS mode (nd=%d).\n', nd);
        [Source_Estimate, star_params] = run_paper_sSTARTS( ...
            L, Data, sourceSpaceInfo, opts);
        Parameters.FinalE = star_params.E;
    else
        Parameters.AlgorithmMode = 'STAR';
        fprintf('No microstate maps provided. Running in STAR mode (nd=%d).\n', nd);
        [Source_Estimate, star_params] = run_STAR(L, Data, M_prior, opts);
        Parameters.FinalE = star_params.E;
    end
        
    Parameters.FinalW = star_params.W;
    Parameters.FinalPhi = star_params.Phi;
    Parameters.CostHistory = star_params.CostHistory;
    Parameters.Converged = star_params.Converged;
    Parameters.NumIterationsPerformed = ...
        star_params.NumIterationsPerformed;
    Parameters.NumericalStatus = star_params.NumericalStatus;
    Parameters.RelativeChange = star_params.RelativeChange;
    
else
    %% --- u-STAR Mode ---
    Parameters.AlgorithmMode = 'u-STAR';
    fprintf('Microstate maps provided. Running in u-STAR mode (nd=%d).\n', nd);  
    
    [~, nSamp] = size(Data);
    Source_Estimate = zeros(size(L, 2), nSamp);
    
    % 1. Segment data using microstate maps
    mslabel = seal_microsmooth(Data, MSmap, p.Results.MicrostateOptions);
    
    % 2. Find segment boundaries
    tmark = [true, diff(mslabel) ~= 0];
    segment_boundaries = [find(tmark), nSamp + 1];
    
    Parameters.SegmentResults = cell(length(segment_boundaries) - 1, 1);
    segmentCostHistories = cell(length(segment_boundaries) - 1, 1);
    segmentConverged = false(length(segment_boundaries) - 1, 1);
    segmentIterations = zeros(length(segment_boundaries) - 1, 1);
    segmentStatuses = cell(length(segment_boundaries) - 1, 1);
    fprintf('Found %d microstate segments. Processing each segment...\n', length(segment_boundaries) - 1);
    
    % 3. Process each segment
    for i_seg = 1:length(segment_boundaries) - 1
        start_idx = segment_boundaries(i_seg);
        end_idx = segment_boundaries(i_seg+1) - 1;
        segment_data = Data(:, start_idx:end_idx);
        
        fprintf('  Processing segment %d (samples %d to %d)...\n', i_seg, start_idx, end_idx);
        
        % Automatically determine TBFs for this segment
        [~,~,Dic] = svd(segment_data, 'econ');
        segment_phi = Dic(:, 1:min(p.Results.NumTBFs, size(Dic,2)))';
        
        segment_opts = p.Results;
        segment_opts.InitialTBFs = segment_phi; % Override with segment-specific TBFs

        if strcmpi(RunAlgorithm, 'sSTARTS')
            [S_seg, seg_params] = run_paper_sSTARTS( ...
                L, segment_data, sourceSpaceInfo, segment_opts);
        else
            [S_seg, seg_params] = run_STAR(L, segment_data, M_prior, segment_opts);
        end       
        Source_Estimate(:, start_idx:end_idx) = S_seg;
        Parameters.SegmentResults{i_seg} = seg_params;
        segmentCostHistories{i_seg} = ...
            reshape(seg_params.CostHistory, 1, []);
        segmentConverged(i_seg) = ...
            valid_convergence_flag(seg_params.Converged);
        segmentIterations(i_seg) = ...
            double(seg_params.NumIterationsPerformed);
        segmentStatuses{i_seg} = char(seg_params.NumericalStatus);
    end

    Parameters.SegmentCostHistories = segmentCostHistories;
    if isempty(segmentCostHistories)
        Parameters.CostHistory = [];
    else
        Parameters.CostHistory = [segmentCostHistories{:}];
    end
    Parameters.NumIterationsPerformed = sum(segmentIterations);
    Parameters.Converged = ...
        ~isempty(segmentConverged) && all(segmentConverged);
    if Parameters.Converged
        Parameters.NumericalStatus = 'converged';
    elseif any(cellfun(@(value) ...
            contains(value, 'nonfinite') || ...
            contains(value, 'non_spd'), segmentStatuses))
        Parameters.NumericalStatus = ...
            'one_or_more_segments_nonfinite';
    else
        Parameters.NumericalStatus = ...
            'one_or_more_segments_nonconverged';
    end
    
    % 4. Apply final smoothing filter
    Source_Estimate = fir_smooth(1/3*ones(1,3), Source_Estimate);
    fprintf('Finished processing all segments.\n');
end

end

function [S, par] = run_paper_sSTARTS(L, B, sourceSpaceInfo, opts)
% Route the historical uSTAR option through the standalone paper implementation.
    [S, result] = seal_sSTARTS(B, L, sourceSpaceInfo, ...
        'InitialTBFs', opts.InitialTBFs, ...
        'NumTBFs', opts.NumTBFs, ...
        'MaxIterations', opts.MaxIterations, ...
        'Tolerance', opts.Tolerance, ...
        'NumOrientations', opts.NumOrientations, ...
        'CwkRegularization', opts.CwkRegularization, ...
        'Verbose', true);

    par.W = result.SpatialWeights_W;
    par.Phi = result.TemporalBasisFunctions;
    par.E = result.EstimatedNoise;
    par.cost = result.CostHistory;
    par.CostHistory = result.CostHistory;
    par.Converged = valid_convergence_flag(result.Converged);
    par.NumIterationsPerformed = ...
        double(result.NumIterationsPerformed);
    par.RelativeChange = result.RelativeChange;
    if any(~isfinite(result.CostHistory))
        par.NumericalStatus = 'nonfinite_cost';
    elseif par.Converged
        par.NumericalStatus = 'converged';
    elseif result.NumIterationsPerformed >= opts.MaxIterations
        par.NumericalStatus = 'maximum_iterations_reached';
    else
        par.NumericalStatus = 'stopped_without_convergence';
    end
    par.sSTARTSParameters = result;
end

%% --- Core STAR Algorithm Implementation ---
function [S, par] = run_STAR(L, B, M, opts)
% Refactored implementation of STAR.m with Multi-Orientation (Group Sparsity) Support

[nSensor, nSource] = size(L);
nSamp = size(B, 2);

% Initialize parameters from opts
Phi = opts.InitialTBFs;
maxIter = opts.MaxIterations;
epsilon = opts.Tolerance;
nd = opts.NumOrientations;
cwkReg = opts.CwkRegularization;

if isempty(Phi)
    [~,~,tD] = svd(B, 'econ');
    Phi = tD(:, 1:min(opts.NumTBFs, size(tD,2)))';
end

C_noise = eye(nSensor);
F = L / M; % L * inv(M)
numW = size(Phi, 1);
W = zeros(nSource, numW);
W_t = W;
C_w = cell(numW, 1);
C_phi = eye(numW) * 1e-6;

lambda = ones(nSource, 1);
gamma = ones(nSource, 1);
alpha = ones(numW, 1);

diagCk = zeros(numW, 1);
E = zeros(nSource, nSamp);
active_dipole_indices = 1:nSource;
prune = [1e-6, 1e-1];
costlist = [];
converged = false;
relativeChange = inf;
numericalStatus = 'maximum_iterations_reached';
numIterationsPerformed = 0;

for iter = 1:maxIter
    numIterationsPerformed = iter;
    if ~all_finite_numeric( ...
            Phi, W, W_t, C_phi, alpha, gamma, ...
            lambda, C_noise, E, F) || ...
            any(alpha <= 0) || any(gamma <= 0) || ...
            any(lambda <= 0)
        costlist(end + 1) = NaN; %#ok<AGROW>
        numericalStatus = 'nonfinite_internal_state';
        break;
    end

    % Pruning steps (Group Structure safely preserved due to grouped gammas)
    active_tbfs = 1./alpha > (max(1./alpha) * prune(2));
    if ~all(active_tbfs) && any(active_tbfs)
        Phi = Phi(active_tbfs, :);
        W = W(:, active_tbfs); W_t = W_t(:, active_tbfs); C_w = C_w(active_tbfs);
        C_phi = C_phi(active_tbfs, active_tbfs); alpha = alpha(active_tbfs);
        diagCk = diagCk(active_tbfs); numW = size(Phi, 1);
    end
    
    active_sources = 1./gamma(active_dipole_indices) > (max(1./gamma(active_dipole_indices)) * prune(1));
    if ~all(active_sources) && any(active_sources)
        active_dipole_indices = active_dipole_indices(active_sources);
    end
    
    % E-Step: Update Spatial Weights W
    FAF = F .* repmat(1./gamma', nSensor, 1) * F.';
    for k = 1:numW
        tIdx = setdiff(1:numW, k);
        x = (Phi(k,:)*Phi(k,:).') + nSamp * C_phi(k,k);
        C_wk = stabilize_spd(FAF + C_noise / x, cwkReg);
        r_k = (B - L*E) * Phi(k,:).' - L * sum(W(:,tIdx) .* repmat(Phi(k,:)*Phi(tIdx,:).' + nSamp*C_phi(k,tIdx), nSource, 1), 2);
        WeightedFT = repmat(1./gamma, 1, nSensor) .* F.';
        WeightedFT_over_Cwk = right_solve_spd(WeightedFT, C_wk);
        FAF_over_Cwk = right_solve_spd(FAF, C_wk);
        W_t(:,k) = WeightedFT_over_Cwk * r_k / x;
        diagCk(k) = trace(FAF/C_noise - FAF_over_Cwk*FAF/C_noise);
    end
    W = M \ W_t;
    
    % E-Step: Update Temporal Basis Phi
    LW = L * W;
    C_p_inv = stabilize_spd( ...
        LW.'/C_noise*LW + diag(alpha+diagCk), cwkReg);
    C_phi = right_solve_spd(eye(numW), C_p_inv);
    C_phi = stabilize_spd(C_phi, cwkReg);
    Phi = C_phi * LW.' / C_noise * (B - L*E);
    
    % E-Step: Update Residual E
    C_e = stabilize_spd(F .* repmat(1./lambda', nSensor, 1) * F.' + C_noise, cwkReg);
    WeightedFT_e = repmat(1./lambda, 1, nSensor) .* F.';
    WeightedFT_e_over_Ce = right_solve_spd(WeightedFT_e, C_e);
    E_t = WeightedFT_e_over_Ce * (B - L*W*Phi);
    E = M \ E_t;
    
    % M-Step: Update Hyperparameters (with Group Sparsity Pooling)
    mu = zeros(nSource, 1);
    for k = 1:numW
        x = (Phi(k,:)*Phi(k,:).') + nSamp * C_phi(k,k);
        C_wk = stabilize_spd(FAF + C_noise / x, cwkReg);
        F_over_Cwk = right_solve_spd(F.', C_wk);
        mu = mu + sum(F_over_Cwk.*F.', 2);
    end
    
    % Pool variance calculations if Multi-Orientation
    if nd > 1
        mu_loc = sum(reshape(mu, nd, []), 1)';
        W_pow_loc = sum(reshape(sum(W_t.^2, 2), nd, []), 1)';
        gamma_update = repelem(sqrt(mu_loc ./ max(W_pow_loc, 1e-12)), nd);
    else
        gamma_update = sqrt(mu ./ max(sum(W_t.^2, 2), 1e-12));
    end
    gamma(active_dipole_indices) = gamma_update(active_dipole_indices);
    gamma(gamma > 1e16) = 1e16;
    
    alpha = nSamp ./ (diag(C_phi) + diag(Phi*Phi.'));
    
    F_over_Ce = right_solve_spd(F.', C_e);
    beta_val = sum(F_over_Ce.*F.', 2);
    if nd > 1
        beta_loc = sum(reshape(beta_val, nd, []), 1)';
        E_pow_loc = sum(reshape(sum(E_t.^2, 2), nd, []), 1)';
        lambda_update = repelem(sqrt(nSamp * beta_loc ./ max(E_pow_loc, 1e-12)), nd);
    else
        lambda_update = sqrt(nSamp * beta_val ./ max(sum(E_t.^2, 2), 1e-12));
    end
    lambda(active_dipole_indices) = lambda_update(active_dipole_indices);
    lambda(lambda > min(lambda)*1e12) = min(lambda)*1e12;
    
    res = sum((B - L*W*Phi - L*E).^2, 2) + nSamp*diag(LW*C_phi*LW.');
    C_noise = diag(max(1e-6, res/nSamp));
    
    % Cost Function
    if ~all_finite_numeric( ...
            W, W_t, Phi, C_phi, E, E_t, ...
            gamma, lambda, alpha, C_noise, LW, FAF) || ...
            any(alpha <= 0) || any(gamma <= 0) || ...
            any(lambda <= 0) || any(diag(C_noise) <= 0)
        costlist(end + 1) = NaN; %#ok<AGROW>
        numericalStatus = 'nonfinite_internal_state';
        break;
    end

    tempk = 0;
    temp = 0;
    validCostComponents = true;
    FAF = F.*repmat(1./gamma',nSensor,1)* F.';
    for k = 1:numW
        x = (Phi(k,:)*Phi(k,:).')+nSamp*C_phi(k,k);
        if ~(isreal(x) && isfinite(x) && x > 0)
            validCostComponents = false;
            break;
        end
        C_wk = stabilize_spd(FAF+C_noise/x, cwkReg);
        [logDetCwk, validLogDet] = ...
            stable_spd_logdet(C_wk, cwkReg);
        if ~validLogDet
            validCostComponents = false;
            break;
        end
        temp = temp + W(:,k).'.*gamma.'*W(:,k);
        tempk = tempk + logDetCwk + log(x)*nSensor;
    end

    [logDetCphi, validCphi] = ...
        stable_spd_logdet(C_phi, cwkReg);
    [logDetCe, validCe] = stable_spd_logdet(C_e, cwkReg);
    [logDetCnoise, validCnoise] = ...
        stable_spd_logdet(C_noise, cwkReg);
    validCostComponents = validCostComponents && ...
        validCphi && validCe && validCnoise && ...
        all_finite_numeric(temp, tempk);
    if ~validCostComponents
        costlist(end + 1) = NaN; %#ok<AGROW>
        numericalStatus = 'non_spd_internal_covariance';
        break;
    end

    residual = B - L*W*Phi - L*E;
    cost = -trace(residual'/C_noise*residual) ...
        + nSamp*trace(LW.'/C_noise*LW*C_phi) ...
        + nSamp*(sum(log(alpha)) + logDetCphi) ...
        - nSamp*logDetCe ...
        - temp ...
        - trace(E_t.'.*repmat(lambda',nSamp,1)*E_t) ...
        - tempk ...
        - nSamp*(logDetCnoise + nSensor*log(2*pi));

    if ~(isreal(cost) && isfinite(cost))
        costlist(end + 1) = NaN; %#ok<AGROW>
        numericalStatus = 'nonfinite_cost';
        break;
    end
    cost = double(real(cost));
    costlist(end + 1) = cost; %#ok<AGROW>

    if numel(costlist) > 1 && isfinite(costlist(end - 1))
        relativeChange = abs(cost - costlist(end - 1)) / ...
            max(1, abs(cost));
    else
        relativeChange = inf;
    end

    if iter > 1 && isfinite(relativeChange) && ...
            relativeChange < epsilon
        converged = true;
        numericalStatus = 'converged';
        break;
    end
end

S = E + W*Phi;
par.W = W;
par.Phi = Phi;
par.E = E;
par.cost = costlist;
par.CostHistory = costlist;
par.Converged = converged;
par.NumIterationsPerformed = numIterationsPerformed;
par.RelativeChange = relativeChange;
par.NumericalStatus = numericalStatus;
end

function [S, par] = run_sSTARTS_legacy(L, B, M, opts) %#ok<DEFNU>
% Legacy embedded prototype retained for reproducibility; no longer dispatched.

[nSensor, nSource] = size(L);
nSamp = size(B, 2);
Phi = opts.InitialTBFs;
maxIter = opts.MaxIterations;
epsilon = opts.Tolerance;
nd = opts.NumOrientations;
cwkReg = opts.CwkRegularization;
C_noise = eye(nSensor); % noise covariance


LF = L;
F = LF/M;


numW = size(Phi,1); 
W = ones(nSource,numW);
W_t = W;
C_phi = eye(numW)*1e-6;

% Group the initialization
if nd > 1
    rand_brain = repelem(randn(nSource/nd, 1), nd);
    rand_init = rand_brain;
    gamma = (ones(nSource,1) + 1e-3*rand_init) * trace(F*F.')*trace(Phi*Phi.')/(trace(B*B'));
else
    gamma = (ones(nSource,1) + 1e-3*randn(nSource,1)) * trace(F*F.')*trace(Phi*Phi.')/(trace(B*B'));
end

alpha = ones(numW,1);
diagCk = zeros(numW,1);

dipIdx = 1:nSource;
prune = [1e-6,1e-1];
cost = -1;
costlist = [];

for iter = 1:maxIter
    % check W and TBF
    tbfIdx = abs(1./alpha)>(max(abs(1./alpha))*prune(2));
    if ~prod(tbfIdx)
        Phi = Phi(tbfIdx,:);
        W = W(:,tbfIdx);
        W_t = W_t(:,tbfIdx);
        C_phi = C_phi(tbfIdx,tbfIdx);
        alpha = alpha(tbfIdx);
        diagCk = diagCk(tbfIdx);
        numW = sum(tbfIdx);
    end
    wIdx = abs(1./gamma(dipIdx))>(max(abs(1./gamma(dipIdx)))*prune(1));
    if ~prod(wIdx)
        dipIdx = dipIdx(wIdx);
    end
    
    % spatial coefficient
    FAF = F.*repmat(1./gamma',nSensor,1)* F.';
    for k = 1:numW
        tIdx = setdiff(1:numW,k);
        x = ((Phi(k,:)*Phi(k,:).')+nSamp*C_phi(k,k));
        C_wk = stabilize_spd(FAF+C_noise/x, cwkReg);
        r_k = B*Phi(k,:).'-LF*sum(W(:,tIdx).*repmat(Phi(k,:)*Phi(tIdx,:).'+nSamp*C_phi(k,tIdx),nSource,1),2);
        WeightedFT = repmat(1./gamma,1,nSensor).*F.';
        WeightedFT_over_Cwk = right_solve_spd(WeightedFT, C_wk);
        FAF_over_Cwk = right_solve_spd(FAF, C_wk);
        W_t(:,k) = WeightedFT_over_Cwk*r_k/x;
        diagCk(k) = trace(FAF/C_noise-FAF_over_Cwk*FAF/C_noise);
    end
    W = M\W_t;
    
    % Phi
    LW = LF*W;
    CR = LW.'/C_noise*LW;
    C_phi = inv(CR+diag(alpha+diagCk));
    Phi = C_phi*LW.'/C_noise*(B);
    
    % Gamma update (with Group Sparsity Pooling)
    mu = zeros(nSource,1);
    for k = 1:numW
        x = (Phi(k,:)*Phi(k,:).')+nSamp*C_phi(k,k);
        C_wk = stabilize_spd(FAF+C_noise/x, cwkReg); 
        F_over_Cwk = right_solve_spd(F.', C_wk);
        mu = mu+sum(F_over_Cwk.*F.',2);
    end
    
    gamma_update = zeros(nSource, 1);
    W_pow = sum(W_t.^2, 2);
    
    if nd > 1
        % Group the brain dipoles
        mu_brain = mu(1:nSource);
        W_pow_brain = W_pow(1:nSource);
        mu_loc = sum(reshape(mu_brain, nd, []), 1)';
        W_pow_loc = sum(reshape(W_pow_brain, nd, []), 1)';
        gamma_update(1:nSource) = repelem(sqrt(mu_loc ./ max(W_pow_loc, 1e-12)), nd);
    else
        gamma_update = sqrt(mu ./ max(W_pow, 1e-12));
    end
    
    gamma(dipIdx) = gamma_update(dipIdx);
    gamma(gamma>1e12) = 1e12;
    
    % alpha
    alpha = 1./(diag(C_phi)+diag(Phi*Phi')/nSamp);
    
    % noise
    res = sum((B-LW*Phi).^2,2)+diag(LW*C_phi*LW'*nSamp);
    C_noise = diag(max(1e-6, res/nSamp));
    
    % free energy
    tempk = 0;
    temp = 0;
    tempbw = 0;
    FAF = F.*repmat(1./gamma',nSensor,1)* F.';
    for k = 1:numW
        x = (Phi(k,:)*Phi(k,:).') + nSamp*C_phi(k,k);
        C_wk = stabilize_spd(FAF + C_noise/x, cwkReg);
        temp = temp + W_t(:,k).'.*gamma.'*W_t(:,k);
        tempk = tempk + chol_logdet(C_wk) + log(x)*nSensor;
        tempbw = tempbw + FAF - right_solve_spd(FAF, C_wk) * FAF;
    end
    cost_old = cost;

    [logDetCphi, validCphi] = ...
        stable_spd_logdet(C_phi, cwkReg);
    if ~validCphi
        logDetCphi = NaN;
    end
    cost = -trace((B-LW*Phi)'/C_noise*(B-LW*Phi))-temp-tempk-nSamp*trace(CR*C_phi)...
        +nSamp*(sum(log(alpha))+logDetCphi)-nSamp*chol_logdet((C_noise*2*pi));
    costlist = [costlist,cost];
    
    if abs((cost-cost_old)/cost)<epsilon
        break;
    end
end

par.W = W;
par.Phi = Phi;
par.dipIdx = dipIdx;
par.alpha = alpha;
par.gamma = gamma;
par.noise = C_noise;
par.cost = costlist;
S = W*Phi;
end

%% --- Helper Functions ---

function S_out = fir_smooth(b, S_in)
% A simple wrapper for zero-phase FIR filtering
if isempty(b) || all(b==1) || isempty(S_in)
    S_out = S_in;
    return;
end
try
    S_out = filtfilt(b, 1, S_in')';
catch
    warning('seal_uSTAR:FilterFailed', 'Smoothing filter failed. Returning unfiltered result.');
    S_out = S_in;
end
end

function mslabel = seal_microsmooth(Data, MSmap, options)
% modified from eeglab pop_micro_segment
[~,N,T] = size(Data); 
mslabel = nan(T,N);
for tr = 1:T
    mslabel(tr,:) = reject_segments(Data(:,:,tr), MSmap, options);
end
end

function [Areg, isPositiveDefinite] = stabilize_spd(A, relReg)
% Symmetrize and diagonal-load a covariance-like matrix before solves.
A = full((A + A') / 2);
n = size(A, 1);
isPositiveDefinite = false;
if isempty(A) || size(A, 2) ~= n || any(~isfinite(A(:)))
    Areg = A;
    return;
end

scale = real(trace(A)) / max(n, 1);
if ~isfinite(scale) || scale <= 0
    scale = norm(A, 'fro') / max(n, 1);
end
if ~isfinite(scale) || scale <= 0
    scale = 1;
end

jitter = max(relReg * scale, eps(scale));
Areg = A + jitter * eye(n);

[~, p] = chol(Areg);
tries = 0;
while p ~= 0 && tries < 8
    jitter = jitter * 10;
    Areg = A + jitter * eye(n);
    [~, p] = chol(Areg);
    tries = tries + 1;
end
if p ~= 0
    eigenvalues = eig(A);
    minimumEigenvalue = min(real(eigenvalues));
    if isfinite(minimumEigenvalue)
        jitter = max(jitter, ...
            -minimumEigenvalue + max(relReg * scale, eps(scale)));
        Areg = A + jitter * eye(n);
        [~, p] = chol(Areg);
    end
end
isPositiveDefinite = p == 0 && all(isfinite(Areg(:)));
end

function X = right_solve_spd(A, B)
% Compute A / B through a Cholesky solve when possible.
[R, p] = chol(B);
if p == 0
    X = (R \ (R' \ A'))';
else
    X = A * pinv(B);
end
end

function [logDet, isValid] = stable_spd_logdet(A, relReg)
% Compute log(det(A)) without forming det(A).
logDet = NaN;
isValid = false;
if ~(isnumeric(A) && ismatrix(A) && ...
        size(A, 1) == size(A, 2) && ~isempty(A)) || ...
        any(~isfinite(A(:)))
    return;
end

A = full((A + A') / 2);
[R, p] = chol(A);
if p ~= 0
    [A, isPositiveDefinite] = stabilize_spd(A, relReg);
    if ~isPositiveDefinite
        return;
    end
    [R, p] = chol(A);
end

diagonal = real(diag(R));
if p ~= 0 || any(~isfinite(diagonal)) || any(diagonal <= 0)
    return;
end
logDet = 2 * sum(log(diagonal));
isValid = isreal(logDet) && isfinite(logDet);
if isValid
    logDet = double(real(logDet));
else
    logDet = NaN;
end
end

function [logDet, err] = chol_logdet(A)
% Backward-compatible wrapper used by the retained legacy implementation.
[logDet, isValid] = stable_spd_logdet(A, 1e-10);
err = double(~isValid);
end

function tf = all_finite_numeric(varargin)
% True only when every numeric internal quantity is real and finite.
tf = true;
for valueIndex = 1:nargin
    value = varargin{valueIndex};
    if ~isnumeric(value) || ~isreal(value) || ...
            any(~isfinite(value(:)))
        tf = false;
        return;
    end
end
end

function tf = valid_convergence_flag(value)
% Accept only an explicit finite logical/numeric true value.
validLogical = islogical(value) && isscalar(value);
validNumeric = isnumeric(value) && isreal(value) && ...
    isscalar(value) && isfinite(value) && ...
    ismember(double(value), [0, 1]);
tf = (validLogical || validNumeric) && double(value) == 1;
end

function L = reject_segments(X,A,opts)
% Reject small segments
% If there is a segment of TFs that is smaller than minTime it gets the next
% best label. This starts with segments of length 1 and then iterates up to
% minTime (in samples).

%% Initialisation
[C,N] = size(X);
K = size(A,2);

% Reading settings
if isfield(opts,'minTime')
    minTime = opts.minTime;
else
    minTime = 3;
end
if isfield(opts,'polarity')
    polarity = opts.polarity;
else
    polarity = 0;
end

%% Calculate the Global map dissimilarity for each Microstate
% Normalise EEG and maps (average reference and gfp = 1 for EEG)
X = (X - repmat(mean(X,1), C, 1)) ./ repmat(std(X,1), C, 1);
A = (A - repmat(mean(A,1), C, 1)) ./ repmat(std(A,1), C, 1);

% Global map dissilarity
GMD = nan(K,N);
for k = 1:K
    GMD(k,:) = sqrt(mean( (X - repmat(A(:,k),1,N)).^2 ));
end

% Account for polarity (recommended 0 for spontaneous EEG)
if polarity == 0
    GMDinvpol = nan(K,N);
    for k = 1:K
        GMDinvpol(k,:) = sqrt(mean( (X - repmat(-A(:,k),1,size(X,2))).^2));
    end
    idx = GMDinvpol < GMD;
    GMD(idx) = GMDinvpol(idx);
end

% Sort the GMD to get the labels
[~ ,labels] = sort(GMD,1);

%% reject small maps
for k = 1:minTime
    cruns = k;
    while sum(cruns <= k) > 0
        idx = [];
        [~, runs] = my_RLE(labels(1,:));
        idx(cumsum([1 runs(:,runs>0)])) = 1;
        cruns = runs(:, cumsum(idx(1:find(idx,1,'last')-1)));
        labels(:,cruns<=k) = circshift(labels(:,cruns<=k),-1);
    end
end

%% Export best labels only
L = labels(1,:);
end

function [d,c]=my_RLE(x)
%% RLE
% This function performs Run Length Encoding to a strem of data x.
% [d,c]=rl_enc(x) returns the element values in d and their number of
% apperance in c. All number formats are accepted for the elements of x.
if nargin~=1
    error('A single 1-D stream must be used as an input')
end

ind=1;
d(ind)=x(1);
c(ind)=1;

for i=2 :length(x)
    if x(i-1)==x(i)
        c(ind)=c(ind)+1;
    else ind=ind+1;
        d(ind)=x(i);
        c(ind)=1;
    end
end
end
