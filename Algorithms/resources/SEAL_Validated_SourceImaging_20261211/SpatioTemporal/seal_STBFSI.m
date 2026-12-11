function [Source_STBFSI, Param_STBFSI] = seal_STBFSI(Data, L, sourceSpaceInfo, varargin)
%SEAL_STBFSI Spatio-Temporal Basis Function Source Imaging.
%   [Source, Param] = seal_STBFSI(Data, L, sourceSpaceInfo, 'ParameterName', ParameterValue, ...)
%
%   Learns both Spatial Basis Functions (SBFs) via data-driven clustering 
%   and Temporal Basis Functions (TBFs) to solve the M/EEG inverse problem.
%   Features dynamic Diagonal Noise Covariance learning and rigorous ELBO 
%   (Free Energy) convergence tracking.
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints measured data.
%       L (double matrix): Nchannels x Nsources lead field.
%       sourceSpaceInfo (struct): Struct containing '.VertConn' (adjacency matrix).
%
%   Optional Name-Value Pair Inputs:
%       'NumOrientations' (integer): Orientations per location (nd). Default: 1.
%       'SpatialExtent' (integer): Topological radius for SBF clustering. Default: 5.
%       'NumTBFs' (integer): Initial number of temporal basis functions. Default: 10.
%       'MaxIterations' (integer): Maximum VB iterations. Default: 200.
%       'Tolerance' (double): Convergence tolerance. Default: 1e-4.
%       'PruneThresholds' (vector): [TBF_prune, SBF_prune]. Default: [1e-6, 1e-1].
%       'UpdateRule' (char): 'Convex' or 'EM'. Default: 'Convex'.
%       'UpdateNoise' (logical): Dynamically learn diagonal C_noise. Default: true.
%       'ComputeFreeEnergy' (logical): Track ELBO for convergence. Default: true.
%       'SBFs' (sparse matrix): Provide custom SBFs to bypass auto-clustering.
%       'ClusterSizes' (vector): Sizes of custom SBF clusters. Required if 'SBFs' is used.

    %% 1. Input Parsing
    p = inputParser;
    p.CaseSensitive = false;

    addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
    addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
    addRequired(p, 'sourceSpaceInfo', @isstruct);

    addParameter(p, 'NumOrientations', 1, @isscalar);
    addParameter(p, 'SpatialExtent', 4, @isscalar);
    addParameter(p, 'NumTBFs', 10, @isscalar);
    addParameter(p, 'MaxIterations', 200, @isscalar);
    addParameter(p, 'Tolerance', 1e-4, @isscalar);
    addParameter(p, 'PruneThresholds', [1e-1, 1e-6], @isvector);
    addParameter(p, 'UpdateRule', 'Convex', @(x) ischar(x) || isstring(x));
    addParameter(p, 'UpdateNoise', true, @islogical);
    addParameter(p, 'ComputeFreeEnergy', true, @islogical);
    addParameter(p, 'SBFs', [], @issparse);
    addParameter(p, 'ClusterSizes', [], @isvector);

    parse(p, Data, L, sourceSpaceInfo, varargin{:});
    opts = p.Results;
    opts.UpdateRule = char(opts.UpdateRule);
    if ~ismember(lower(opts.UpdateRule), {'convex', 'em'})
        error('seal_STBFSI:InvalidUpdateRule', ...
            'UpdateRule must be ''Convex'' or ''EM''.');
    end

    B = opts.Data;
    L_orig = opts.L;
    VertConn = sourceSpaceInfo.VertConn;
    nd = opts.NumOrientations;
    
    [nSensor, nSnap] = size(B);
    K = opts.NumTBFs;
    
    % Initialize Diagonal Noise Covariance
    C_noise = eye(nSensor) * (trace(B * B') / (nSensor * nSnap) * 0.01); 

    %% 2. Spatial Basis Function (SBF) Construction
    if isempty(opts.SBFs)
        fprintf('Building Spatial Basis Functions (Extent=%d, nd=%d)...\n', opts.SpatialExtent, nd);
        [SBFs, cls] = local_SBFConstruct(B, L_orig, VertConn, opts.SpatialExtent, nd);
    else
        fprintf('Using user-provided SBFs.\n');
        if isempty(opts.ClusterSizes)
            error('seal_STBFSI:MissingClusterSizes', ...
                'ClusterSizes must be provided when custom SBFs are supplied.');
        end
        SBFs = opts.SBFs;
        cls = opts.ClusterSizes(:);
        if sum(cls) ~= size(SBFs, 2)
            error('seal_STBFSI:ClusterSizesMismatch', ...
                'Sum of ClusterSizes must equal the number of SBF columns.');
        end
    end

    %% 3. STBFSI Initialization
    fprintf('Running STBFSI Variational Bayes algorithm...\n');
    F = L_orig * SBFs;
    nSource_effective = size(F, 2);
    
    % Initialize Temporal Basis Functions (Phi) via SVD
    [~, ~, D_svd] = svd(B, 'econ');
    Phi = D_svd(:, 1:min(K, size(D_svd,2)))';
    K = size(Phi, 1);
    
    theta = zeros(nSource_effective, K);
    c = ones(K, 1);
    Sigma_C = 1e-6 * eye(K);
    
    clusters = cell(numel(cls), 1);
    for i = 1:numel(cls)
        if i == 1
            clusters{i} = 1:sum(cls(1:i));
        else
            clusters{i} = sum(cls(1:i-1))+1 : sum(cls(1:i));
        end
    end
    
    FF = F;
    ncls = numel(clusters);
    keeplistTBFs = (1:K)';
    keeplistSBFs = (1:ncls)';
    
    % Initialize Spatial Precision (Alpha)
    alpha = 1e0*(ones(ncls,1) + 1e-3*randn(ncls,1)) * trace(F*F') * sum(abs(Phi(:)).^2) / (nSnap * trace(C_noise));
    Cost = zeros(opts.MaxIterations, 1);
    Cost_old = 0;

    %% 4. Main Optimization Loop
    for iter = 1:opts.MaxIterations
        theta_old = theta;
        
        %% A. Pruning Step
        if ~isempty(Phi)
            index1 = find(abs(1./c) > max(abs(1./c)) * opts.PruneThresholds(1));  % TBFs
            index2 = find(abs(1./alpha) > max(abs(1./alpha)) * opts.PruneThresholds(2)); % SBFs

            c = c(index1); 
            alpha = alpha(index2); 
            keeplistTBFs = keeplistTBFs(index1);    
            keeplistSBFs = keeplistSBFs(index2);
            clusters = clusters(index2);
            Phi = Phi(index1,:); 
            K = numel(index1);

            Ncls = zeros(numel(clusters),1);
            remaindip = []; 
            gamma = [];
            for i = 1:numel(clusters)
                Ncls(i) = numel(clusters{i});
                remaindip = [remaindip, clusters{i}];
                gamma = [gamma; alpha(i) * ones(numel(clusters{i}), 1)];
            end
            theta = theta(remaindip, index1);
            F = FF(:, remaindip);
        end
        
        %% B. Theta (Spatial Weights) Update
        Diag_C = zeros(K, 1);
        Diag_W = zeros(numel(clusters), 1);
        FAFT = F .* repmat(1./gamma', nSensor, 1) * F';
        groupEnds = cumsum(Ncls);
        groupStarts = [1; groupEnds(1:end-1)+1];
        
        for k = 1:K
            x = Phi(k,:) * Phi(k,:)' + nSnap * Sigma_C(k,k);
            Sig_B = FAFT + C_noise / x;
            
            residual = B * Phi(k,:)' - F * sum((theta(:, setdiff(1:K, k)) .* repmat(Phi(k,:) * Phi(setdiff(1:K, k),:)' + nSnap * Sigma_C(k, setdiff(1:K, k)), size(F,2), 1)), 2);
            theta(:,k) = repmat(1./gamma, 1, nSensor) .* F' / Sig_B * residual / x;
            
            Diag_C(k) = trace(FAFT / C_noise - FAFT / Sig_B * FAFT / C_noise);
            
            if strcmpi(opts.UpdateRule, 'EM')
                % One sensor solve serves every spatial group for this TBF.
                sensitivity = sum((F' / Sig_B) .* F.', 2);
                FTBF = zeros(numel(clusters), 1);
                for i = 1:numel(clusters)
                    col = groupStarts(i):groupEnds(i);
                    FTBF(i) = Ncls(i)/alpha(i) - sum(sensitivity(col)) / alpha(i)^2;
                end
                Diag_W = Diag_W + FTBF;
            end
        end
        
        %% C. TBF (Phi) Update
        Sigma_C = inv(theta' * F' / C_noise * F * theta + diag(Diag_C + c));
        Phi = Sigma_C * theta' * F' / C_noise * B;
        c = 1 ./ (diag(Sigma_C) + diag(Phi * Phi') / nSnap);
        
        %% D. Alpha (SBF Spatial Precision) Update
        mu = zeros(numel(alpha), 1);
        if strcmpi(opts.UpdateRule, 'Convex')
            % Phi changed above, so these systems must be rebuilt here.
            for k = 1:K
                x = Phi(k,:) * Phi(k,:)' + nSnap * Sigma_C(k,k);
                sensitivity = sum((F' / (FAFT + C_noise/x)) .* F.', 2);
                for i = 1:numel(clusters)
                    col = groupStarts(i):groupEnds(i);
                    mu(i) = mu(i) + sum(sensitivity(col));
                end
            end
        end
        for i = 1:numel(clusters)
            col = groupStarts(i):groupEnds(i);
            groupEnergy = sum(abs(theta(col,:)).^2, 'all');

            if strcmpi(opts.UpdateRule, 'EM')
                alpha(i) = K * Ncls(i) / (groupEnergy + Diag_W(i));
            elseif strcmpi(opts.UpdateRule, 'Convex')
                alpha(i) = 1 / sqrt(groupEnergy / max(mu(i), 1e-12));
            end
        end

        %% E. Update Diagonal Noise Covariance (C_noise)
        if opts.UpdateNoise
            Residual = B - F * theta * Phi;
            
            % Temporal Uncertainty: L * E[dW dW'] * L'
            Temporal_Unc = nSnap * (F * theta * Sigma_C * theta' * F');
            
            % Spatial Uncertainty: \sum L * E[dW_k dW_k'] * L'
            Spatial_Unc = zeros(nSensor, 1);
            for k = 1:K
                x = Phi(k,:) * Phi(k,:)' + nSnap * Sigma_C(k,k);
                C_wk = FAFT + C_noise / x;
                % We only need the diagonal of (FAFT - FAFT / C_wk * FAFT)
                diag_L_SigmaW_L = diag(FAFT) - sum((FAFT / C_wk) .* FAFT, 2);
                Spatial_Unc = Spatial_Unc + diag_L_SigmaW_L * x;
            end
            
            % Diagonal Variational Bayes Update
            E_ResResT_diag = sum(Residual.^2, 2) + diag(Temporal_Unc) + Spatial_Unc;
            C_noise = diag(max(1e-8, E_ResResT_diag / nSnap));
        end

        %% F. State Reassembly & ELBO (Free Energy) Evaluation
        temp_theta = zeros(size(FF, 2), K);
        temp_theta(remaindip, :) = theta;
        theta = temp_theta;
        
        if opts.ComputeFreeEnergy
            gamma_full = [];
            for i = 1:numel(clusters)
               gamma_full = [gamma_full; alpha(i) * ones(numel(clusters{i}), 1)];
            end
            
            % Vectorized, high-speed trace evaluation for Diagonal C_noise
            diag_C = diag(C_noise);
            Cost(iter) = -0.5 * sum(sum((B.^2) ./ diag_C)) ...
                         + sum(sum((Sigma_C \ Phi) .* Phi)) ...
                         + 0.5 * nSnap * (sum(log(c)) + robust_logdet(Sigma_C)) ...
                         - 0.5 * sum(sum(theta(remaindip,:).^2 .* gamma_full));
                     
            FAFT = F .* repmat(1./gamma_full', nSensor, 1) * F';
            for k = 1:K
                x = Phi(k,:) * Phi(k,:)' + nSnap * Sigma_C(k,k);
                Cost(iter) = Cost(iter) - 0.5 * (nSensor * log(x) - sum(log(diag_C)) + robust_logdet(FAFT + C_noise ./ x));
            end
            
            temp_FE = theta(remaindip,:)' * (F' ./ diag_C') * F * theta(remaindip,:);
            Cost(iter) = Cost(iter) - 0.5 * sum((Phi' * temp_FE) .* Phi.', 'all') ...
                                    - 0.5 * nSnap * trace(temp_FE * Sigma_C) ...
                                    - 0.5 * nSnap * nSensor * log(2*pi);
            
            % Convergence Check (ELBO)
            MSE = (Cost(iter) - Cost_old) / abs(Cost(iter));
            Cost_old = Cost(iter);
            if abs(MSE) < opts.Tolerance && iter > 1
                fprintf('STBFSI Converged (ELBO) at iteration %d.\n', iter);
                Cost = Cost(1:iter);
                break;
            end
        else
            % Fallback Convergence (MSE of Weights)
            MSE = norm(theta - theta_old, 'fro') / max(norm(theta_old, 'fro'), eps);
            Cost(iter) = MSE;
            if MSE < opts.Tolerance && iter > 1
                fprintf('STBFSI Converged (Weights MSE) at iteration %d.\n', iter);
                Cost = Cost(1:iter);
                break;
            end
        end
    end

    %% 5. Output Assignment
    Param_STBFSI.SpatialWeights_W = SBFs * theta;
    Param_STBFSI.TemporalBasis_Phi = Phi;
    Param_STBFSI.TemporalPrecision_c = c;
    Param_STBFSI.SpatialPrecision_alpha = alpha;
    Param_STBFSI.FinalNoiseCovariance = C_noise;
    Param_STBFSI.CostFunction = Cost;
    Param_STBFSI.ActiveSBFs = keeplistSBFs;
    Param_STBFSI.OptionsPassed = opts;
    
    Source_STBFSI = Param_STBFSI.SpatialWeights_W * Phi;
end

%% ========================================================================
% LOCAL HELPER FUNCTIONS (SBF Construction & Clustering)
% ========================================================================

function [SBFs_expanded, cls_expanded] = local_SBFConstruct(B, L, VertConn, extent, nd)
    % 1. Spatial Prior Green's Matrix
    nb_vertices = size(VertConn, 1);
    A  = VertConn - spdiags(sum(VertConn,2), 0, nb_vertices, nb_vertices);
    GL = 0.3 * A; % rho/2 = 0.6/2
    Qi = speye(nb_vertices);
    QG = sparse(nb_vertices, nb_vertices);
    for i = 1:8
        QG = QG + Qi;
        Qi = Qi * GL / i;
    end
    W1 = QG .* (QG > exp(-8));

    % 2. Get Data-Driven MSP Scores
    scores = local_msp(B, L, nd);

    % 3. Region-Growing Clustering
    nm = VertConn + speye(nb_vertices);
    neighborhood = nm^extent; 
    
    [~, indices] = sort(scores, 'descend');
    selected_source = zeros(nb_vertices, 1);
    cluster_no = 1;
    
    for ii = 1:nb_vertices
        node = indices(ii);
        if selected_source(node) == 0
            neighbors = find(neighborhood(node, :));
            neighbors(selected_source(neighbors) ~= 0) = [];
            if numel(neighbors) >= 5
                selected_source(neighbors) = cluster_no;
                cluster_no = cluster_no + 1;
            end
        end
    end
    
    % Merge free nodes
    free_nodes = indices(selected_source(indices) == 0);
    for ii = 1:numel(free_nodes)
        neighbors = find(neighborhood(free_nodes(ii), :));
        neighbors(selected_source(neighbors) == 0) = [];
        if ~isempty(neighbors)
            selected_source(free_nodes(ii)) = min(selected_source(neighbors));
        end
    end

    % 4. Rapid Sparse Matrix Preallocation for SBFs
    I = []; J = []; V = [];
    col_offset = 0;
    cls_loc = [];
    
    for i = 1:max(selected_source)
        idx = find(selected_source == i);
        if isempty(idx), continue; end
        
        Sigma = W1(:,idx)' * W1(:,idx);
        Sigma = chol(Sigma, 'lower');
        Sigma = Sigma ./ norm(full(Sigma), 'fro')^2;
        
        [subI, subJ, subV] = find(Sigma);
        I = [I; idx(subI)]; %#ok<*AGROW>
        J = [J; subJ + col_offset];
        V = [V; subV];
        
        col_offset = col_offset + size(Sigma, 2);
        cls_loc = [cls_loc; numel(idx)];
    end
    
    SBFs_loc = sparse(I, J, V, nb_vertices, col_offset);

    % 5. Expand to Multi-Orientation (nd > 1)
    if nd > 1
        SBFs_expanded = kron(SBFs_loc, speye(nd));
        cls_expanded = cls_loc * nd;
    else
        SBFs_expanded = SBFs_loc;
        cls_expanded = cls_loc;
    end
end

function scores_loc = local_msp(M, L, nd)
    % Multivariate Source Prelocalization
    [U, S, ~] = svd(M, 'econ');
    s_diag = diag(S);
    inertia = cumsum(s_diag.^2) ./ sum(s_diag.^2);
    q = find(inertia >= 0.95, 1);
    
    Gn = bsxfun(@rdivide, L, sqrt(sum(L.^2, 1)));
    Gn(isnan(Gn)) = 0;
    
    [U_L, ~, ~] = svd(Gn, 'econ');
    
    scores_full = zeros(size(Gn, 2), 1);
    for i = 1:q
        M_data = U(:,i) * S(i,i); % Simplified projection
        gamma = U_L' * M_data;
        R2 = diag(gamma * gamma');
        [~, indices] = sort(R2, 'descend');
        
        Ut = U_L(:, indices(1:round(length(R2)*0.95))); 
        Ms = Ut * Ut' * M_data;
        Ps = Ms * pinv(Ms' * Ms) * Ms';
        
        Ps2 = Ps * Gn;
        for j = 1:size(Gn, 2)
            scores_full(j) = scores_full(j) + abs(Gn(:,j)' * Ps2(:,j));
        end
    end
    
    if nd > 1
        scores_loc = sum(reshape(scores_full, nd, []), 1)';
    else
        scores_loc = scores_full;
    end
end

function ld = robust_logdet(C)
    try
        R = chol(C);
        ld = 2 * sum(log(diag(R)));
    catch
        C_sym = (C + C') / 2;
        [~, S, ~] = svd(C_sym);
        s_diag = diag(S);
        ld = sum(log(max(s_diag, 1e-12)));
    end
end
