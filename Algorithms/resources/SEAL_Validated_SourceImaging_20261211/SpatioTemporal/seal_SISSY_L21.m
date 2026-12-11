function [S_final, Param_SISSY] = seal_SISSY_L21(Data, L, sourceSpaceInfo, varargin)
% SEAL_SISSY_L21 Implements the L1,2-SISSY algorithm using ADMM (Dynamic Lambda).
%
% Solves: min_S 0.5*||X - LS||_F^2 + lambda * (||VS||_1,2 + alpha*||S||_1,2)
%
%   Inputs:
%       Data (double matrix): N_channels x N_timepoints data matrix.
%       L (double matrix): N_channels x N_sources lead field matrix.
%       sourceSpaceInfo (struct): Struct with source space geometry. Required:
%           .VertConn (sparse matrix): Nlocations x Nlocations vertex connectivity.
%
%   Optional Name-Value Pair Inputs:
%       'lambda' (double): Base regularization parameter. Default: 1.0.
%       'DynamicLambda' (logical): If true, scales lambda iteratively based
%                                  on the residual noise variance. Default: true.
%       'JointEstNum' (integer): Max outer loops for Dynamic Lambda. Default: 10.
%       'alpha' (double): Balances source and gradient sparsity. Default: 0.5.
%       'rho' (double): ADMM penalty parameter. Default: 1.0.
%       'NumOrientations' (integer): Orientations per location. Default: 1.
%       'max_iter' (integer): Maximum ADMM iterations per outer loop. Default: 200.
%       'tol' (double): Relative convergence tolerance for ADMM. Default: 1e-4.
%       'outer_tol' (double): Relative tolerance for Dynamic Lambda sigma. Default: 1e-4.
%       'LeadFieldNorm' (char): 'column' (original depth-weighted block norm),
%                               'global' (uniform scaling, preserves flat patches),
%                               or 'none'. Default: 'column'.
%       'Verbose' (logical): Print optimization progress. Default: true.

    %% --- 1. Input Parsing & Validation ---
    p = inputParser;
    p.CaseSensitive = false;

    addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
    addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
    addRequired(p, 'sourceSpaceInfo', @isstruct);

    addParameter(p, 'lambda', 1.0, @(x) isscalar(x) && x >= 0);
    addParameter(p, 'DynamicLambda', true, @islogical);
    addParameter(p, 'JointEstNum', 10, @(x) isscalar(x) && x >= 1);
    addParameter(p, 'alpha', 0.5, @(x) isscalar(x) && x >= 0);
    addParameter(p, 'rho', 1.0, @(x) isscalar(x) && x > 0);
    addParameter(p, 'NumOrientations', 1, @(x) isscalar(x) && x >= 1);
    addParameter(p, 'max_iter', 200, @(x) isscalar(x) && x >= 1);
    addParameter(p, 'tol', 1e-4, @(x) isscalar(x) && x > 0);
    addParameter(p, 'outer_tol', 1e-4, @(x) isscalar(x) && x > 0);
    addParameter(p, 'LeadFieldNorm', 'column', ...
        @(x) ischar(x) || isstring(x));
    addParameter(p, 'Verbose', true, @islogical);

    parse(p, Data, L, sourceSpaceInfo, varargin{:});

    lam_base       = p.Results.lambda;
    dynamic_lambda = p.Results.DynamicLambda;
    joint_loops    = p.Results.JointEstNum;
    alpha          = p.Results.alpha;
    rho            = p.Results.rho;
    nd             = p.Results.NumOrientations;
    max_iter       = p.Results.max_iter;
    tol            = p.Results.tol;
    outer_tol      = p.Results.outer_tol;
    lf_norm_mode   = lower(char(p.Results.LeadFieldNorm));
    verbose        = p.Results.Verbose;

    Param_SISSY.OptionsPassed = p.Results;
    [Nchannels, Ntimepoints]  = size(Data);
    [Nc_L, Nsources_total]    = size(L);

    assert(Nc_L == Nchannels, 'Data and L must have the same number of channels.');
    assert(mod(Nsources_total, nd) == 0, 'size(L,2) must be divisible by NumOrientations.');
    Nsources = Nsources_total / nd;
    assert(size(sourceSpaceInfo.VertConn, 1) == Nsources, ...
        'VertConn dimension must match Nsources = size(L,2)/NumOrientations.');

    %% --- 2. Scale Normalization & Variation Operator ---
    % Dimensionless RMS normalization prevents premature stopping on V/T scales
    dataScale = norm(Data, 'fro') / sqrt(Nchannels * Ntimepoints);
    if dataScale == 0
        S_final = zeros(Nsources_total, Ntimepoints);
        Param_SISSY.history        = struct('primal_res_norm', [], 'dual_res_norm', [], 'sigma_list', 0);
        Param_SISSY.FinalSigma     = 0;
        Param_SISSY.FinalLambda    = 0;
        Param_SISSY.iterations_run = 0;
        Param_SISSY.DataScale      = 0;
        return;
    end
    Data_norm = Data / dataScale;

    % Vectorized incidence matrix V (safe against self-loops & asymmetry)
    V_loc = VariationEdge(sourceSpaceInfo.VertConn);
    if nd > 1
        V = kron(V_loc, speye(nd));
    else
        V = V_loc;
    end
    [E_total, ~] = size(V);

    % Lead-field scaling
    sourceScale = ones(Nsources_total, 1);
    switch lf_norm_mode
        case 'column'
            for s = 1:Nsources
                idx = (s-1)*nd + 1 : s*nd;
                Ls = L(:, idx);
                blockScale = norm(Ls, 'fro');
                if blockScale > 0
                    sourceScale(idx) = blockScale;
                    L(:, idx) = Ls / blockScale;
                end
            end
        case 'global'
            blockScales = zeros(Nsources, 1);
            for s = 1:Nsources
                idx = (s-1)*nd + 1 : s*nd;
                blockScales(s) = norm(L(:, idx), 'fro');
            end
            meanScale = mean(blockScales(blockScales > 0));
            if ~isempty(meanScale) && meanScale > 0
                sourceScale(:) = meanScale;
                L = L / meanScale;
            end
        case 'none'
            % No lead-field scaling
        otherwise
            error('Invalid LeadFieldNorm option: %s. Use ''column'', ''global'', or ''none''.', lf_norm_mode);
    end

    %% --- 3. Initialization & Woodbury Precomputation ---
    if verbose
        fprintf('Initializing SISSY ADMM (nd=%d, LeadFieldNorm=%s)...\n', nd, lf_norm_mode);
    end

    S = zeros(Nsources_total, Ntimepoints);
    Y = zeros(E_total, Ntimepoints);
    Z = zeros(Nsources_total, Ntimepoints);
    U = zeros(E_total, Ntimepoints);
    W = zeros(Nsources_total, Ntimepoints);

    % Woodbury Identity Precomputation (computed ONLY ONCE, independent of lambda)
    Q = rho * (V' * V + speye(Nsources_total));
    Q = 0.5 * (Q + Q');
    dA = decomposition(Q, 'chol');

    Q_inv_L = dA \ L';
    C_core  = eye(Nchannels) + L * Q_inv_L;
    C_core  = 0.5 * (C_core + C_core');
    dC      = decomposition(C_core, 'chol');
    LTX     = L' * Data_norm;

    % Precompute Boyd ADMM absolute tolerance terms (calibrated for sparse problems)
    eps_abs      = 1e-2 * tol;
    eps_pri_abs  = sqrt((E_total + Nsources_total) * Ntimepoints) * eps_abs;
    eps_dual_abs = sqrt(Nsources_total * Ntimepoints) * eps_abs;

    %% --- 4. Dynamic Lambda Outer Loop ---
    if ~dynamic_lambda
        joint_loops = 1;
        % Literal user-specified lambda mapped into normalized Data_norm space
        lam_new = lam_base / dataScale;
    else
        % Initial lambda assuming S = 0 (RMS(Data_norm) = 1.0)
        lam_new = lam_base;
    end

    max_total_iters = joint_loops * max_iter;
    prim_res_buf    = zeros(max_total_iters, 1);
    dual_res_buf    = zeros(max_total_iters, 1);
    sigma_list_buf  = zeros(joint_loops, 1);

    sigma_hat_pre    = inf;
    total_iter_count = 0;

    if verbose
        fprintf('Starting SISSY Optimization (DynamicLambda=%d)...\n', dynamic_lambda);
    end

    for j = 1:joint_loops
        lam_use = lam_new;
        beta_Y  = lam_use / rho;
        beta_Z  = lam_use * alpha / rho;

        % --- 5. Inner ADMM Loop (Warm Started) ---
        for k = 1:max_iter
            Y_old = Y;
            Z_old = Z;

            % S-update (Woodbury Fast Solve with pre-factored dC)
            S_rhs     = LTX + rho * (V' * (Y - U) + (Z - W));
            Q_inv_rhs = dA \ S_rhs;
            S         = Q_inv_rhs - Q_inv_L * (dC \ (L * Q_inv_rhs));

            % Cache V * S once per iteration
            VS = V * S;

            % Y-update (Gradient Sparsity)
            Y = prox_L21_group(VS + U, beta_Y, nd);

            % Z-update (Source Sparsity)
            Z = prox_L21_group(S + W, beta_Z, nd);

            % Dual Updates
            r_primal_Y = VS - Y;
            r_primal_Z = S - Z;
            U = U + r_primal_Y;
            W = W + r_primal_Z;

            % Exact Primal & Dual Residual Norms (Boyd et al., 2011)
            prim_res = sqrt(norm(r_primal_Y, 'fro')^2 + norm(r_primal_Z, 'fro')^2);
            dual_res = rho * norm(V' * (Y - Y_old) + (Z - Z_old), 'fro');

            norm_Ax  = sqrt(norm(VS, 'fro')^2 + norm(S, 'fro')^2);
            norm_Bz  = sqrt(norm(Y, 'fro')^2 + norm(Z, 'fro')^2);
            eps_pri  = eps_pri_abs + tol * max(norm_Ax, norm_Bz);
            eps_dual = eps_dual_abs + tol * rho * norm(V' * U + W, 'fro');

            total_iter_count = total_iter_count + 1;
            prim_res_buf(total_iter_count) = prim_res;
            dual_res_buf(total_iter_count) = dual_res;

            if (prim_res <= eps_pri) && (dual_res <= eps_dual)
                break;
            end
        end

        % --- 6. Update Residual Noise and Lambda ---
        sigma_hat_norm    = norm(Data_norm - L * S, 'fro') / sqrt(Nchannels * Ntimepoints);
        sigma_list_buf(j) = sigma_hat_norm * dataScale;

        if dynamic_lambda
            lam_new = lam_base * sigma_hat_norm;
        end

        if verbose
            fprintf('  Outer Loop %2d | ADMM Iters: %3d | Sigma: %.4e | Lambda: %.4e\n', ...
                j, k, sigma_list_buf(j), lam_use * dataScale);
        end

        % Scale-invariant relative convergence check for Dynamic Lambda
        if j > 1 && abs(sigma_hat_norm - sigma_hat_pre) / max(sigma_hat_pre, eps) < outer_tol
            break;
        end
        sigma_hat_pre = sigma_hat_norm;
    end

    if verbose
        fprintf('Optimization Finished. Total ADMM iterations: %d\n', total_iter_count);
    end

    %% --- 7. Rescale Outputs Back to Physical Units ---
    S_final = bsxfun(@rdivide, S, sourceScale) * dataScale;

    history.primal_res_norm = prim_res_buf(1:total_iter_count);
    history.dual_res_norm   = dual_res_buf(1:total_iter_count);
    history.sigma_list      = sigma_list_buf(1:j);

    Param_SISSY.history        = history;
    Param_SISSY.FinalSigma     = history.sigma_list(end);
    Param_SISSY.FinalLambda    = lam_use * dataScale;
    Param_SISSY.iterations_run = total_iter_count;
    Param_SISSY.DataScale      = dataScale;
    Param_SISSY.SourceScale    = sourceScale;
end

%% --- Helper Functions ---

function Y_out = prox_L21_group(Y_in, beta, nd)
% Spatio-Temporal Group Proximal Operator
    [N_total, T] = size(Y_in);
    N_locs = N_total / nd;

    Y_tensor     = reshape(Y_in, nd, N_locs, T);
    loc_norms    = sqrt(sum(sum(Y_tensor.^2, 1), 3));
    shrinkage    = max(1 - beta ./ max(loc_norms, eps), 0);
    Y_out_tensor = bsxfun(@times, Y_tensor, shrinkage);

    Y_out = reshape(Y_out_tensor, N_total, T);
end

function V = VariationEdge(VertConn)
% Vectorized incidence matrix V for the cortical graph (safe against self-loops).
    Nsource = size(VertConn, 1);
    A_upper = triu((VertConn ~= 0) | (VertConn' ~= 0), 1);
    [row_i, col_j] = find(A_upper);
    Nedge    = numel(row_i);
    edge_idx = (1:Nedge)';
    V = sparse([edge_idx; edge_idx], [row_i; col_j], ...
               [ones(Nedge, 1); -ones(Nedge, 1)], Nedge, Nsource);
end