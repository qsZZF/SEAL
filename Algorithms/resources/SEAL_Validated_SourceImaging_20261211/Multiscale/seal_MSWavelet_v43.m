function [Source_Estimate, Parameters] = seal_MSWavelet_v43(Data, L, sourceSpaceInfo, varargin)
%SEAL_MSWAVELET_V43 Solves the ESI problem using the MS-Wavelet-v4.3 framework.
%   [Source_Estimate, Parameters] = seal_MSWavelet_v43(Data, L, sourceSpaceInfo, 'ParameterName', ParameterValue, ...)
%
%   This function implements the unified localized Chebyshev graph-scaling
%   wavelet Bayesian framework (MS-Wavelet-v4.3+). It jointly decomposes
%   cortical activity into:
%     1) A smooth global Matern spectral background (updated via CARE-EM);
%     2) Unified localized cortical wavelets spanning focal dipoles (tau=0)
%        to arbitrary-scale, multi-rank patches (tau>0, rho>0), refined via
%        exponentially scaled Bessel analytical gradients, projected box-
%        constrained L-BFGS, and pairwise geodesic coalescence.
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints matrix of measured data (Y).
%       L (double matrix): Nchannels x Nsources fixed-orientation lead field matrix.
%       sourceSpaceInfo (struct): Struct describing cortical mesh geometry:
%           .Vertices (N x 3 matrix): Vertex coordinates (auto-detects m vs mm).
%           .Faces (Nf x 3 matrix, recommended): Triangulation for cotangent Laplacian.
%           .VertConn (N x N sparse, fallback): Connectivity if .Faces is absent.
%           .Precomputed (struct, optional): Cached spectrum/Chebyshev struct
%               returned in Parameters.Precomputed to accelerate repeated calls.
%
%   Optional Name-Value Pair Inputs:
%       'NoiseCovariance' (matrix): Initial M x M sensor noise covariance. Default: [].
%       'MaxIterations' (integer): Maximum outer Stage-2 iterations. Default: 18.
%       'Tolerance' (double): Relative objective convergence tolerance. Default: 1e-5.
%       'NumSpectralModes' (integer): Number of manifold eigenmodes R. Default: 240.
%       'NumPatchModes' (integer): Number of intra-patch coherence modes P_K. Default: 100.
%       'NumGlobalModes' (integer): Number of global background modes K_glob. Default: 25.
%       'TauGrid' (vector): Coarse dictionary heat-kernel scales (mm^2). Default: [15, 75, 185].
%       'RhoGrid' (vector): Coarse dictionary coherence scales (mm^2). Default: [25, 6000].
%       'FPSCounts' (vector): Farthest-point centers per TauGrid scale. Default: [160, 80, 40].
%       'TauMax' (double): Upper bound on wavelet scale tau (mm^2). Default: 260.0.
%       'Tau0SoftLog' (double): Soft-log scale mapping pivot tau_0 (mm^2). Default: 15.0.
%       'RhoMin' (double): Lower bound on coherence scale rho (mm^2). Default: 5.0.
%       'RhoMax' (double): Upper bound on coherence scale rho (mm^2). Default: 20000.0.
%       'NeighborRadius' (double): Local geodesic support radius (mm). Default: 70.0.
%       'MaxLocalVertices' (integer): Cap on vertices per local cache. Default: 360.
%       'MinSourceDist' (double): Minimum separation between local sources (mm). Default: 22.0.
%       'SnapRadius' (double): Geodesic search radius for center snapping (mm). Default: 26.0.
%       'GlobalWarmupIters' (integer): Stage-1a global warmup iterations. Default: 8.
%       'BurnInIters' (integer): Stage-1b coarse dictionary burn-in iterations. Default: 35.
%       'MMInnerIters' (integer): Block-A CARE-EM / MM inner iterations. Default: 5.
%       'LBFGSInnerIters' (integer): Block-B1 projected L-BFGS iterations. Default: 6.
%       'KKTRecheckInterval' (integer): Period for Block-C KKT recheck. Default: 5.
%       'BetaGlobal' (double): Global Matern regularization strength. Default: 0.08.
%       'EpsLocal' (double): Local log-sum sparsity weight. Default: 0.28.
%       'DeltaLocal' (double): Local log-sum sparsity scale parameter. Default: 5e-4.
%       'PruneRelative' (double): Relative variance pruning threshold. Default: 1e-3.
%       'PruneAbsolute' (double): Absolute normalized variance pruning floor. Default: 1e-3.
%       'NoisePriorAlpha' (double): Inverse-Gamma shape for alpha_e. Default: 0.25.
%       'NoisePriorBeta' (double): Inverse-Gamma scale for alpha_e. Default: 0.25.
%       'Verbose' (logical): Display progress summary. Default: true.
%
%   Outputs:
%       Source_Estimate (double matrix): Nsources x Ntimepoints total source activity.
%       Parameters (struct): Detailed algorithm outputs and learned hyperparameters:
%           .OptionsPassed (struct): Parsed input options.
%           .J_global (matrix): Reconstructed global smooth background (N x T).
%           .J_local (matrix): Reconstructed localized wavelet activity (N x T).
%           .ActiveCenters (vector): Final vertex indices of active local wavelets.
%           .LearnedTaus (vector): Learned spatial scales tau_c (mm^2, 0 = focal).
%           .LearnedRhos (vector): Learned intra-patch coherence scales rho_c (mm^2).
%           .LearnedGammas (vector): Learned local sensor-normalized variances.
%           .GlobalCovariance_SigmaZ (matrix): Learned global spectral covariance.
%           .GlobalMaternParams (struct): Learned (.sigma_g2, .kappa, .nu).
%           .LearnedNoiseScale (double): Final noise covariance scale alpha_e.
%           .LearnedNoiseCovariance (matrix): Final scaled sensor noise covariance.
%           .CostHistory (vector): Joint negative log-evidence history across Stage 2.
%           .NumIterationsPerformed (integer): Number of Stage-2 outer iterations run.
%           .Diagnostics (struct): Monotonicity and snap/merge statistics.
%           .Precomputed (struct): Reusable mesh graph, spectrum, and Chebyshev operators.

%% --- Input Parsing ---
p = inputParser;
p.CaseSensitive = false;

addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'NoiseCovariance', [], @(x) isempty(x) || (isnumeric(x) && ismatrix(x) && size(x,1) == size(x,2)));
addParameter(p, 'MaxIterations', 18, @(x) isscalar(x) && x > 0);
addParameter(p, 'Tolerance', 1e-5, @(x) isscalar(x) && x > 0);
addParameter(p, 'NumSpectralModes', 240, @(x) isscalar(x) && x > 0);
addParameter(p, 'NumPatchModes', 100, @(x) isscalar(x) && x > 0);
addParameter(p, 'NumGlobalModes', 25, @(x) isscalar(x) && x > 0);
addParameter(p, 'TauGrid', [15, 75, 185], @(x) isnumeric(x) && isvector(x));
addParameter(p, 'RhoGrid', [25, 6000], @(x) isnumeric(x) && isvector(x));
addParameter(p, 'FPSCounts', [160, 80, 40], @(x) isnumeric(x) && isvector(x));
addParameter(p, 'TauMax', 260.0, @(x) isscalar(x) && x > 0);
addParameter(p, 'Tau0SoftLog', 15.0, @(x) isscalar(x) && x > 0);
addParameter(p, 'RhoMin', 5.0, @(x) isscalar(x) && x > 0);
addParameter(p, 'RhoMax', 20000.0, @(x) isscalar(x) && x > 0);
addParameter(p, 'NeighborRadius', 70.0, @(x) isscalar(x) && x > 0);
addParameter(p, 'MaxLocalVertices', 360, @(x) isscalar(x) && x > 0);
addParameter(p, 'MinSourceDist', 22.0, @(x) isscalar(x) && x > 0);
addParameter(p, 'SnapRadius', 26.0, @(x) isscalar(x) && x > 0);
addParameter(p, 'GlobalWarmupIters', 8, @(x) isscalar(x) && x >= 0);
addParameter(p, 'BurnInIters', 35, @(x) isscalar(x) && x >= 0);
addParameter(p, 'MMInnerIters', 5, @(x) isscalar(x) && x > 0);
addParameter(p, 'LBFGSInnerIters', 6, @(x) isscalar(x) && x > 0);
addParameter(p, 'KKTRecheckInterval', 5, @(x) isscalar(x) && x > 0);
addParameter(p, 'BetaGlobal', 0.08, @(x) isscalar(x) && x > 0);
addParameter(p, 'EpsLocal', 0.28, @(x) isscalar(x) && x >= 0);
addParameter(p, 'DeltaLocal', 5e-4, @(x) isscalar(x) && x > 0);
addParameter(p, 'PruneRelative', 1e-3, @(x) isscalar(x) && x >= 0);
addParameter(p, 'PruneAbsolute', 1e-3, @(x) isscalar(x) && x >= 0);
addParameter(p, 'NoisePriorAlpha', 0.25, @(x) isscalar(x) && x >= 0);
addParameter(p, 'NoisePriorBeta', 0.25, @(x) isscalar(x) && x >= 0);
addParameter(p, 'Verbose', true, @(x) islogical(x) || isnumeric(x));

try
    parse(p, Data, L, sourceSpaceInfo, varargin{:});
catch ME
    disp('Error parsing inputs for seal_MSWavelet_v43:');
    rethrow(ME);
end

opts = p.Results;
Parameters.OptionsPassed = opts;

%% --- Dimensions, Scaling & Noise Covariance Initialization ---
[M, T] = size(Data);
[M_L, N] = size(L);
if M_L ~= M
    error('seal_MSWavelet_v43:DimMismatch', 'Data and L must have the same number of channels.');
end
if length(opts.FPSCounts) ~= length(opts.TauGrid)
    error('seal_MSWavelet_v43:GridMismatch', 'FPSCounts must match the length of TauGrid.');
end

C_hat_raw = (Data * Data') / T;
scale_y   = sqrt(max(trace(C_hat_raw) / M, 1e-24));
scale_L   = sqrt(max(sum(L(:).^2) / (M * N), 1e-24));

Y_n   = Data / scale_y;
L_n   = L / scale_L;
C_hat = (Y_n * Y_n') / T;

if isempty(opts.NoiseCovariance)
    Sigma_E0 = 0.10 * (trace(C_hat_raw) / M) * eye(M);
    a_e = 1e-4;
    b_e = 1e-4;
else
    if size(opts.NoiseCovariance, 1) ~= M
        error('seal_MSWavelet_v43:NoiseDimMismatch', 'NoiseCovariance must be Nchannels x Nchannels.');
    end
    Sigma_E0 = 0.5 * (opts.NoiseCovariance + opts.NoiseCovariance');
    a_e = opts.NoisePriorAlpha;
    b_e = opts.NoisePriorBeta;
end
SE0 = 0.5 * (Sigma_E0 + Sigma_E0') / (scale_y^2);

%% --- Geometry, Manifold Spectrum & Chebyshev Operator Preparation ---
if opts.Verbose
    fprintf('Running MS-Wavelet-v4.3 (M=%d, N=%d, T=%d)...\n', M, N, T);
end

pre = prepare_geometry_and_operators_v43(sourceSpaceInfo, N, opts);
V_mm   = pre.V_mm;
G_mesh = pre.G_mesh;
Phi_R  = pre.Phi_R;
lam_R  = pre.lam_R;
cheb   = pre.cheb;

R_eff   = size(Phi_R, 2);
P_K     = min(opts.NumPatchModes, R_eff);
K_glob  = min(opts.NumGlobalModes, R_eff);
lam_P   = lam_R(1:P_K);

% Marchenko-Pastur finite-sample sparsity adaptation
eta_T     = max(1.0, (1.0 + sqrt(M / T)) / (1.0 + sqrt(M / 600.0)));
eps_loc   = opts.EpsLocal * eta_T;
delta_loc = opts.DeltaLocal;

% Observable global low-frequency manifold basis
A_raw    = L_n * Phi_R(:, 1:K_glob);
a_norms  = sqrt(sum(A_raw.^2, 1))';
obs_mask = (lam_R(1:K_glob) > 1e-10) & (a_norms > 1e-2 * max(a_norms));
if ~any(obs_mask)
    obs_mask = (lam_R(1:K_glob) > 1e-10);
end
Phi_obs = Phi_R(:, 1:K_glob); Phi_obs = Phi_obs(:, obs_mask);
lam_obs = lam_R(1:K_glob);    lam_obs = lam_obs(obs_mask);
A       = A_raw(:, obs_mask);

% Sensor-trace-normalized focal reference dictionary
l_sq_norm = max(sum(L_n.^2, 1)' / M, 1e-18);
L_tilde   = L_n ./ sqrt(l_sq_norm)';

% Multi-scale coarse Chebyshev wavelet dictionary
[dict_centers, dict_taus, dict_rhos, C_dict_flat] = build_coarse_dict_v43( ...
    V_mm, G_mesh, L_n, Phi_R, P_K, lam_P, cheb, opts);
P_dict = size(C_dict_flat, 2);

% Energy-balanced initialization
kappa     = 0.08;
nu        = 1.5;
raw_p     = (kappa^2 + lam_obs) .^ (-nu);
sigma_g2  = 0.35 / max(sum(raw_p .* sum(A.^2, 1)') / M, 1e-18);
m_k       = sigma_g2 * raw_p;
Sigma_Z   = diag(m_k);
gamma_d   = (0.45 / P_dict) * ones(P_dict, 1);
alpha_e   = 1.0;

beta_g    = opts.BetaGlobal;
eta_k0    = log(kappa);
eta_v0    = log(max(nu - 1.0, 1e-3));
beta_geom = 1e-3;
tau0      = opts.Tau0SoftLog;
u_max     = log(1.0 + opts.TauMax / tau0);
rho_mid   = sqrt(opts.RhoMin * opts.RhoMax);

%% --- Stage 1a: Global Smooth Background Warmup ---
for it = 1:opts.GlobalWarmupIters
    Sigma_Y = alpha_e * SE0 + A * Sigma_Z * A' + reshape(C_dict_flat * gamma_d, M, M);
    [C_chol, S_inv, ~] = safe_chol_inv_v43(Sigma_Y);
    Sigma_Z = care_em_update_global_v43(Sigma_Z, m_k, A, C_chol, S_inv * C_hat * S_inv, beta_g);
    [sigma_g2, kappa, nu, m_k] = update_matern_profile_v43(Sigma_Z, lam_obs, kappa, nu, ...
        beta_g, beta_geom, eta_k0, eta_v0);
end

%% --- Stage 1b: Joint Global + Coarse Chebyshev Wavelet Burn-In ---
for it = 1:opts.BurnInIters
    Sigma_Y = alpha_e * SE0 + A * Sigma_Z * A' + reshape(C_dict_flat * gamma_d, M, M);
    [C_chol, S_inv, ~] = safe_chol_inv_v43(Sigma_Y);
    Sigma_Z = care_em_update_global_v43(Sigma_Z, m_k, A, C_chol, S_inv * C_hat * S_inv, beta_g);
    [sigma_g2, kappa, nu, m_k] = update_matern_profile_v43(Sigma_Z, lam_obs, kappa, nu, ...
        beta_g, beta_geom, eta_k0, eta_v0);

    Sigma_Y = alpha_e * SE0 + A * Sigma_Z * A' + reshape(C_dict_flat * gamma_d, M, M);
    [~, S_inv, ~] = safe_chol_inv_v43(Sigma_Y);
    M_quad  = S_inv * C_hat * S_inv;
    gamma_d = gamma_d .* sqrt(max(C_dict_flat' * M_quad(:), 1e-18) ./ ...
        max(C_dict_flat' * S_inv(:) + eps_loc ./ (gamma_d + delta_loc), 1e-18));
    alpha_e = sqrt(max(alpha_e^2 * sum(sum(M_quad .* SE0)) + b_e, 1e-18) / ...
        max(sum(sum(S_inv .* SE0)) + a_e / alpha_e, 1e-18));
end

% Extract active local wavelets (with absolute variance floor + geodesic NMS)
keep_p = find(gamma_d > max(opts.PruneRelative * max(gamma_d), opts.PruneAbsolute));
[act_c, act_t, act_r, act_g] = geodesic_nms_merge_v43( ...
    G_mesh, dict_centers(keep_p), dict_taus(keep_p), dict_rhos(keep_p), gamma_d(keep_p), ...
    opts.MinSourceDist, 0.0, opts.TauMax, opts.RhoMin, opts.RhoMax);
wav_cache  = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, act_c, ...
    opts.NeighborRadius, opts.MaxLocalVertices);
C_act_flat = build_wavelet_covs_v43(wav_cache, cheb, lam_P, act_t, act_r, M);

% Stage 1c: Initial center shift snapping (tau=0 jump disabled until L-BFGS)
[act_c, act_t, act_r, act_g, wav_cache, C_act_flat, n_shifts_tot, n_jump0_tot, n_abs_tot] = ...
    snap_wavelet_v43(G_mesh, C_hat, alpha_e * SE0, A, Sigma_Z, L_n, L_tilde, ...
    Phi_R, P_K, cheb, lam_P, act_c, act_t, act_r, act_g, wav_cache, C_act_flat, ...
    eps_loc, delta_loc, beta_geom, rho_mid, 0.15, opts, false);

%% --- Stage 2: Main Alternating Optimization Loop ---
obj_hist = zeros(opts.MaxIterations, 1);
outer    = 0;

for outer = 1:opts.MaxIterations
    C_act_flat = build_wavelet_covs_v43(wav_cache, cheb, lam_P, act_t, act_r, M);
    eta_rho    = pack_box_log_v43(act_r, opts.RhoMin, opts.RhoMax);
    L_prev     = eval_obj_v43(C_hat, SE0, A, Sigma_Z, m_k, C_act_flat, alpha_e, act_g, ...
        kappa, nu, eta_rho, eta_k0, eta_v0, beta_g, beta_geom, a_e, b_e, eps_loc, delta_loc);

    % Block A: CARE-EM (global) + Convex-Bound MM (local variances & noise)
    for mm = 1:opts.MMInnerIters
        Sigma_Y = alpha_e * SE0 + A * Sigma_Z * A';
        if ~isempty(act_g), Sigma_Y = Sigma_Y + reshape(C_act_flat * act_g, M, M); end
        [C_chol, S_inv, ~] = safe_chol_inv_v43(Sigma_Y);
        Sigma_Z = care_em_update_global_v43(Sigma_Z, m_k, A, C_chol, S_inv * C_hat * S_inv, beta_g);
        [sigma_g2, kappa, nu, m_k] = update_matern_profile_v43(Sigma_Z, lam_obs, kappa, nu, ...
            beta_g, beta_geom, eta_k0, eta_v0);

        Sigma_Y = alpha_e * SE0 + A * Sigma_Z * A';
        if ~isempty(act_g), Sigma_Y = Sigma_Y + reshape(C_act_flat * act_g, M, M); end
        [~, S_inv, ~] = safe_chol_inv_v43(Sigma_Y);
        M_quad  = S_inv * C_hat * S_inv;
        if ~isempty(act_g)
            act_g = act_g .* sqrt(max(C_act_flat' * M_quad(:), 1e-18) ./ ...
                max(C_act_flat' * S_inv(:) + eps_loc ./ (act_g + delta_loc), 1e-18));
        end
        alpha_e = sqrt(max(alpha_e^2 * sum(sum(M_quad .* SE0)) + b_e, 1e-18) / ...
            max(sum(sum(S_inv .* SE0)) + a_e / alpha_e, 1e-18));
    end

    % Block B1: Projected Box-Constrained L-BFGS on (u_tau, eta_rho)
    C_num = length(act_g);
    if C_num > 0
        Sigma_Y_fixed = alpha_e * SE0 + A * Sigma_Z * A';
        u_tau0   = log(1.0 + max(act_t(:), 0.0) / tau0);
        eta_rho0 = pack_box_log_v43(act_r, opts.RhoMin, opts.RhoMax);
        x0 = [u_tau0; eta_rho0];
        lb = [zeros(C_num, 1); -12.0 * ones(C_num, 1)];
        ub = [u_max * ones(C_num, 1); 12.0 * ones(C_num, 1)];
        fn = @(xv) v43_wavelet_obj_and_grad(xv, C_hat, Sigma_Y_fixed, wav_cache, ...
            cheb, lam_P, act_g, beta_geom, tau0, opts.RhoMin, opts.RhoMax);
        [x_opt, ~] = run_projected_lbfgs_v43(fn, x0, lb, ub, opts.LBFGSInnerIters, 5);
        u_opt = x_opt(1:C_num);
        act_t = tau0 * (exp(u_opt) - 1.0);
        act_t(u_opt < 1e-9) = 0.0;
        [act_r, ~] = unpack_box_log_v43(x_opt(C_num + 1 : 2*C_num), opts.RhoMin, opts.RhoMax);
        C_act_flat = build_wavelet_covs_v43(wav_cache, cheb, lam_P, act_t, act_r, M);
    end

    % Block B2: Joint (Center, Scale) Snapping & Pairwise Geodesic Coalescence
    if outer <= 9 && mod(outer, 2) == 1
        [act_c, act_t, act_r, act_g, wav_cache, C_act_flat, ns, nj0, na] = ...
            snap_wavelet_v43(G_mesh, C_hat, alpha_e * SE0, A, Sigma_Z, L_n, L_tilde, ...
            Phi_R, P_K, cheb, lam_P, act_c, act_t, act_r, act_g, wav_cache, C_act_flat, ...
            eps_loc, delta_loc, beta_geom, rho_mid, 0.15, opts, true);
        n_shifts_tot = n_shifts_tot + ns;
        n_jump0_tot  = n_jump0_tot  + nj0;
        n_abs_tot    = n_abs_tot    + na;
    end

    % Block C: Monotonic Weak-Component Pruning & Scale-Adaptive KKT Recheck
    if ~isempty(act_g)
        cand_drop = find(act_g < max(opts.PruneRelative * max(act_g), 2e-4));
        for idx_d = sort(cand_drop(:)', 'descend')
            if act_g(idx_d) < 1e-7
                do_drop = true;
            else
                er_all = pack_box_log_v43(act_r, opts.RhoMin, opts.RhoMax);
                L_with = eval_obj_v43(C_hat, SE0, A, Sigma_Z, m_k, C_act_flat, alpha_e, act_g, ...
                    kappa, nu, er_all, eta_k0, eta_v0, beta_g, beta_geom, a_e, b_e, eps_loc, delta_loc);
                kt = true(length(act_g), 1); kt(idx_d) = false;
                L_wo = eval_obj_v43(C_hat, SE0, A, Sigma_Z, m_k, C_act_flat(:, kt), alpha_e, act_g(kt), ...
                    kappa, nu, er_all(kt), eta_k0, eta_v0, beta_g, beta_geom, a_e, b_e, eps_loc, delta_loc);
                do_drop = (L_wo <= L_with + 1e-6);
            end
            if do_drop
                act_c(idx_d) = []; act_t(idx_d) = []; act_r(idx_d) = []; act_g(idx_d) = [];
                wav_cache(idx_d) = []; C_act_flat(:, idx_d) = [];
                act_c = act_c(:); act_t = act_t(:); act_r = act_r(:); act_g = act_g(:);
            end
        end
    end

    if mod(outer, opts.KKTRecheckInterval) == 0 && outer < opts.MaxIterations
        Sigma_Y = alpha_e * SE0 + A * Sigma_Z * A';
        if ~isempty(act_g), Sigma_Y = Sigma_Y + reshape(C_act_flat * act_g, M, M); end
        [~, S_inv, ld_old] = safe_chol_inv_v43(Sigma_Y);
        M_quad     = S_inv * C_hat * S_inv;
        G          = S_inv - M_quad;
        L_data_old = ld_old + sum(sum(S_inv .* C_hat));

        [lam_0, dL_0] = solve_exact_1d_focal_v43( ...
            max(sum((S_inv  * L_tilde) .* L_tilde, 1)', 1e-18), ...
            max(sum((M_quad * L_tilde) .* L_tilde, 1)', 0.0), eps_loc, delta_loc);
        if ~isempty(act_c)
            D_ex0 = safe_geo_dist_v43(G_mesh, act_c);
            for j = 1:length(act_c)
                dL_0(D_ex0(j, :)' < max(12.0, 2.0 * sqrt(act_t(j)) + 4.0)) = 0;
            end
        end
        [best_dL0, idx_add_0] = min(dL_0);

        delta_kkt_p = -(C_dict_flat' * G(:)) - eps_loc / delta_loc;
        if ~isempty(act_c)
            D_ex = safe_geo_dist_v43(G_mesh, act_c, dict_centers);
            for j = 1:length(act_c)
                delta_kkt_p(D_ex(j, :)' < max(opts.MinSourceDist, 1.8 * sqrt(act_t(j)) + 4.0)) = -inf;
            end
        end
        [mv_p, idx_add_p] = max(delta_kkt_p);

        if best_dL0 < -0.35 && lam_0(idx_add_0) > 5e-4
            act_c = [act_c(:); idx_add_0]; act_t = [act_t(:); 0.0];
            act_r = [act_r(:); rho_mid];   act_g = [act_g(:); lam_0(idx_add_0)];
            lc_n  = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, idx_add_0, ...
                opts.NeighborRadius, opts.MaxLocalVertices);
            wav_cache  = [wav_cache, lc_n]; %#ok<AGROW>
            C_act_flat = [C_act_flat, build_wavelet_covs_v43(lc_n, cheb, lam_P, 0.0, rho_mid, M)]; %#ok<AGROW>
        elseif mv_p > 1e-2
            C_try = reshape(C_dict_flat(:, idx_add_p), M, M);
            z_add = C_dict_flat(:, idx_add_p)' * S_inv(:);
            g_try = max(0.15 * mv_p / max(z_add^2, 1e-8), 5e-4);
            for mm_k = 1:4
                [~, Sti, ~] = safe_chol_inv_v43(Sigma_Y + g_try * C_try);
                Mt    = Sti * C_hat * Sti;
                g_try = g_try * sqrt(max(sum(sum(Mt .* C_try)), 1e-18) / ...
                    max(sum(sum(Sti .* C_try)) + eps_loc / (g_try + delta_loc), 1e-18));
            end
            [~, Sti, ldt] = safe_chol_inv_v43(Sigma_Y + g_try * C_try);
            r_try  = clip_val_v43(dict_rhos(idx_add_p), opts.RhoMin * 1.05, opts.RhoMax * 0.95);
            er_try = pack_box_log_v43(r_try, opts.RhoMin, opts.RhoMax);
            dL_add = (ldt + sum(sum(Sti .* C_hat)) - L_data_old) ...
                   + eps_loc * log(1 + g_try / delta_loc) + 0.5 * beta_geom * er_try^2;
            if dL_add < -0.20
                new_vc = dict_centers(idx_add_p);
                t_try  = clip_val_v43(dict_taus(idx_add_p), 0.0, opts.TauMax * 0.95);
                act_c  = [act_c(:); new_vc]; act_t = [act_t(:); t_try];
                act_r  = [act_r(:); r_try];  act_g = [act_g(:); g_try];
                lc_n   = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, new_vc, ...
                    opts.NeighborRadius, opts.MaxLocalVertices);
                wav_cache  = [wav_cache, lc_n]; %#ok<AGROW>
                C_act_flat = [C_act_flat, build_wavelet_covs_v43(lc_n, cheb, lam_P, t_try, r_try, M)]; %#ok<AGROW>
            end
        end
    end

    eta_rho = pack_box_log_v43(act_r, opts.RhoMin, opts.RhoMax);
    L_curr  = eval_obj_v43(C_hat, SE0, A, Sigma_Z, m_k, C_act_flat, alpha_e, act_g, ...
        kappa, nu, eta_rho, eta_k0, eta_v0, beta_g, beta_geom, a_e, b_e, eps_loc, delta_loc);
    obj_hist(outer) = L_curr;

    rel_change = abs(L_prev - L_curr) / max(abs(L_prev), 1e-12);
    if opts.Verbose && mod(outer, 5) == 0
        fprintf('  Iter %2d: Obj = %.4f, RelChange = %.2e, |Local| = %d (focal: %d)\n', ...
            outer, L_curr, rel_change, length(act_c), sum(act_t < 1.0));
    end
    if outer > 6 && rel_change < opts.Tolerance
        obj_hist = obj_hist(1:outer);
        if opts.Verbose, fprintf('Convergence reached at iter %d.\n', outer); end
        break;
    end
end

%% --- Stage 3: Matrix-Free Two-Component Posterior Reconstruction ---
C_act_flat = build_wavelet_covs_v43(wav_cache, cheb, lam_P, act_t, act_r, M);
Sigma_Y    = alpha_e * SE0 + A * Sigma_Z * A';
if ~isempty(act_g), Sigma_Y = Sigma_Y + reshape(C_act_flat * act_g, M, M); end
[C_chol, ~, ~] = safe_chol_inv_v43(Sigma_Y);
W_Y     = C_chol' \ (C_chol \ Y_n);
restore = scale_y / scale_L;

J_global = restore * (Phi_obs * (Sigma_Z * (A' * W_Y)));
J_local  = zeros(N, T);
for c = 1:length(act_c)
    lc  = wav_cache(c);
    m_c = lc.B_loc * cheb_heat_coeffs_v43(0.5 * act_t(c) * cheb.lam_max, cheb.K_poly);
    V_c = m_c .* (lc.PhiP_loc .* exp(-0.5 * act_r(c) * lam_P)');
    F_c = lc.L_loc * V_c;
    S_c = max(sum(F_c(:).^2) / M, 1e-24);
    J_local(lc.idx, :) = J_local(lc.idx, :) + restore * (act_g(c) / S_c) * (V_c * (F_c' * W_Y));
end

Source_Estimate = J_global + J_local;

%% --- Populate Output Parameters Struct ---
diffs = diff(obj_hist);
if isempty(diffs), max_inc = 0.0; else, max_inc = max(diffs); end

Parameters.J_global               = J_global;
Parameters.J_local                = J_local;
Parameters.ActiveCenters          = act_c;
Parameters.LearnedTaus            = act_t;
Parameters.LearnedRhos            = act_r;
Parameters.LearnedGammas          = act_g;
Parameters.GlobalCovariance_SigmaZ = Sigma_Z;
Parameters.GlobalMaternParams     = struct('sigma_g2', sigma_g2, 'kappa', kappa, 'nu', nu);
Parameters.LearnedNoiseScale      = alpha_e;
Parameters.LearnedNoiseCovariance = alpha_e * Sigma_E0;
Parameters.CostHistory            = obj_hist;
Parameters.NumIterationsPerformed = outer;
Parameters.Diagnostics            = struct('max_obj_inc', max_inc, ...
    'n_shifts', n_shifts_tot, 'n_jump0', n_jump0_tot, 'n_abs', n_abs_tot, ...
    'UnitScaleToMM', pre.unit_scale);
Parameters.Precomputed            = pre;

end

%% ========================================================================
%  Local Helper Functions for seal_MSWavelet_v43
% =========================================================================
function pre = prepare_geometry_and_operators_v43(sourceSpaceInfo, N, opts)
if isfield(sourceSpaceInfo, 'Precomputed') && isstruct(sourceSpaceInfo.Precomputed) ...
        && isfield(sourceSpaceInfo.Precomputed, 'cheb') ...
        && size(sourceSpaceInfo.Precomputed.V_mm, 1) == N
    pre = sourceSpaceInfo.Precomputed;
    return;
end

if ~isfield(sourceSpaceInfo, 'Vertices') || size(sourceSpaceInfo.Vertices, 1) ~= N
    error('seal_MSWavelet_v43:MissingVertices', ...
        'sourceSpaceInfo.Vertices (N x 3) is required and must match size(L, 2).');
end

V = double(sourceSpaceInfo.Vertices);
rad_est = max(sqrt(sum((V - mean(V, 1)).^2, 2)));
if rad_est < 2.0
    unit_scale = 1000.0; % Convert meters -> millimeters
else
    unit_scale = 1.0;
end
V_mm = V * unit_scale;

if isfield(sourceSpaceInfo, 'Faces') && ~isempty(sourceSpaceInfo.Faces)
    F = double(sourceSpaceInfo.Faces);
    [L_cot, M_area] = compute_cotangent_laplacian_v43(V_mm, F);
    E = unique(sort([F(:,1), F(:,2); F(:,2), F(:,3); F(:,3), F(:,1)], 2), 'rows');
    G_mesh = graph(E(:,1), E(:,2), sqrt(sum((V_mm(E(:,1),:) - V_mm(E(:,2),:)).^2, 2)), N);
elseif isfield(sourceSpaceInfo, 'VertConn') && ~isempty(sourceSpaceInfo.VertConn)
    [u, v] = find(triu(sourceSpaceInfo.VertConn, 1));
    d_uv   = max(sqrt(sum((V_mm(u,:) - V_mm(v,:)).^2, 2)), 1e-6);
    G_mesh = graph(u, v, d_uv, N);
    w_eq   = (1.0 / sqrt(3.0)) * ones(length(u), 1);
    W      = sparse([u; v], [v; u], [w_eq; w_eq], N, N);
    L_cot  = spdiags(sum(W, 2), 0, N, N) - W;
    deg    = max(accumarray([u; v], 1.0, [N, 1]), 1.0);
    h2_avg = accumarray([u; v], [d_uv.^2; d_uv.^2], [N, 1]) ./ deg;
    M_area = spdiags(max((sqrt(3.0) / 2.0) * h2_avg, 1e-12), 0, N, N);
else
    error('seal_MSWavelet_v43:MissingMesh', ...
        'sourceSpaceInfo must provide .Faces (recommended) or .VertConn.');
end

inv_sqrt_m = 1.0 ./ sqrt(diag(M_area));
D_inv_sqrt = spdiags(inv_sqrt_m, 0, N, N);
L_norm     = D_inv_sqrt * L_cot * D_inv_sqrt;
L_norm     = 0.5 * (L_norm + L_norm');

R_use = min(opts.NumSpectralModes, N - 2);
[U_R, D_R]   = eigs(L_norm, R_use, -1e-6);
[lam_R, ord] = sort(max(real(diag(D_R)), 0.0), 'ascend');
Phi_R        = inv_sqrt_m .* real(U_R(:, ord));

lam_max = real(eigs(L_norm, 1, 'la')) * 1.01;
L_cheb  = (2.0 / lam_max) * L_norm - speye(N);
K_poly  = max(24, min(45, ceil(4.5 * sqrt(0.5 * opts.TauMax * lam_max)) + 8));
cheb    = struct('L_cheb', L_cheb, 'inv_sqrt_m', inv_sqrt_m, 'lam_max', lam_max, 'K_poly', K_poly);

pre = struct('V_mm', V_mm, 'unit_scale', unit_scale, 'G_mesh', G_mesh, ...
             'Phi_R', Phi_R, 'lam_R', lam_R, 'cheb', cheb);
end

function [dict_centers, dict_taus, dict_rhos, C_dict_flat] = build_coarse_dict_v43( ...
    V_mm, G_mesh, L_n, Phi_R, P_K, lam_P, cheb, opts)
M = size(L_n, 1); N = size(V_mm, 1);
dict_centers = zeros(0, 1); dict_taus = zeros(0, 1); dict_rhos = zeros(0, 1);
C_cells = {};
for s = 1:length(opts.TauGrid)
    tau_s = opts.TauGrid(s);
    V_s   = farthest_point_sampling_v43(V_mm, min(opts.FPSCounts(s), N));
    n_s   = length(V_s);
    M_heat_s = eval_cheb_heat_batch_v43(cheb, V_s, tau_s);
    D_geo_s  = safe_geo_dist_v43(G_mesh, V_s);
    idx_cells = cell(n_s, 1);
    for i = 1:n_s
        d_row = D_geo_s(i, :); idx = find(d_row <= opts.NeighborRadius);
        if length(idx) > opts.MaxLocalVertices
            [~, ord] = sort(d_row(idx), 'ascend'); idx = idx(ord(1:opts.MaxLocalVertices));
        end
        idx_cells{i} = idx(:);
    end
    for r = 1:length(opts.RhoGrid)
        rho_r = opts.RhoGrid(r); w_rho = exp(-0.5 * rho_r * lam_P);
        C_blk = zeros(M * M, n_s);
        for i = 1:n_s
            idx = idx_cells{i}; m_i = M_heat_s(idx, i);
            F_i = (L_n(:, idx) .* m_i') * (Phi_R(idx, 1:P_K) .* w_rho');
            S_i = max(sum(F_i(:).^2) / M, 1e-24);
            C_blk(:, i) = reshape((F_i * F_i') / S_i, [], 1);
        end
        dict_centers   = [dict_centers; V_s(:)]; %#ok<AGROW>
        dict_taus      = [dict_taus; repmat(tau_s, n_s, 1)]; %#ok<AGROW>
        dict_rhos      = [dict_rhos; repmat(rho_r, n_s, 1)]; %#ok<AGROW>
        C_cells{end+1} = C_blk; %#ok<AGROW>
    end
end
C_dict_flat = cat(2, C_cells{:});
end

function [act_c, act_t, act_r, act_g, wav_cache, C_act_flat, n_shifts, n_jump0, n_abs] = ...
    snap_wavelet_v43(G_mesh, C_hat, Sigma_E, A, Sigma_Z, L_n, L_tilde, ...
    Phi_R, P_K, cheb, lam_P, act_c, act_t, act_r, act_g, wav_cache, C_act_flat, ...
    eps_loc, delta_loc, beta_geom, rho_mid, thresh_0, opts, allow_tau0)

M = size(C_hat, 1); C_num = length(act_c);
n_shifts = 0; n_jump0 = 0; n_abs = 0;
if C_num == 0, return; end
Sigma_base = Sigma_E + A * Sigma_Z * A';

for c = 1:C_num
    vc = act_c(c); gam_c = act_g(c); tau_c = act_t(c); rho_c = act_r(c);
    other = [1:c-1, c+1:C_num];
    Sigma_0 = Sigma_base;
    if ~isempty(other), Sigma_0 = Sigma_0 + reshape(C_act_flat(:, other) * act_g(other), M, M); end
    [~, S0_inv, ld0] = safe_chol_inv_v43(Sigma_0);
    M0 = S0_inv * C_hat * S0_inv; L0 = ld0 + sum(sum(S0_inv .* C_hat));

    [~, Sci, ldc] = safe_chol_inv_v43(Sigma_0 + gam_c * reshape(C_act_flat(:, c), M, M));
    eta_rc = pack_box_log_v43(rho_c, opts.RhoMin, opts.RhoMax);
    dL_cur = (ldc + sum(sum(Sci .* C_hat)) - L0) + eps_loc * log(1 + gam_c / delta_loc) + 0.5 * beta_geom * eta_rc^2;

    d_vc = distances(G_mesh, vc);
    can_jump0 = allow_tau0;
    if can_jump0 && ~isempty(other)
        d_c_o  = safe_geo_dist_v43(G_mesh, vc, act_c(other));
        foot_o = 2.0 * sqrt(act_t(other)) + 4.0;
        if any((d_c_o(:) < foot_o(:)) & (act_t(other) >= 20.0) & (act_g(other) > 1.2 * gam_c))
            can_jump0 = false;
        end
    end

    best_dL0 = inf; best_v0 = vc; best_g0 = 0.0;
    if can_jump0
        cand_v0 = find(d_vc <= opts.SnapRadius);
        if ~isempty(other) && ~isempty(cand_v0)
            D_o0  = safe_geo_dist_v43(G_mesh, act_c(other), cand_v0);
            ex_r0 = max(10.0, 1.8 * sqrt(act_t(other)));
            if tau_c <= 1e-9
                strong_o = (act_t(other) >= 20.0) & (act_g(other) > gam_c);
                ex_r0(~strong_o) = 5.0;
            end
            cand_v0 = cand_v0(~any(D_o0 < ex_r0(:), 1));
        end
        if ~isempty(cand_v0)
            L_cand = L_tilde(:, cand_v0);
            [lam_opt, dL0_vec] = solve_exact_1d_focal_v43( ...
                max(sum((S0_inv * L_cand) .* L_cand, 1)', 1e-18), ...
                max(sum((M0     * L_cand) .* L_cand, 1)', 0.0), eps_loc, delta_loc);
            [dL0_min, bi0] = min(dL0_vec);
            if lam_opt(bi0) > 1e-5, best_dL0 = dL0_min; best_v0 = cand_v0(bi0); best_g0 = lam_opt(bi0); end
        end
    end

    best_dLs = inf; best_vs = vc; best_gs = gam_c; best_lcs = []; best_Cs = [];
    cand_shift = find(d_vc > 0 & d_vc <= opts.SnapRadius);
    if ~isempty(other) && ~isempty(cand_shift)
        cand_shift = cand_shift(min(safe_geo_dist_v43(G_mesh, act_c(other), cand_shift), [], 1) >= opts.MinSourceDist);
    end
    if tau_c > 1e-9 && ~isempty(cand_shift)
        lc = wav_cache(c); Psi_c = lc.PhiP_loc .* exp(-0.5 * rho_c * lam_P)';
        M_cand = eval_cheb_heat_batch_v43(cheb, cand_shift, tau_c); M_loc = M_cand(lc.idx, :);
        L_fast_best = inf; v_fast = vc;
        for k = 1:length(cand_shift)
            F_try = (lc.L_loc .* M_loc(:, k)') * Psi_c; S_try = max(sum(F_try(:).^2) / M, 1e-24);
            [~, Sti, ldt] = safe_chol_inv_v43(Sigma_0 + (gam_c / S_try) * (F_try * F_try'));
            Lt = ldt + sum(sum(Sti .* C_hat));
            if Lt < L_fast_best, L_fast_best = Lt; v_fast = cand_shift(k); end
        end
        if v_fast ~= vc
            lc_s = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, v_fast, opts.NeighborRadius, opts.MaxLocalVertices);
            C_sv = build_wavelet_covs_v43(lc_s, cheb, lam_P, tau_c, rho_c, M); C_sm = reshape(C_sv, M, M);
            g_s  = gam_c;
            for mm_s = 1:3
                [~, Sti, ~] = safe_chol_inv_v43(Sigma_0 + g_s * C_sm); Mt = Sti * C_hat * Sti;
                g_s = g_s * sqrt(max(sum(sum(Mt .* C_sm)), 1e-18) / max(sum(sum(Sti .* C_sm)) + eps_loc / (g_s + delta_loc), 1e-18));
            end
            [~, Sti, ldt] = safe_chol_inv_v43(Sigma_0 + g_s * C_sm);
            best_dLs = (ldt + sum(sum(Sti .* C_hat)) - L0) + eps_loc * log(1 + g_s / delta_loc) + 0.5 * beta_geom * eta_rc^2;
            best_vs = v_fast; best_gs = g_s; best_lcs = lc_s; best_Cs = C_sv;
        end
    end

    if tau_c <= 1e-9, th0_cur = 1e-4; else, th0_cur = thresh_0; end
    if best_dL0 < min(dL_cur, best_dLs) - th0_cur
        if best_v0 ~= vc
            wav_cache(c) = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, best_v0, opts.NeighborRadius, opts.MaxLocalVertices);
            act_c(c) = best_v0;
        end
        act_t(c) = 0.0; act_r(c) = rho_mid; act_g(c) = best_g0;
        C_act_flat(:, c) = build_wavelet_covs_v43(wav_cache(c), cheb, lam_P, 0.0, rho_mid, M);
        if tau_c > 1e-9 || best_v0 ~= vc, n_jump0 = n_jump0 + 1; end
    elseif best_dLs < dL_cur - 1e-4
        act_c(c) = best_vs; act_g(c) = best_gs; wav_cache(c) = best_lcs; C_act_flat(:, c) = best_Cs;
        n_shifts = n_shifts + 1;
    end
end

% Pairwise Geodesic Coalescence (with 36-vertex corridor cap)
merged = true;
while merged && length(act_c) >= 2
    merged = false; C_cur = length(act_c); D_pair = safe_geo_dist_v43(G_mesh, act_c, act_c);
    pairs = zeros(0, 3);
    for i = 1:C_cur-1
        for j = i+1:C_cur
            r_merge = max(36.0, 2.0 * sqrt(max(act_t(i), act_t(j))) + 6.0);
            if D_pair(i, j) <= r_merge, pairs(end+1, :) = [i, j, D_pair(i, j)]; end %#ok<AGROW>
        end
    end
    if isempty(pairs), break; end
    [~, ord_p] = sort(pairs(:, 3), 'ascend'); pairs = pairs(ord_p, :);

    for p = 1:size(pairs, 1)
        i = pairs(p, 1); j = pairs(p, 2);
        keep_rest = true(C_cur, 1); keep_rest([i, j]) = false;
        Sigma_0 = Sigma_base;
        if any(keep_rest), Sigma_0 = Sigma_0 + reshape(C_act_flat(:, keep_rest) * act_g(keep_rest), M, M); end
        [~, S0_inv, ld0] = safe_chol_inv_v43(Sigma_0); M0 = S0_inv * C_hat * S0_inv; L0 = ld0 + sum(sum(S0_inv .* C_hat));

        Sigma_pair = Sigma_0 + act_g(i) * reshape(C_act_flat(:, i), M, M) + act_g(j) * reshape(C_act_flat(:, j), M, M);
        [~, Sp_inv, ldp] = safe_chol_inv_v43(Sigma_pair);
        eta_ri = pack_box_log_v43(act_r(i), opts.RhoMin, opts.RhoMax);
        eta_rj = pack_box_log_v43(act_r(j), opts.RhoMin, opts.RhoMax);
        dL_pair = (ldp + sum(sum(Sp_inv .* C_hat)) - L0) ...
                + eps_loc * (log(1 + act_g(i) / delta_loc) + log(1 + act_g(j) / delta_loc)) ...
                + 0.5 * beta_geom * (eta_ri^2 + eta_rj^2);

        d_ij     = safe_geo_dist_v43(G_mesh, [act_c(i); act_c(j)]);
        d_ij_min = min(d_ij, [], 1);
        cand_m   = find(d_ij_min <= 18.0);
        if any(keep_rest) && ~isempty(cand_m)
            cand_m = cand_m(min(safe_geo_dist_v43(G_mesh, act_c(keep_rest), cand_m), [], 1) >= 12.0);
        end
        if length(cand_m) > 36
            [~, ord_m] = sort(d_ij_min(cand_m), 'ascend');
            cand_m = cand_m(ord_m(1:36));
        end
        if isempty(cand_m), continue; end

        best_dL_m0 = inf; best_v_m0 = cand_m(1); best_g_m0 = 0.0;
        if allow_tau0
            L_cm = L_tilde(:, cand_m);
            [lam_m0, dL_m0_vec] = solve_exact_1d_focal_v43( ...
                max(sum((S0_inv * L_cm) .* L_cm, 1)', 1e-18), ...
                max(sum((M0     * L_cm) .* L_cm, 1)', 0.0), eps_loc, delta_loc);
            [dL0_min, bi0] = min(dL_m0_vec);
            if lam_m0(bi0) > 1e-5, best_dL_m0 = dL0_min; best_v_m0 = cand_m(bi0); best_g_m0 = lam_m0(bi0); end
        end

        if act_g(i) >= act_g(j), p_dom = i; p_sub = j; else, p_dom = j; p_sub = i; end
        shapes = zeros(0, 2);
        if act_t(p_dom) >= 10.0, shapes(end+1, :) = [act_t(p_dom), act_r(p_dom)]; end %#ok<AGROW>
        if act_t(p_sub) >= 10.0 && abs(act_t(p_sub) - act_t(p_dom)) > 15.0
            shapes(end+1, :) = [act_t(p_sub), act_r(p_sub)]; %#ok<AGROW>
        end
        if max(act_t(i), act_t(j)) >= 10.0
            shapes(end+1, :) = [clip_val_v43(1.35 * max(act_t(i), act_t(j)), 15.0, opts.TauMax * 0.9), max(act_r(i), act_r(j))]; %#ok<AGROW>
        end
        if isempty(shapes), shapes = [60.0, 6000.0]; end

        u_idx = unique([wav_cache(i).idx; wav_cache(j).idx]);
        L_u = L_n(:, u_idx); PhiP_u = Phi_R(u_idx, 1:P_K); g_init = act_g(i) + act_g(j);
        best_dL_mp = inf; best_vm = cand_m(1); best_tm = 0; best_rm = rho_mid;
        best_gm = 0; best_lcm = []; best_Cm = [];

        for sh = 1:size(shapes, 1)
            t_try = shapes(sh, 1); r_try = shapes(sh, 2);
            M_cm = eval_cheb_heat_batch_v43(cheb, cand_m, t_try); M_u = M_cm(u_idx, :);
            Psi_u = PhiP_u .* exp(-0.5 * r_try * lam_P)';
            L_fb = inf; v_fast = cand_m(1);
            for k = 1:length(cand_m)
                F_try = (L_u .* M_u(:, k)') * Psi_u; S_try = max(sum(F_try(:).^2) / M, 1e-24);
                [~, Sti, ldt] = safe_chol_inv_v43(Sigma_0 + (g_init / S_try) * (F_try * F_try'));
                Lt = ldt + sum(sum(Sti .* C_hat));
                if Lt < L_fb, L_fb = Lt; v_fast = cand_m(k); end
            end
            lc_m = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, v_fast, opts.NeighborRadius, opts.MaxLocalVertices);
            C_mv = build_wavelet_covs_v43(lc_m, cheb, lam_P, t_try, r_try, M); C_mm = reshape(C_mv, M, M);
            g_m  = g_init;
            for mm_m = 1:5
                [~, Sti, ~] = safe_chol_inv_v43(Sigma_0 + g_m * C_mm); Mt = Sti * C_hat * Sti;
                g_m = g_m * sqrt(max(sum(sum(Mt .* C_mm)), 1e-18) / max(sum(sum(Sti .* C_mm)) + eps_loc / (g_m + delta_loc), 1e-18));
            end
            [~, Sti, ldt] = safe_chol_inv_v43(Sigma_0 + g_m * C_mm);
            eta_rm = pack_box_log_v43(r_try, opts.RhoMin, opts.RhoMax);
            dL_mp  = (ldt + sum(sum(Sti .* C_hat)) - L0) + eps_loc * log(1 + g_m / delta_loc) + 0.5 * beta_geom * eta_rm^2;
            if dL_mp < best_dL_mp
                best_dL_mp = dL_mp; best_vm = v_fast; best_tm = t_try;
                best_rm = r_try; best_gm = g_m; best_lcm = lc_m; best_Cm = C_mv;
            end
        end

        if allow_tau0 && best_dL_m0 < min(dL_pair, best_dL_mp) - thresh_0
            rem = [i, j]; act_c(rem)=[]; act_t(rem)=[]; act_r(rem)=[]; act_g(rem)=[]; wav_cache(rem)=[]; C_act_flat(:,rem)=[];
            lc_0 = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, best_v_m0, opts.NeighborRadius, opts.MaxLocalVertices);
            act_c = [act_c(:); best_v_m0]; act_t = [act_t(:); 0.0];
            act_r = [act_r(:); rho_mid];   act_g = [act_g(:); best_g_m0];
            wav_cache  = [wav_cache, lc_0]; %#ok<AGROW>
            C_act_flat = [C_act_flat, build_wavelet_covs_v43(lc_0, cheb, lam_P, 0.0, rho_mid, M)]; %#ok<AGROW>
            n_abs = n_abs + 1; merged = true; break;
        elseif best_dL_mp < dL_pair - 1e-4
            rem = [i, j]; act_c(rem)=[]; act_t(rem)=[]; act_r(rem)=[]; act_g(rem)=[]; wav_cache(rem)=[]; C_act_flat(:,rem)=[];
            act_c = [act_c(:); best_vm]; act_t = [act_t(:); best_tm];
            act_r = [act_r(:); best_rm]; act_g = [act_g(:); best_gm];
            wav_cache  = [wav_cache, best_lcm]; %#ok<AGROW>
            C_act_flat = [C_act_flat, best_Cm]; %#ok<AGROW>
            n_abs = n_abs + 1; merged = true; break;
        end
    end
end
end

function wav_cache = build_wavelet_cache_v43(G_mesh, L_n, Phi_R, P_K, cheb, centers, nbr_radius, max_loc_v)
C = length(centers);
if C == 0, wav_cache = struct('vc',{},'idx',{},'L_loc',{},'PhiP_loc',{},'B_loc',{}); return; end
N = size(L_n, 2); K_poly = cheb.K_poly; D_geo = safe_geo_dist_v43(G_mesh, centers);
wav_cache(C) = struct('vc',[],'idx',[],'L_loc',[],'PhiP_loc',[],'B_loc',[]);
for c = 1:C
    d_row = D_geo(c, :); idx = find(d_row <= nbr_radius);
    if length(idx) > max_loc_v, [~, ord] = sort(d_row(idx), 'ascend'); idx = idx(ord(1:max_loc_v)); end
    wav_cache(c).vc = centers(c); wav_cache(c).idx = idx(:);
    wav_cache(c).L_loc = L_n(:, idx); wav_cache(c).PhiP_loc = Phi_R(idx, 1:P_K);
    wav_cache(c).B_loc = zeros(length(idx), K_poly + 1);
end
T_prev = zeros(N, C); T_prev(sub2ind([N, C], centers(:)', 1:C)) = 1.0; T_curr = cheb.L_cheb * T_prev;
for c = 1:C
    idx = wav_cache(c).idx;
    wav_cache(c).B_loc(:, 1) = cheb.inv_sqrt_m(idx) .* T_prev(idx, c);
    wav_cache(c).B_loc(:, 2) = cheb.inv_sqrt_m(idx) .* T_curr(idx, c);
end
for k = 2:K_poly
    T_next = 2.0 * (cheb.L_cheb * T_curr) - T_prev;
    for c = 1:C, idx = wav_cache(c).idx; wav_cache(c).B_loc(:, k + 1) = cheb.inv_sqrt_m(idx) .* T_next(idx, c); end
    T_prev = T_curr; T_curr = T_next;
end
end

function C_flat = build_wavelet_covs_v43(wav_cache, cheb, lam_P, taus, rhos, M)
C = length(wav_cache); C_flat = zeros(M * M, C);
for c = 1:C
    lc  = wav_cache(c);
    m_c = lc.B_loc * cheb_heat_coeffs_v43(0.5 * taus(c) * cheb.lam_max, cheb.K_poly);
    F_c = (lc.L_loc .* m_c') * (lc.PhiP_loc .* exp(-0.5 * rhos(c) * lam_P)');
    S_c = max(sum(F_c(:).^2) / M, 1e-24);
    C_flat(:, c) = reshape((F_c * F_c') / S_c, [], 1);
end
end

function [L_val, grad_x] = v43_wavelet_obj_and_grad(x_vec, C_hat, Sigma_Y_fixed, wav_cache, ...
    cheb, lam_P, act_g, beta_geom, tau0, rho_min, rho_max)
M = size(C_hat, 1); C = length(act_g);
u_tau   = max(x_vec(1:C), 0.0);
eta_rho = x_vec(C+1:2*C);
taus    = tau0 * (exp(u_tau) - 1.0);
j_u     = tau0 * exp(u_tau);
[rhos, j_r] = unpack_box_log_v43(eta_rho, rho_min, rho_max);

Sigma_Y = Sigma_Y_fixed;
F_cell = cell(C,1); Psi_cell = cell(C,1); m_dot_cell = cell(C,1); S_vec = zeros(C,1);
hlm = 0.5 * cheb.lam_max;
for c = 1:C
    lc = wav_cache(c);
    [cv, dcv] = cheb_heat_coeffs_v43(hlm * taus(c), cheb.K_poly);
    m_c = lc.B_loc * cv; m_dot = hlm * (lc.B_loc * dcv);
    Psi_c = lc.PhiP_loc .* exp(-0.5 * rhos(c) * lam_P)';
    F_c = (lc.L_loc .* m_c') * Psi_c; S_c = max(sum(F_c(:).^2) / M, 1e-24);
    Sigma_Y = Sigma_Y + (act_g(c) / S_c) * (F_c * F_c');
    F_cell{c} = F_c; Psi_cell{c} = Psi_c; m_dot_cell{c} = m_dot; S_vec(c) = S_c;
end
[~, S_inv, ld] = safe_chol_inv_v43(Sigma_Y); G = S_inv - S_inv * C_hat * S_inv;
L_val  = ld + sum(sum(S_inv .* C_hat)) + 0.5 * beta_geom * sum(eta_rho.^2);
grad_x = zeros(size(x_vec));
for c = 1:C
    lc = wav_cache(c); F_c = F_cell{c}; GF_c = G * F_c;
    GtF  = GF_c - (sum(sum(GF_c .* F_c)) / (M * S_vec(c))) * F_c;
    Fdot = (lc.L_loc .* m_dot_cell{c}') * Psi_cell{c};
    grad_x(c)     = j_u(c) * ((2.0 * act_g(c) / S_vec(c)) * sum(sum(GtF .* Fdot)));
    grad_x(C + c) = j_r(c) * (-(act_g(c) / S_vec(c)) * (lam_P' * sum(GtF .* F_c, 1)')) + beta_geom * eta_rho(c);
end
end

function L_val = eval_obj_v43(C_hat, SE0, A, Sigma_Z, m_k, C_act_flat, alpha_e, act_g, ...
    kappa, nu, eta_rho, eta_k0, eta_v0, beta_g, beta_geom, a_e, b_e, eps_loc, delta_loc)
M = size(C_hat, 1);
Sigma_Y = alpha_e * SE0 + A * Sigma_Z * A';
if ~isempty(act_g), Sigma_Y = Sigma_Y + reshape(C_act_flat * act_g, M, M); end
[~, S_inv, ld] = safe_chol_inv_v43(Sigma_Y);
d_diag = max(real(diag(Sigma_Z)), 1e-18);
eta_k  = log(max(kappa, 1e-6)); eta_v = log(max(nu - 1.0, 1e-4));
L_val  = ld + sum(sum(S_inv .* C_hat)) ...
       + beta_g * (sum(d_diag ./ max(m_k, 1e-24)) + sum(log(max(m_k, 1e-24)))) ...
       + eps_loc * sum(log(1 + act_g / delta_loc)) + a_e * log(alpha_e) + b_e / alpha_e ...
       + 0.5 * beta_geom * ((eta_k - eta_k0)^2 + (eta_v - eta_v0)^2 + sum(eta_rho.^2));
end

function [c, dc] = cheb_heat_coeffs_v43(alpha, K_poly)
I_s = besseli((0 : K_poly + 1)', max(alpha, 0.0), 1); signs = (-1.0) .^ (1 : K_poly)';
c   = [I_s(1); 2.0 * signs .* I_s(2 : K_poly + 1)];
if nargout > 1
    dc = [I_s(2) - I_s(1); signs .* (I_s(1 : K_poly) + I_s(3 : K_poly + 2) - 2.0 * I_s(2 : K_poly + 1))];
end
end

function M_heat = eval_cheb_heat_batch_v43(cheb, centers, tau)
N = length(cheb.inv_sqrt_m); C = length(centers);
if tau <= 1e-12
    M_heat = zeros(N, C);
    for j = 1:C, vc = centers(j); M_heat(vc, j) = cheb.inv_sqrt_m(vc); end
    return;
end
c_vec = cheb_heat_coeffs_v43(0.5 * tau * cheb.lam_max, cheb.K_poly);
T_prev = zeros(N, C); T_prev(sub2ind([N, C], centers(:)', 1:C)) = 1.0;
T_curr = cheb.L_cheb * T_prev; M_acc = c_vec(1) * T_prev + c_vec(2) * T_curr;
for k = 2:cheb.K_poly
    T_next = 2.0 * (cheb.L_cheb * T_curr) - T_prev;
    M_acc  = M_acc + c_vec(k + 1) * T_next; T_prev = T_curr; T_curr = T_next;
end
M_heat = cheb.inv_sqrt_m .* M_acc;
end

function SZ_new = care_em_update_global_v43(Sigma_Z, m_k, A, C_chol, M_quad, beta_g)
K_obs = size(Sigma_Z, 1); C_inv_A = C_chol \ A;
S_Z   = Sigma_Z - Sigma_Z * (C_inv_A' * C_inv_A - A' * M_quad * A) * Sigma_Z;
S_Z   = 0.5 * (S_Z + S_Z');
sqrt_m = sqrt(max(m_k, 1e-15)); inv_sm = 1.0 ./ sqrt_m;
S_t    = (inv_sm .* S_Z) .* inv_sm'; S_t = 0.5 * (S_t + S_t');
[Q, D_st] = eig(S_t); d = max(real(diag(D_st)), 0.0);
sig_t  = (2.0 * d) ./ (1.0 + sqrt(1.0 + 4.0 * beta_g * d));
SZ_new = (sqrt_m .* ((Q .* sig_t') * Q')) .* sqrt_m';
SZ_new = 0.5 * (SZ_new + SZ_new') + 1e-11 * max(trace(SZ_new) / K_obs, 1e-12) * eye(K_obs);
end

function [sg2_new, kap_new, nu_new, mk_new] = update_matern_profile_v43(Sigma_Z, lam_obs, kap_cur, nu_cur, beta_g, beta_geom, eta_k0, eta_v0)
K_obs  = length(lam_obs); d_diag = max(real(diag(Sigma_Z)), 1e-12);
fn     = @(uv) matern_profile_obj_v43(uv, d_diag, lam_obs, K_obs, beta_g, beta_geom, eta_k0, eta_v0);
x0     = [clip_val_v43(log(max(kap_cur, 1e-6)), -8, 4); clip_val_v43(log(max(nu_cur - 1.0, 1e-4)), -10, 2.5)];
[uv_opt, ~] = run_lbfgs_armijo_v43(fn, x0, 10, 5);
kap_new = exp(clip_val_v43(uv_opt(1), -8, 4));
nu_new  = 1.0 + exp(clip_val_v43(uv_opt(2), -10, 2.5));
log_b   = log(kap_new^2 + lam_obs); lv = log(d_diag) + nu_new * log_b; lv_m = max(lv);
log_sg2 = lv_m + log(mean(exp(lv - lv_m)));
sg2_new = exp(log_sg2); mk_new = exp(log_sg2 - nu_new * log_b);
end

function [val, grad] = matern_profile_obj_v43(uv, d_diag, lam_obs, K_obs, beta_g, beta_geom, eta_k0, eta_v0)
u1 = clip_val_v43(uv(1), -8, 4); u2 = clip_val_v43(uv(2), -10, 2.5);
kap = exp(u1); nv = 1.0 + exp(u2); base = kap^2 + lam_obs; log_b = log(base);
lv = log(d_diag) + nv * log_b; lv_m = max(lv); w_r = exp(lv - lv_m); w = w_r / sum(w_r);
val = beta_g * (K_obs + K_obs * (lv_m + log(sum(w_r) / K_obs)) - nv * sum(log_b)) ...
    + 0.5 * beta_geom * ((u1 - eta_k0)^2 + (u2 - eta_v0)^2);
dw  = K_obs * w - 1.0;
grad = [kap * (beta_g * 2.0 * nv * kap * sum(dw ./ base)) + beta_geom * (u1 - eta_k0); ...
        (nv - 1.0) * (beta_g * sum(dw .* log_b)) + beta_geom * (u2 - eta_v0)];
end

function [lam_opt, dL_val] = solve_exact_1d_focal_v43(s_vec, q_vec, eps_f, delta)
a_q = (1 + eps_f) * (s_vec.^2);
b_q = s_vec .* (1 + 2 * eps_f + delta * s_vec) - q_vec;
c_q = delta * (s_vec - q_vec) + eps_f;
disc = b_q.^2 - 4 * a_q .* c_q;
lam_opt = zeros(size(s_vec)); valid = disc >= 0;
if any(valid), lam_opt(valid) = max((-b_q(valid) + sqrt(disc(valid))) ./ max(2 * a_q(valid), 1e-24), 0.0); end
dL_val = log(1 + lam_opt .* s_vec) - (lam_opt .* q_vec) ./ (1 + lam_opt .* s_vec) + eps_f * log(1 + lam_opt / delta);
bad = (dL_val >= 0) | (lam_opt <= 0); lam_opt(bad) = 0; dL_val(bad) = 0;
end

function [x, f] = run_projected_lbfgs_v43(fn, x0, lb, ub, max_iter, m_hist)
x = min(max(x0, lb), ub); [f, g] = fn(x); n = length(x); S = zeros(n, 0); Y = zeros(n, 0);
for k = 1:max_iter
    pg = x - min(max(x - g, lb), ub); if norm(pg) < 1e-7, break; end
    free = ~(((x <= lb + 1e-12) & (g > 0)) | ((x >= ub - 1e-12) & (g < 0))); if ~any(free), break; end
    p = -lbfgs_two_loop_free_v43(g, S, Y, free); g_free = zeros(n, 1); g_free(free) = g(free);
    if (g_free' * p) >= -1e-14 * (norm(g_free)^2), p = -g_free; end
    [acc, xt, ft, gt] = projected_armijo_ls_v43(fn, x, f, g, p, lb, ub);
    if ~acc, p = -g_free; [acc, xt, ft, gt] = projected_armijo_ls_v43(fn, x, f, g, p, lb, ub); if ~acc, break; end; end
    s = xt - x; y = gt - g; sy = s' * y;
    if sy > 1e-12 * norm(s) * norm(y)
        if size(S, 2) >= m_hist, S(:, 1) = []; Y(:, 1) = []; end
        S(:, end+1) = s; Y(:, end+1) = y; %#ok<AGROW>
    end
    x = xt; f = ft; g = gt;
end
end

function [acc, xt, ft, gt] = projected_armijo_ls_v43(fn, x, f, g, p, lb, ub)
alpha = 1.0; acc = false; xt = x; ft = f; gt = g;
for ls = 1:18
    xc = min(max(x + alpha * p, lb), ub); dx = xc - x; g_dx = g' * dx;
    if g_dx < 0
        [fc, gc] = fn(xc);
        if isfinite(fc) && (fc <= f + 1e-4 * g_dx), acc = true; xt = xc; ft = fc; gt = gc; return; end
    end
    alpha = 0.5 * alpha;
end
end

function d = lbfgs_two_loop_free_v43(g, S, Y, free)
q = zeros(size(g)); q(free) = g(free); m = size(S, 2); if m == 0, d = q; return; end
v_idx = []; rho_f = [];
for i = 1:m
    sf = S(free, i); yf = Y(free, i); sy = sf' * yf;
    if sy > 1e-12 * norm(sf) * norm(yf), v_idx(end+1) = i; rho_f(end+1) = 1.0 / sy; end %#ok<AGROW>
end
mv = length(v_idx); if mv == 0, d = q; return; end
a = zeros(mv, 1);
for j = mv:-1:1, idx = v_idx(j); a(j) = rho_f(j) * (S(free, idx)' * q(free)); q(free) = q(free) - a(j) * Y(free, idx); end
last = v_idx(end); gs = (S(free, last)' * Y(free, last)) / max(Y(free, last)' * Y(free, last), 1e-12);
r = zeros(size(g)); r(free) = gs * q(free);
for j = 1:mv, idx = v_idx(j); r(free) = r(free) + S(free, idx) * (a(j) - rho_f(j) * (Y(free, idx)' * r(free))); end
d = r;
end

function [x, f] = run_lbfgs_armijo_v43(fn, x0, max_iter, m_hist)
x = x0; [f, g] = fn(x); n = length(x); S = zeros(n, 0); Y = zeros(n, 0); rho = zeros(1, 0);
for k = 1:max_iter
    if norm(g) < 1e-8, break; end
    p = -lbfgs_two_loop_v43(g, S, Y, rho); gTp = g' * p;
    if gTp >= 0, S = zeros(n,0); Y = zeros(n,0); rho = zeros(1,0); p = -g; gTp = g'*p; end
    alpha = 1.0; acc = false;
    for ls = 1:18
        xt = x + alpha * p; [ft, gt] = fn(xt);
        if isfinite(ft) && (ft <= f + 1e-4 * alpha * gTp), acc = true; break; end
        alpha = 0.5 * alpha;
    end
    if ~acc, break; end
    s = xt - x; y = gt - g; sy = s' * y;
    if sy > 1e-12 * norm(s) * norm(y)
        if size(S, 2) >= m_hist, S(:,1) = []; Y(:,1) = []; rho(1) = []; end
        S(:,end+1) = s; Y(:,end+1) = y; rho(1,end+1) = 1.0 / sy; %#ok<AGROW>
    end
    x = xt; f = ft; g = gt;
end
end

function d = lbfgs_two_loop_v43(g, S, Y, rho)
q = g; m = size(S, 2); if m == 0, d = q; return; end
a = zeros(m, 1);
for i = m:-1:1, a(i) = rho(i) * (S(:,i)' * q); q = q - a(i) * Y(:,i); end
r = ((S(:,end)' * Y(:,end)) / max(Y(:,end)' * Y(:,end), 1e-12)) * q;
for i = 1:m, r = r + S(:,i) * (a(i) - rho(i) * (Y(:,i)' * r)); end
d = r;
end

function D = safe_geo_dist_v43(G_mesh, src, tgt)
if isempty(src)
    if nargin < 3 || isempty(tgt), D = zeros(0, numnodes(G_mesh)); else, D = zeros(0, length(tgt)); end
    return;
end
[u_src, ~, ic_s] = unique(src(:)); D_all = distances(G_mesh, u_src);
if nargin < 3 || isempty(tgt), D = D_all(ic_s, :); else, D = D_all(ic_s, tgt(:)); end
end

function [c_k, t_k, r_k, g_k] = geodesic_nms_merge_v43(G_mesh, centers, taus, rhos, gammas, min_dist, tau_min, tau_max, rho_min, rho_max)
if isempty(centers), c_k = zeros(0,1); t_k = zeros(0,1); r_k = zeros(0,1); g_k = zeros(0,1); return; end
[~, ord] = sort(gammas, 'descend');
c_k = zeros(0,1); t_k = zeros(0,1); r_k = zeros(0,1); g_k = zeros(0,1);
for i = 1:length(ord)
    idx = ord(i); vc = centers(idx);
    if isempty(c_k) || all(safe_geo_dist_v43(G_mesh, vc, c_k) >= min_dist)
        c_k = [c_k; vc]; %#ok<AGROW>
        t_k = [t_k; clip_val_v43(taus(idx), tau_min, tau_max * 0.95)]; %#ok<AGROW>
        r_k = [r_k; clip_val_v43(rhos(idx), rho_min * 1.05, rho_max * 0.95)]; %#ok<AGROW>
        g_k = [g_k; gammas(idx)]; %#ok<AGROW>
    end
end
end

function eta = pack_box_log_v43(vals, vmin, vmax)
if isempty(vals), eta = zeros(0, 1); return; end
u   = clip_val_v43(log(vals(:) / vmin) / log(vmax / vmin), 1e-4, 1 - 1e-4);
eta = log(u ./ (1 - u));
end

function [vals, jac] = unpack_box_log_v43(eta, vmin, vmax)
if isempty(eta), vals = zeros(0, 1); jac = zeros(0, 1); return; end
ec   = clip_val_v43(eta(:), -20, 20); sig = 1.0 ./ (1.0 + exp(-ec)); span = log(vmax / vmin);
vals = vmin * exp(span * sig); jac = vals .* (span * sig .* (1.0 - sig));
end

function [C_chol, S_inv, logdet_SY] = safe_chol_inv_v43(Sigma_Y)
Sigma_Y = 0.5 * (Sigma_Y + Sigma_Y'); M = size(Sigma_Y, 1);
jitter  = 1e-10 * max(trace(Sigma_Y) / M, 1e-12);
[C_chol, flag] = chol(Sigma_Y + jitter * eye(M), 'lower');
while flag ~= 0, jitter = jitter * 10; [C_chol, flag] = chol(Sigma_Y + jitter * eye(M), 'lower'); end
logdet_SY = 2.0 * sum(log(diag(C_chol))); C_inv = C_chol \ eye(M);
S_inv = 0.5 * (C_inv' * C_inv + (C_inv' * C_inv)');
end

function idx = farthest_point_sampling_v43(V, n_samples)
idx = zeros(n_samples, 1); idx(1) = 1; min_d2 = sum((V - V(1, :)).^2, 2);
for k = 2:n_samples
    [~, idx(k)] = max(min_d2);
    min_d2 = min(min_d2, sum((V - V(idx(k), :)).^2, 2));
end
end

function [L_cot, M_area] = compute_cotangent_laplacian_v43(V, F)
N = size(V, 1); i1 = F(:,1); i2 = F(:,2); i3 = F(:,3);
v1 = V(i1,:); v2 = V(i2,:); v3 = V(i3,:); e1 = v3 - v2; e2 = v1 - v3; e3 = v2 - v1;
dblA = max(sqrt(sum(cross(v2 - v1, v3 - v1, 2).^2, 2)), 1e-12);
cot1 = max(-dot(e2, e3, 2) ./ dblA, 0);
cot2 = max(-dot(e3, e1, 2) ./ dblA, 0);
cot3 = max(-dot(e1, e2, 2) ./ dblA, 0);
W = sparse([i2; i3; i3; i1; i1; i2], [i3; i2; i1; i3; i2; i1], 0.5 * [cot1; cot1; cot2; cot2; cot3; cot3], N, N);
L_cot  = spdiags(sum(W, 2), 0, N, N) - W;
M_area = spdiags(max(accumarray([i1; i2; i3], repmat(0.5 * dblA / 3, 3, 1), [N, 1]), 1e-12), 0, N, N);
end

function y = clip_val_v43(x, lo, hi)
y = min(max(x, lo), hi);
end