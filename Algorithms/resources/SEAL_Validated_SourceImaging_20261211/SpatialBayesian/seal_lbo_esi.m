function [Source_Estimate, Parameters] = seal_lbo_esi(Data, L, sourceSpaceInfo, opts)
%SEAL_LBO_ESI Multiscale LBO covariance-component EEG/MEG source imaging (v2.2).
%   A SINGLE MATLAB FILE (R2016b+, base MATLAB only). Covariance-based.
%   Reference implementation for testing: seal_lbo_reference.py (same
%   function names, same state fields; 0-based indices there).
%
%   Sensor covariance (Q = optional projection, e.g. average reference):
%     C_y = Q'*diag(nu)*Q + sg*F_glob + sum_s L*H_s*diag(gam_s)*H_s'*L'
%     F_glob : LBO field on the first NumModes eigenmodes, spectrum
%              (kappa^2+lambda)^(-alpha), kappa = sqrt(8*(alpha-1))/rho
%     H_s    : raw SPDE process-convolution kernel, rho_s in physical length
%              H = D_a (kappa^2 D_a + K)^(-1) D_a^(1/2), kappa = sqrt(8)/rho
%              rho = 0 -> focal kernel D_a^(1/2)
%              Internally each scale is rescaled by z_s = ||L H_s||_F^2/Md
%              (gamma_internal = gamma*z_s); all outputs undo this, so results
%              are invariant to the length unit. "Unobservable" = numerically
%              zero sensor norm WITHIN a scale (never compared across scales).
%     gam_s  : white-noise INTENSITY per unit area (mesh-consistent for a
%              fixed physical rho; marginal density variance of scale s is
%              approximately gam/(4*pi*kappa^2) away from boundaries)
%              TieStrength(s) == 0 : ARD (flat prior in gamma coordinates)
%              TieStrength(s)  > 0 : eta=log(gam) ~ N(mu, (lam*(K+eps*D_a))^-1),
%                                    lam ~ Gamma(TieShape, b) integrated out,
%                                    TieStrength = cap on E[lam | eta];
%                                    mu ~ N(m0, MuPriorSD^2) (proper)
%
%   Objective: penalized empirical Bayes in mixed coordinates (nu, gamma
%   for ARD, eta for tied scales); the variance-partition Dirichlet term is a
%   potential on the sensor-variance shares, not a joint prior.
%
%   Fitting
%     H0 (stationary background): noise + global + every scale fully tied,
%       damped Fisher scoring (local fit; exit reason and gradient norm are
%       reported), grid over the global spectrum.
%     H1: untie; MM sweeps on a fixed ARD support (monotone, optional SQUAREM
%       with capped jumps) alternating with add/delete scans of the ARD
%       support. Every accepted step lowers J_kappa = J + kappa*N_active,
%       N_active = number of nonzero ARD centres (tied scales not counted).
%       Deletions: exact removal change, batch-checked on J_kappa. Additions:
%       safe screening bound (data-term maximum + (alpha_l-1)*log(tau/tau_l)),
%       then a 1-D search of the exact change. kappa is fixed per fit:
%       SupportPenalty 'none' (0) | 'aic' (1) | 'bic' (log(T)/2) |
%       'ric' (log of the number of observable ARD centres) | number >= 0.
%       Scans run when the fit stalls (or periodically) and always before exit.
%   LR = 2*(D_H0 - D_H1) is a fit-improvement statistic of this procedure
%   (not a classical likelihood ratio; it can be negative). NumBootstrap>0
%   gives a parametric-bootstrap p-value under the fitted H0, simulated with
%   the actual (effective) sample count and iid time samples. A data-driven
%   noise anchor (no NoiseCovariance) is re-estimated in every replicate; an
%   external NoiseCovariance stays fixed.
%
%   Required
%     Data            Mc x T data (zero-mean), or Mc x Mc covariance with
%                     opts.InputIsCovariance=true and opts.EffectiveSamples
%     L               Mc x N lead field, N = V*nd, columns vertex-major
%     sourceSpaceInfo .Vertices (V x 3) + .Faces (F x 3) (FEM, recommended)
%                     or .VertConn (graph Laplacian; hop units, mesh-dependent)
%
%   Options (defaults)
%     LocalScales     [0 5 10 20] mm (graph: [0 2 4 8] hops)
%     LengthUnit      'auto' ('m' if mean edge < 0.05, else 'mm') | 'm' | 'mm'
%     TieStrength     50 for scales >= 10 mm (graph: >= 3 hops), else 0
%     TieShape 1, MuPriorSD 5
%     UseGlobal true, GlobalScales [2 4 8]*max(LocalScales), GlobalAlpha [2 3],
%     NumModes 200
%     NoiseCovariance [] (diagonal, raw channels), NoisePriorDOF T/4 (10 if no
%                     reference; centre 0.1*diag(S) then, with a warning)
%     PartitionAlpha  [2 2 2]  (noise, global, local)
%     EffectiveSamples T, InputIsCovariance false
%     AverageReference false (Q = orthonormal complement of ones), or
%     Projection []   (Mc x Md, orthonormal columns)
%     MaxIterH0 200, MaxIter 300 (hard budget of MM evaluations), Tol 1e-7,
%     SupportPenalty 'none', ActiveSetScan 'on_stall' | 'periodic',
%     ScanTol 1e-5 (stall threshold), ResurrectK 5 (additions per scan),
%     ResurrectEvery 5, Accelerate true, NumBootstrap 0, Seed 0,
%     Verbose true, ReturnComponents false
%
%   Example
%     opts = struct('NoiseCovariance', Cn, 'NumBootstrap', 99);
%     [S, P] = seal_lbo_esi(Data, L, Cortex, opts);
%     P.LR, P.Bootstrap.PValue, P.ScaleShare, P.FIM, P.PosteriorMeanPower

if nargin < 4 || isempty(opts), opts = struct(); end
Y = double(Data); L = double(L);
[Mc, N] = size(L);
assert(size(Y,1) == Mc, 'seal_lbo_esi:Size', 'Data and L have incompatible sizes.');
assert(all(isfinite(Y(:))) && all(isfinite(L(:))), 'seal_lbo_esi:Finite', 'Inputs must be finite.');

geo = build_geometry(sourceSpaceInfo);
V = geo.V;
assert(mod(N, V) == 0, 'seal_lbo_esi:Size', 'Lead-field columns must be V*nd (vertex-major).');
nd = N / V;
[opts, lengthPerMM] = fill_defaults(opts, geo);

% ---------------------------------------------------------------- projection
Q = [];
assert(~(opts.AverageReference && ~isempty(opts.Projection)), 'seal_lbo_esi:Projection', ...
    'Give either AverageReference or Projection, not both.');
if opts.AverageReference
    Q = null(ones(1, Mc));
elseif ~isempty(opts.Projection)
    Q = double(opts.Projection);
    assert(ismatrix(Q) && size(Q,1) == Mc && size(Q,2) >= 1 && size(Q,2) <= Mc && ...
        all(isfinite(Q(:))) && norm(Q'*Q - eye(size(Q,2)), 'fro') < 1e-8, 'seal_lbo_esi:Projection', ...
        'Projection must be a finite Mc x Md matrix (1<=Md<=Mc) with orthonormal columns.');
end

% ---------------------------------------------------------------- data & scaling
if opts.InputIsCovariance
    assert(size(Y,2) == Mc, 'seal_lbo_esi:Size', 'Covariance input must be Mc x Mc.');
    assert(~isempty(opts.EffectiveSamples), 'seal_lbo_esi:T', 'Covariance input needs EffectiveSamples.');
    S = (Y + Y') / 2;
    ev = eig(S);
    assert(min(ev) >= -1e-10*max(max(ev), 0) && trace(S) > 0, 'seal_lbo_esi:Cov', ...
        'Covariance input must be PSD with positive trace.');
    T = opts.EffectiveSamples; Ytime = [];
    if ~isempty(Q), S = Q' * S * Q; end
else
    if isempty(Q), Ytime = Y; else, Ytime = Q' * Y; end
    T0 = size(Ytime, 2);
    S = (Ytime * Ytime') / T0;
    if isempty(opts.EffectiveSamples), T = T0; else, T = opts.EffectiveSamples; end
end
assert(isscalar(T) && isfinite(T) && T > 0, 'seal_lbo_esi:T', 'EffectiveSamples must be finite and positive.');
if ~isempty(Q), L = Q' * L; end
Md = size(S, 1);
dataScale = sqrt(trace(S) / Md);
assert(dataScale > 0, 'seal_lbo_esi:ZeroData', 'Data are identically zero.');
lfScale = max(abs(L(:)));
assert(lfScale > 0, 'seal_lbo_esi:ZeroLeadfield', 'Lead field is identically zero.');
S = S / dataScale^2; L = L / lfScale;
if ~isempty(Ytime), Ytime = Ytime / dataScale; end

% ---------------------------------------------------------------- noise anchor (raw channels)
anchorFromData = isempty(opts.NoiseCovariance);
if anchorFromData
    sigma0 = anchor_from_data(S, Mc, Q);
    if isempty(opts.NoisePriorDOF), opts.NoisePriorDOF = 10; end
    warning('seal_lbo_esi:NoNoiseReference', 'No NoiseCovariance given: weak noise anchor.');
else
    Cn = double(opts.NoiseCovariance);
    if ~isvector(Cn)
        assert(isequal(size(Cn), [Mc Mc]) && nnz(Cn - diag(diag(Cn))) == 0, 'seal_lbo_esi:Noise', ...
            'NoiseCovariance must be diagonal Mc x Mc or a vector.');
        Cn = diag(Cn);
    end
    Cn = Cn(:);
    assert(numel(Cn) == Mc && all(isfinite(Cn)) && all(Cn > 0), 'seal_lbo_esi:Noise', ...
        'Noise variances must be Mc finite positive values.');
    sigma0 = Cn / dataScale^2;
    if isempty(opts.NoisePriorDOF), opts.NoisePriorDOF = T / 4; end
end
assert(isfinite(opts.NoisePriorDOF) && opts.NoisePriorDOF > 0, 'seal_lbo_esi:Noise', ...
    'NoisePriorDOF must be finite and positive.');

prep = prepare(L, geo, nd, S, sigma0, Q, opts);
prep.anchorFromData = anchorFromData;
[prep.kappa, prep.nCand] = support_penalty(opts.SupportPenalty, T, prep);
res = fit_model(S, T, prep, opts, opts.Verbose);
st = res.state;

% ---------------------------------------------------------------- bootstrap
boot = struct('NullLR', [], 'PValue', NaN, 'SamplesPerReplicate', [], 'NumFailed', 0, ...
    'AnchorReestimated', anchorFromData);
if opts.NumBootstrap > 0
    rs = RandStream('mt19937ar', 'Seed', opts.Seed + 1);
    R0 = chol(model_cov(res.H0, prep), 'lower');
    Tn = max(1, round(T));
    nullLR = zeros(opts.NumBootstrap, 1);
    for b = 1:opts.NumBootstrap
        Yb = R0 * randn(rs, Md, Tn);
        Sb = (Yb*Yb') / Tn;
        try
            rb = fit_model(Sb, T, data_prep(prep, Sb), opts, false);
            nullLR(b) = rb.LR;
        catch err
            if ~strncmp(err.identifier, 'seal_lbo_esi:', 13), rethrow(err); end
            nullLR(b) = NaN;
        end
        if opts.Verbose, fprintf('[bootstrap %d/%d] LR = %.4g\n', b, opts.NumBootstrap, nullLR(b)); end
    end
    okb = isfinite(nullLR);
    boot.NullLR = nullLR; boot.SamplesPerReplicate = Tn; boot.NumFailed = sum(~okb);
    boot.PValue = (1 + sum(nullLR(okb) >= res.LR)) / (sum(okb) + 1);
end

% ---------------------------------------------------------------- reconstruction
Source_Estimate = []; pmp = []; comps = {};
ns = numel(st.gam);
if ~isempty(Ytime)
    W = model_cov(st, prep) \ Ytime;
    nc = ns + double(st.useGlobal);
    Source_Estimate = zeros(N, size(Ytime,2)); pmp = zeros(N, nc);
    if opts.ReturnComponents, comps = cell(1, nc); end
    k = 0;
    if st.useGlobal
        k = k + 1;
        hn = prep.globalH{st.gi};
        Xc = zeros(N, size(Ytime,2));
        for o = 1:nd
            Xc(o:nd:end, :) = st.sg * (prep.aPsi * (hn .* (prep.Lpa(:,:,o)' * W)));
        end
        [Source_Estimate, pmp, comps] = add_comp(Source_Estimate, pmp, comps, Xc, k, opts);
    end
    for s = 1:ns
        k = k + 1;
        g = st.gam{s}; if st.isStat(s), g = g * ones(V,1); end
        Xc = zeros(N, size(Ytime,2));
        for o = 1:nd
            Xc(o:nd:end, :) = apply_H(prep.scales{s}, geo, g .* (prep.LH{s}(:,:,o)' * W)) / sqrt(prep.zs(s));
        end
        [Source_Estimate, pmp, comps] = add_comp(Source_Estimate, pmp, comps, Xc, k, opts);
    end
    unit = dataScale / lfScale;
    Source_Estimate = Source_Estimate * unit;
    pmp = pmp * unit^2;
    for k = 1:numel(comps), comps{k} = comps{k} * unit; end
end

% ---------------------------------------------------------------- outputs (physical units)
ds2 = dataScale^2; g2 = (dataScale / lfScale)^2;
st = refresh_tie_diagnostics(st, prep);
tr = class_traces(st, prep); trC = tr.noise + tr.global + tr.local;
Parameters = struct();
Parameters.Objective = res.J;
Parameters.ObjectiveH0 = res.J0;
Parameters.DataTermH0 = res.D0 + 0.5*T*Md*log(ds2);
Parameters.DataTermH1 = res.D1 + 0.5*T*Md*log(ds2);
Parameters.LR = res.LR;
Parameters.Bootstrap = boot;
Parameters.SupportPenalty = struct('Rule', opts.SupportPenalty, 'Kappa', prep.kappa, ...
    'Candidates', prep.nCand, 'NumActiveARD', n_active(st, prep), ...
    'ObjectivePenalized', res.J + prep.kappa * n_active(st, prep));
Parameters.H0Info = res.h0info;
Parameters.H1Info = res.h1info;
Parameters.ModelCovariance = model_cov(st, prep) * ds2;        % fitted C_y (projected space)
Parameters.NoiseCovariance = diag(st.nu * ds2);                 % raw channels
Parameters.NoisePrior = struct('Centre', sigma0 * ds2, 'DOF', opts.NoisePriorDOF);
Parameters.Projection = Q;
if st.useGlobal
    Parameters.GlobalAmplitude = st.sg * ds2;                   % sensor variance per channel
    Parameters.GlobalScale = prep.globalRho(st.gi);
    Parameters.GlobalAlpha = prep.globalAlpha(st.gi);
    Parameters.GlobalSpectrum = prep.globalH{st.gi} / lfScale^2; % physical-lead-field units
    Parameters.LBOEigenvalues = prep.lam;
    Parameters.LBOModes = prep.aPsi ./ geo.a;                    % D_a-orthonormal modes
end
Parameters.LocalScales = opts.LocalScales;
Parameters.TieStrength = opts.TieStrength;
Parameters.LocalIntensity = cell(1, ns);
for s = 1:ns, Parameters.LocalIntensity{s} = st.gam{s} / prep.zs(s) * g2; end
Parameters.Unobservable = prep.unobs;
Parameters.LambdaEff = st.lamEff;
Parameters.Mu = st.mu - log(prep.zs) + log(g2);          % same coordinates as log(LocalIntensity)
Parameters.M0 = st.m0 - log(prep.zs) + log(g2);
Parameters.MuInternal = st.mu;
Parameters.KernelScale = prep.zs;
Parameters.ScaleShare = zeros(1, ns);
for s = 1:ns
    if st.isStat(s), Parameters.ScaleShare(s) = st.gam{s}*prep.tF(s)/trC;
    else, Parameters.ScaleShare(s) = (prep.tl{s}'*st.gam{s})/trC; end
end
Parameters.Shares = struct('noise', tr.noise/trC, 'global', tr.global/trC, 'local', tr.local/trC);
Parameters.ActiveComponents = cellfun(@(g) nnz(g), st.gam);
Parameters.FIM = fim_diag(st, prep, T);
Parameters.History = res.hist;
Parameters.H0 = struct('Noise', res.H0.nu*ds2, 'GlobalAmplitude', res.H0.sg*ds2, ...
    'ScaleIntensity', cell2mat(res.H0.gam) ./ prep.zs * g2, 'GlobalIndex', res.H0.gi);
Parameters.PosteriorMeanPower = pmp;   % mean over time of the posterior MEAN squared
Parameters.SourceComponents = comps;
Parameters.ComponentNames = [repmat({'global'}, 1, double(st.useGlobal)), ...
    arrayfun(@(r) sprintf('local rho=%.3g', r), opts.LocalScales, 'UniformOutput', false)];
Parameters.DataScale = dataScale;
Parameters.LeadfieldScale = lfScale;
Parameters.MeshEdgeLength = geo.h;
Parameters.LengthPerMM = lengthPerMM;
Parameters.Options = opts;              % can be passed back unchanged
end


%% =========================================================================
%% OPTIONS
%% =========================================================================
function [o, mm] = fill_defaults(opts, geo)
% Validate options. Returns options that can be passed back unchanged and the
% number of mesh length units per millimetre (NaN for graph input).
def = struct('LocalScales', [], 'LengthUnit', 'auto', 'TieStrength', [], 'TieShape', 1, ...
    'MuPriorSD', 5, 'UseGlobal', true, 'GlobalScales', [], 'GlobalAlpha', [2 3], ...
    'NumModes', 200, 'NoiseCovariance', [], 'NoisePriorDOF', [], 'PartitionAlpha', [2 2 2], ...
    'EffectiveSamples', [], 'InputIsCovariance', false, 'AverageReference', false, ...
    'Projection', [], 'MaxIterH0', 200, 'MaxIter', 300, 'Tol', 1e-7, ...
    'SupportPenalty', 'none', 'ActiveSetScan', 'on_stall', 'ScanTol', 1e-5, ...
    'ResurrectK', 5, 'ResurrectEvery', 5, 'Accelerate', true, 'NumBootstrap', 0, ...
    'Seed', 0, 'Verbose', true, 'ReturnComponents', false);
names = fieldnames(def);
unknown = setdiff(fieldnames(opts), names);
if ~isempty(unknown)
    error('seal_lbo_esi:UnknownOption', 'Unknown option(s): %s.', strjoin(unknown, ', '));
end
o = def;
for j = 1:numel(names)
    if isfield(opts, names{j}), o.(names{j}) = opts.(names{j}); end
end
boolNames = {'UseGlobal','InputIsCovariance','AverageReference','Accelerate','Verbose','ReturnComponents'};
for j = 1:numel(boolNames)
    v = o.(boolNames{j});
    assert(isscalar(v) && (islogical(v) || (isnumeric(v) && (v == 0 || v == 1))), ...
        'seal_lbo_esi:Logical', '%s must be logical (true/false or 0/1).', boolNames{j});
    o.(boolNames{j}) = logical(v);
end
posNames = {'TieShape','MuPriorSD'};
for j = 1:numel(posNames)
    v = o.(posNames{j});
    assert(isnumeric(v) && isscalar(v) && isfinite(v) && v > 0, 'seal_lbo_esi:Options', ...
        '%s must be a finite positive scalar.', posNames{j});
end
assert(isnumeric(o.Tol) && isscalar(o.Tol) && isfinite(o.Tol) && o.Tol >= 0, 'seal_lbo_esi:Options', ...
    'Tol must be a finite nonnegative scalar.');
assert(isnumeric(o.ScanTol) && isscalar(o.ScanTol) && isfinite(o.ScanTol) && o.ScanTol >= 0, ...
    'seal_lbo_esi:Options', 'ScanTol must be a finite nonnegative scalar.');
sp = o.SupportPenalty;
if ischar(sp) || isstring(sp)
    sp = lower(char(sp));
    assert(any(strcmp(sp, {'none','aic','bic','ric'})), 'seal_lbo_esi:SupportPenalty', ...
        'SupportPenalty must be none, aic, bic, ric or a number >= 0.');
    o.SupportPenalty = sp;
else
    assert(isnumeric(sp) && isscalar(sp) && isfinite(sp) && sp >= 0, 'seal_lbo_esi:SupportPenalty', ...
        'SupportPenalty must be none, aic, bic, ric or a finite number >= 0.');
end
o.ActiveSetScan = lower(char(o.ActiveSetScan));
assert(any(strcmp(o.ActiveSetScan, {'on_stall','periodic'})), 'seal_lbo_esi:ActiveSetScan', ...
    'ActiveSetScan must be on_stall or periodic.');
optPos = {'EffectiveSamples','NoisePriorDOF'};
for j = 1:numel(optPos)
    v = o.(optPos{j});
    assert(isempty(v) || (isnumeric(v) && isscalar(v) && isfinite(v) && v > 0), ...
        'seal_lbo_esi:Options', '%s must be empty or a finite positive scalar.', optPos{j});
end
intNames = {'MaxIterH0','MaxIter','ResurrectK','ResurrectEvery','NumBootstrap','NumModes','Seed'};
for j = 1:numel(intNames)
    v = o.(intNames{j});
    assert(isnumeric(v) && isscalar(v) && isfinite(v) && v >= 0 && v == floor(v), ...
        'seal_lbo_esi:Integer', '%s must be a nonnegative integer.', intNames{j});
    o.(intNames{j}) = double(v);
end
assert(o.ResurrectEvery >= 1 && o.NumModes >= 1, 'seal_lbo_esi:Integer', ...
    'ResurrectEvery and NumModes must be >= 1.');
h = geo.h;
if geo.hasFaces
    unit = lower(char(o.LengthUnit));
    if strcmp(unit, 'auto'), if h < 0.05, unit = 'm'; else, unit = 'mm'; end, end
    assert(any(strcmp(unit, {'m','mm'})), 'seal_lbo_esi:Unit', 'LengthUnit must be auto, m or mm.');
    if strcmp(unit, 'm'), mm = 1e-3; else, mm = 1; end
    if isempty(o.LocalScales), o.LocalScales = [0 5 10 20] * mm; end
    tieMin = 10 * mm;
else
    mm = NaN;
    if isempty(o.LocalScales), o.LocalScales = [0 2 4 8]; end
    tieMin = 3;
end
o.LocalScales = double(o.LocalScales(:)');
assert(~isempty(o.LocalScales) && all(isfinite(o.LocalScales)) && all(o.LocalScales >= 0), ...
    'seal_lbo_esi:Scales', 'LocalScales must be a nonempty finite vector of values >= 0.');
if isempty(o.TieStrength), o.TieStrength = 50 * (o.LocalScales >= tieMin - 1e-12); end
o.TieStrength = double(o.TieStrength(:)');
assert(numel(o.TieStrength) == numel(o.LocalScales) && all(isfinite(o.TieStrength)) && ...
    all(o.TieStrength >= 0), 'seal_lbo_esi:Tie', 'TieStrength needs one finite value >= 0 per scale.');
if isempty(o.GlobalScales), o.GlobalScales = [2 4 8] * max([o.LocalScales, h]); end
o.GlobalScales = double(o.GlobalScales(:)'); o.GlobalAlpha = double(o.GlobalAlpha(:)');
assert(~isempty(o.GlobalScales) && ~isempty(o.GlobalAlpha) && all(isfinite(o.GlobalScales)) && ...
    all(isfinite(o.GlobalAlpha)) && all(o.GlobalScales > 0) && all(o.GlobalAlpha > 1), ...
    'seal_lbo_esi:Global', 'GlobalScales must be > 0 and GlobalAlpha > 1 (nu = alpha-1 > 0).');
o.PartitionAlpha = double(o.PartitionAlpha(:)');
assert(numel(o.PartitionAlpha) == 3 && all(isfinite(o.PartitionAlpha)) && all(o.PartitionAlpha >= 1), ...
    'seal_lbo_esi:Partition', 'PartitionAlpha must have 3 finite entries >= 1.');
end


%% =========================================================================
%% GEOMETRY: FEM Laplace-Beltrami (cotangent) or graph Laplacian
%% =========================================================================
function geo = build_geometry(src)
if isfield(src, 'Faces') && isfield(src, 'Vertices') && ~isempty(src.Faces)
    Vt = double(src.Vertices); Fc = double(src.Faces);
    assert(ismatrix(Vt) && size(Vt,2) == 3 && all(isfinite(Vt(:))), 'seal_lbo_esi:Geometry', ...
        'Vertices must be a finite V x 3 array.');
    V = size(Vt, 1);
    assert(ismatrix(Fc) && size(Fc,2) == 3 && all(Fc(:) == round(Fc(:))) && min(Fc(:)) >= 1 && ...
        max(Fc(:)) <= V, 'seal_lbo_esi:Geometry', 'Faces must be an F x 3 array of indices in 1..V.');
    I = []; J = []; Wt = [];
    for c = 1:3
        i = Fc(:,c); j = Fc(:,mod(c,3)+1); k = Fc(:,mod(c+1,3)+1);
        e1 = Vt(i,:) - Vt(k,:); e2 = Vt(j,:) - Vt(k,:);
        cr = sqrt(sum(cross(e1, e2, 2).^2, 2));
        ct = sum(e1.*e2, 2) ./ max(cr, 1e-12*max(cr));
        ct = min(max(ct, -1e3), 1e3);
        I = [I; i; j]; J = [J; j; i]; Wt = [Wt; -0.5*ct; -0.5*ct]; %#ok<AGROW>
    end
    Koff = sparse(I, J, Wt, V, V);
    K = Koff - spdiags(full(sum(Koff, 2)), 0, V, V);
    fa = 0.5 * sqrt(sum(cross(Vt(Fc(:,2),:)-Vt(Fc(:,1),:), Vt(Fc(:,3),:)-Vt(Fc(:,1),:), 2).^2, 2));
    if any(fa <= 1e-12 * max(fa))
        warning('seal_lbo_esi:DegenerateFaces', 'Zero-area triangles found; their cotangents are clipped.');
    end
    a = accumarray(Fc(:), repmat(fa/3, 3, 1), [V 1]);
    if any(a <= 0)
        warning('seal_lbo_esi:IsolatedVertices', 'Vertices without faces get the mean area.');
        a(a <= 0) = mean(a(a > 0));
    end
    E = [Fc(:,[1 2]); Fc(:,[2 3]); Fc(:,[3 1])];
    h = mean(sqrt(sum((Vt(E(:,1),:) - Vt(E(:,2),:)).^2, 2)));
    hasFaces = true;
else
    assert(isfield(src, 'VertConn'), 'seal_lbo_esi:Geometry', ...
        'sourceSpaceInfo needs Vertices+Faces or VertConn.');
    assert(size(src.VertConn,1) == size(src.VertConn,2), 'seal_lbo_esi:Geometry', 'VertConn must be square.');
    A = spones(sparse(src.VertConn) + sparse(src.VertConn)');
    A = A - spdiags(diag(A), 0, size(A,1), size(A,1));
    V = size(A, 1);
    K = spdiags(full(sum(A, 2)), 0, V, V) - A;
    a = ones(V, 1); h = 1; hasFaces = false;
end
K = (K + K') / 2;
assert(mean(diag(K)) > 0, 'seal_lbo_esi:Geometry', 'Mesh/graph has no edges.');
geo = struct('K', K, 'a', a(:), 'h', h, 'V', V, 'hasFaces', hasFaces);
end


%% =========================================================================
%% PRECOMPUTATION
%% =========================================================================
function sigma0 = anchor_from_data(S, Mc, Q)
% Default (data-driven) noise anchor; re-applied to every bootstrap replicate.
if isempty(Q), sigma0 = 0.1 * diag(S); else, sigma0 = 0.1 * mean(diag(S)) * ones(Mc, 1); end
sigma0 = max(sigma0, 1e-3*mean(sigma0) + 1e-12);
end

function p = data_prep(prep, S)
% Copy of prep with every data-dependent field recomputed for covariance S
% (geometry and kernel library are shared).
p = prep;
if prep.anchorFromData
    p.sigma0 = anchor_from_data(S, prep.Mc, prep.Q);
    p.b0 = (p.a0 + 1) * p.sigma0;
end
p.nuFloor = 1e-9 * mean(diag(S));
end

function prep = prepare(L, geo, nd, S, sigma0, Q, opts)
Md = size(L, 1); V = geo.V; a = geo.a; Mc = numel(sigma0);
prep = struct('Md', Md, 'Mc', Mc, 'V', V, 'nd', nd, 'a', a);
prep.Q = Q;
if isempty(Q), prep.tn = ones(Mc, 1); else, prep.tn = sum(Q.^2, 2); end
Lo = cell(1, nd);
for o = 1:nd, Lo{o} = L(:, o:nd:end); end
prep.tie = opts.TieStrength;
prep.epsA = 1e-3 * mean(diag(geo.K)) / mean(a);
logdetA = 0; prep.Ah = [];
if any(prep.tie > 0)
    prep.Ah = geo.K + prep.epsA * spdiags(a, 0, V, V);
    [Rh, flag, ~] = chol(prep.Ah);
    assert(flag == 0, 'seal_lbo_esi:Geometry', 'Tie-prior graph matrix is not positive definite.');
    logdetA = 2 * sum(log(full(diag(Rh))));
end
% global LBO field, kappa = sqrt(8*nu)/rho with nu = alpha - 1
prep.useGlobal = logical(opts.UseGlobal);
if prep.useGlobal
    nm = min(opts.NumModes, V - 2);
    assert(nm >= 1, 'seal_lbo_esi:Global', 'Too few vertices for the global LBO field.');
    Mm = spdiags(a, 0, V, V);
    shift = -1e-6 * mean(diag(geo.K)) / mean(a);
    eopts = struct('v0', ones(V, 1));                 % deterministic start vector
    [Psi, D] = eigs(geo.K, Mm, nm, shift, eopts);
    [lam, ord] = sort(real(diag(D)), 'ascend');
    Psi = real(Psi(:, ord)); lam = max(lam, 0);
    Rb = chol(Psi' * (a .* Psi));
    Psi = Psi / Rb;
    prep.lam = lam; prep.aPsi = a .* Psi;
    prep.Lpa = zeros(Md, nm, nd);
    for o = 1:nd, prep.Lpa(:,:,o) = Lo{o} * prep.aPsi; end
    ng = numel(opts.GlobalScales) * numel(opts.GlobalAlpha);
    prep.globalF = cell(1, ng); prep.globalH = cell(1, ng);
    prep.globalRho = zeros(1, ng); prep.globalAlpha = zeros(1, ng);
    k = 0;
    for rho = opts.GlobalScales
        for al = opts.GlobalAlpha
            k = k + 1;
            kap = sqrt(8 * (al - 1)) / rho;
            hs = (kap^2 + lam) .^ (-al);
            F = zeros(Md);
            for o = 1:nd, X = prep.Lpa(:,:,o); F = F + (X .* hs') * X'; end
            assert(trace(F) > 0, 'seal_lbo_esi:Global', 'Global kernel is unobservable.');
            c = Md / trace(F);
            prep.globalF{k} = (F + F')/2 * c; prep.globalH{k} = hs * c;
            prep.globalRho(k) = rho; prep.globalAlpha(k) = al;
        end
    end
end
% local scales: raw SPDE kernels (gamma = white-noise intensity per area)
ns = numel(opts.LocalScales);
prep.scales = cell(1, ns); prep.LH = cell(1, ns);
prep.tl = cell(1, ns); prep.Fs = cell(1, ns); prep.tF = zeros(1, ns);
prep.zs = zeros(1, ns); prep.unobs = cell(1, ns);
sa = sqrt(a);
for s = 1:ns
    rho = opts.LocalScales(s);
    sc = struct('rho', rho, 'R', [], 'P', []);
    LH = zeros(Md, V, nd);
    if rho == 0
        for o = 1:nd, LH(:,:,o) = Lo{o} .* sa'; end
    else
        kap = sqrt(8) / rho;
        [Rc, flag, Pc] = chol(kap^2 * spdiags(a, 0, V, V) + geo.K);
        assert(flag == 0, 'seal_lbo_esi:Scale', 'Scale operator is not positive definite.');
        sc.R = Rc; sc.P = Pc;
        for o = 1:nd, LH(:,:,o) = (sa .* op_solve(sc, a .* Lo{o}'))'; end
    end
    % internal per-scale scaling: gamma_internal = gamma_physical * z (outputs undo it)
    traw = sum(LH(:).^2);
    assert(isfinite(traw) && traw > 0, 'seal_lbo_esi:Scale', 'Local scale %d is entirely unobservable.', s);
    prep.zs(s) = traw / Md;
    LH = LH / sqrt(prep.zs(s));
    prep.scales{s} = sc; prep.LH{s} = LH;
    tl = zeros(V, 1); F = zeros(Md);
    for o = 1:nd, X = LH(:,:,o); tl = tl + sum(X.^2, 1)'; F = F + X*X'; end
    prep.tl{s} = tl; prep.Fs{s} = (F + F')/2; prep.tF(s) = trace(F);
    % strictly unobservable = numerically zero WITHIN this scale (unit-invariant)
    prep.unobs{s} = tl <= 64 * eps * max(tl);
end
ta = opts.TieShape;
prep.tieA = ta; prep.tieB = inf(1, ns); prep.tieConst = zeros(1, ns);
for s = 1:ns
    if prep.tie(s) > 0
        prep.tieB(s) = (ta + V/2) / prep.tie(s);
        prep.tieConst(s) = -ta*log(prep.tieB(s)) - gammaln(ta + V/2) + gammaln(ta) ...
            + V/2*log(2*pi) - 0.5*logdetA;
    end
end
prep.muSD = opts.MuPriorSD;
prep.sigma0 = sigma0(:);
prep.a0 = opts.NoisePriorDOF / 2;
prep.b0 = (prep.a0 + 1) * prep.sigma0;
prep.nuFloor = 1e-9 * mean(diag(S));
prep.partAlpha = opts.PartitionAlpha;
end

function x = op_solve(sc, b)
x = sc.P * (sc.R \ (sc.R' \ (sc.P' * b)));
end

function X = apply_H(sc, geo, Z)
if sc.rho == 0
    X = sqrt(geo.a) .* Z;
else
    X = geo.a .* op_solve(sc, sqrt(geo.a) .* Z);
end
end

function [Src, Pw, comps] = add_comp(Src, Pw, comps, Xc, k, opts)
Src = Src + Xc;
Pw(:, k) = mean(Xc.^2, 2);
if opts.ReturnComponents, comps{k} = Xc; end
end


%% =========================================================================
%% MODEL, OBJECTIVE
%% =========================================================================
function C = noise_cov(nu, prep)
if isempty(prep.Q), C = diag(nu); else, C = prep.Q' * (nu .* prep.Q); end
end

function d = noise_proj(A, prep)
% diag(Q*A*Q'): sensor statistics of the raw-channel noise components
if isempty(prep.Q), d = diag(A); else, d = sum((prep.Q * A) .* prep.Q, 2); end
end

function F = scale_cov(prep, s, g)
% L*H_s*diag(g)*H_s'*L' using only the nonzero entries of g (active set)
idx = find(g);
F = zeros(prep.Md);
for o = 1:prep.nd
    X = prep.LH{s}(:, idx, o);
    F = F + (X .* g(idx)') * X';
end
end

function C = model_cov(st, prep)
C = noise_cov(st.nu, prep);
if st.useGlobal, C = C + st.sg * prep.globalF{st.gi}; end
for s = 1:numel(st.gam)
    if st.isStat(s), C = C + st.gam{s} * prep.Fs{s};
    else, C = C + scale_cov(prep, s, st.gam{s}); end
end
C = (C + C') / 2;
end

function tr = class_traces(st, prep)
tr.noise = prep.tn' * st.nu;
tr.global = 0;
if st.useGlobal, tr.global = st.sg * prep.Md; end
tr.local = 0;
for s = 1:numel(st.gam)
    if st.isStat(s), tr.local = tr.local + st.gam{s} * prep.tF(s);
    else, tr.local = tr.local + prep.tl{s}' * st.gam{s}; end
end
end

function [trv, trC, Atot, al] = tau_state(st, prep)
tr = class_traces(st, prep);
trv = [tr.noise, tr.global, tr.local];
present = [true, st.useGlobal, ~isempty(st.gam)];
al = prep.partAlpha;
trC = sum(trv);
Atot = sum(al(present) - 1);
end

function pen = partition_penalty(st, prep)
[trv, trC, ~, al] = tau_state(st, prep);
present = [true, st.useGlobal, ~isempty(st.gam)];
pen = 0;
for c = find(present)
    if al(c) == 1, continue; end
    if trv(c) <= 0, pen = inf; return; end
    pen = pen - (al(c) - 1) * (log(trv(c)) - log(trC));
end
end

function [J, D] = objective(st, prep, S, T)
J = inf; D = inf;
C = model_cov(st, prep);
if ~all(isfinite(C(:))), return; end
[R, flag] = chol(C);
if flag ~= 0, return; end
logdetC = 2 * sum(log(diag(R)));
Ri = R \ eye(size(C));
D = 0.5 * T * (logdetC + sum(sum((Ri * Ri') .* S)));
pen = sum((prep.a0 + 1) * log(st.nu) + prep.b0 ./ st.nu);
for s = 1:numel(st.gam)
    if st.isStat(s) || prep.tie(s) == 0, continue; end
    if any(st.gam{s} <= 0), return; end
    d = log(st.gam{s}) - st.mu(s);
    q = d' * (prep.Ah * d);
    pen = pen + (prep.tieA + prep.V/2) * log(prep.tieB(s) + q/2) + prep.tieConst(s);
    pen = pen + (st.mu(s) - st.m0(s))^2 / (2*prep.muSD^2) + 0.5*log(2*pi*prep.muSD^2);
end
Jt = D + pen + partition_penalty(st, prep);
if isfinite(Jt), J = Jt; end
end

function w = closed_form(Aa, Bb, dd)
% argmin_{w>=0} Aa*w + Bb/w - dd*log(w); 0 where Aa<=0 or (Bb==0 and dd==0)
Bb = max(Bb, 0);
w = zeros(size(Aa));
ok = Aa > 0 & (Bb > 0 | dd > 0) & isfinite(Aa) & isfinite(Bb) & isfinite(dd);
w(ok) = (dd(ok) + sqrt(dd(ok).^2 + 4*Aa(ok).*Bb(ok))) ./ (2*Aa(ok));
end

function Ci = inv_spd(C)
R = chol(C);
Ri = R \ eye(size(C));
Ci = Ri * Ri';
Ci = (Ci + Ci') / 2;
end

function [p, n] = comp_stats(LH, Ci, QS, idx)
p = zeros(numel(idx), 1); n = p;
for o = 1:size(LH, 3)
    X = LH(:, idx, o);
    p = p + sum((Ci * X) .* X, 1)';
    n = n + sum((QS * X) .* X, 1)';
end
end

function [G, Nn] = comp_blocks(LH, Ci, QS, idx)
% nd x nd x k: G = B'*Ci*B, Nn = B'*Ci*S*Ci*B for each component in idx
nd = size(LH, 3); k = numel(idx);
G = zeros(nd, nd, k); Nn = G;
for o = 1:nd
    CX = Ci * LH(:, idx, o); QX = QS * LH(:, idx, o);
    for o2 = 1:nd
        X2 = LH(:, idx, o2);
        G(o, o2, :) = reshape(sum(CX .* X2, 1), 1, 1, k);
        Nn(o, o2, :) = reshape(sum(QX .* X2, 1), 1, 1, k);
    end
end
end

function st = refresh_tie_diagnostics(st, prep)
for s = 1:numel(st.gam)
    if st.isStat(s) || prep.tie(s) == 0, continue; end
    d = log(st.gam{s}) - st.mu(s);
    st.lamEff(s) = (prep.tieA + prep.V/2) / (prep.tieB(s) + (d' * (prep.Ah * d))/2);
end
end


%% =========================================================================
%% STAGE 1: H0 (stationary background), damped Fisher scoring
%% =========================================================================
function [Fd, tD, clsAll] = h0_setup(st, prep)
Fd = {}; cls = [];
if st.useGlobal, Fd{end+1} = prep.globalF{st.gi}; cls(end+1) = 2; end
for s = 1:numel(st.gam), Fd{end+1} = prep.Fs{s}; cls(end+1) = 3; end %#ok<AGROW>
tD = cellfun(@trace, Fd);
clsAll = [ones(1, prep.Mc), cls];
end

function [g, H] = h0_grad_hess(cur, th, prep, S, T, Fd, tD, clsAll)
% Gradient of the FULL H0 objective in log parameters (data + noise prior +
% partition) and its Fisher-type curvature (data Fisher + noise-prior curvature).
Mc = prep.Mc; nD = numel(Fd);
Ci = inv_spd(model_cov(cur, prep)); QS = Ci * S * Ci;
w = exp(th);
CiF = cellfun(@(F) Ci * F, Fd, 'UniformOutput', false);
if isempty(prep.Q), Wn = Ci; else, Wn = prep.Q * Ci * prep.Q'; end
g = zeros(Mc + nD, 1); H = zeros(Mc + nD);
g(1:Mc) = 0.5 * T * w(1:Mc) .* (diag(Wn) - noise_proj(QS, prep));
H(1:Mc, 1:Mc) = 0.5 * T * (w(1:Mc) * w(1:Mc)') .* Wn.^2;
for j = 1:nD
    g(Mc+j) = 0.5 * T * w(Mc+j) * (trace(CiF{j}) - sum(sum(QS .* Fd{j})));
    col = noise_proj(CiF{j} * Ci, prep);
    H(1:Mc, Mc+j) = 0.5 * T * w(1:Mc) * w(Mc+j) .* col;
    H(Mc+j, 1:Mc) = H(1:Mc, Mc+j)';
    for k = j:nD
        v = 0.5 * T * w(Mc+j) * w(Mc+k) * sum(sum(CiF{j} .* CiF{k}'));
        H(Mc+j, Mc+k) = v; H(Mc+k, Mc+j) = v;
    end
end
g(1:Mc) = g(1:Mc) + (prep.a0 + 1) - prep.b0 ./ w(1:Mc);
H(1:Mc, 1:Mc) = H(1:Mc, 1:Mc) + diag(prep.b0 ./ w(1:Mc));
[trv, trC, Atot, al] = tau_state(cur, prep);
tw = [w(1:Mc) .* prep.tn; w(Mc+1:end) .* tD(:)];
for j = 1:Mc + nD
    c = clsAll(j);
    if al(c) > 1, own = (al(c) - 1) * tw(j) / trv(c); else, own = 0; end
    g(j) = g(j) - own + Atot * tw(j) / trC;
end
end

function [st, J, info] = h0_fisher(st, prep, S, T, maxit)
Mc = prep.Mc;
[Fd, tD, clsAll] = h0_setup(st, prep);
th = log([st.nu; st.sg * ones(double(st.useGlobal), 1); cell2mat(st.gam(:))]);
J = objective(unpack_h0(st, th, Mc), prep, S, T);
damp = 1e-3; reason = 'MaxIterH0'; it = 0;
while it < maxit && isfinite(J)
    it = it + 1;
    [g, H] = h0_grad_hess(unpack_h0(st, th, Mc), th, prep, S, T, Fd, tD, clsAll);
    improved = false;
    for trial = 1:30
        Hd = H + damp * diag(diag(H)) + 1e-12 * eye(numel(g));
        % Equilibrate the existing system; keep its damping and ridge unchanged.
        scale = sqrt(diag(Hd));
        step = -((Hd ./ scale ./ scale') \ (g ./ scale)) ./ scale;
        step = min(max(step, -3), 3);
        Jn = objective(unpack_h0(st, th + step, Mc), prep, S, T);
        if isfinite(Jn) && Jn < J
            th = th + step; improved = true; damp = max(damp/3, 1e-8); break;
        end
        damp = damp * 4;
    end
    if ~improved, reason = 'NoDescent'; break; end
    dJ = J - Jn; J = Jn;
    if dJ < 1e-11 * (1 + abs(J)), reason = 'Tolerance'; break; end
end
if ~isfinite(J), reason = 'NonFinite'; end
st = unpack_h0(st, th, Mc);
gnorm = NaN;
if isfinite(J), gnorm = norm(h0_grad_hess(st, th, prep, S, T, Fd, tD, clsAll)); end
info = struct('Iterations', it, 'ExitReason', reason, 'GradNorm', gnorm);  % gradient at returned parameters
end

function st = unpack_h0(st, th, Mc)
st.nu = exp(th(1:Mc)); k = Mc;
if st.useGlobal, k = k + 1; st.sg = exp(th(k)); end
for s = 1:numel(st.gam), k = k + 1; st.gam{s} = exp(th(k)); end
end


%% =========================================================================
%% STAGE 2: MM sweep (separable surrogate tight at the current state)
%% =========================================================================
function st = mm_step(st, prep, S, T, opts) %#ok<INUSD>
ns = numel(st.gam);
for s = 1:ns     % MM step for mu: tie prior linearized at current q + Gaussian prior
    if ~st.isStat(s) && prep.tie(s) > 0
        eta = log(st.gam{s}); d = eta - st.mu(s);
        lam0 = (prep.tieA + prep.V/2) / (prep.tieB(s) + (d' * (prep.Ah * d))/2);
        e = prep.epsA; v2 = prep.muSD^2;
        st.mu(s) = (lam0 * e * (prep.a' * eta) + st.m0(s)/v2) / (lam0 * e * sum(prep.a) + 1/v2);
    end
end
Ci = inv_spd(model_cov(st, prep)); QS = Ci * S * Ci;
[trv, trC, Atot, al] = tau_state(st, prep);
bet = Atot / trC;
old = st;
% noise
nu = old.nu; t = prep.tn;
Aa = 0.5*T*noise_proj(Ci, prep) + bet*t + (prep.a0 + 1) ./ nu;
Bb = 0.5*T*nu.^2 .* noise_proj(QS, prep) + prep.b0;
dd = (al(1) - 1) * t .* nu / trv(1);
st.nu = max(closed_form(Aa, Bb, dd), prep.nuFloor);
% global
if old.useGlobal
    Fg = prep.globalF{old.gi}; sg = old.sg;
    st.sg = closed_form(0.5*T*sum(Ci(:).*Fg(:)) + bet*prep.Md, 0.5*T*sg^2*sum(QS(:).*Fg(:)), al(2) - 1);
end
% local
for s = 1:ns
    g = old.gam{s};
    if old.isStat(s)
        Fs = prep.Fs{s};
        st.gam{s} = closed_form(0.5*T*sum(Ci(:).*Fs(:)) + bet*prep.tF(s), ...
            0.5*T*g^2*sum(QS(:).*Fs(:)), (al(3) - 1) * g * prep.tF(s) / trv(3));
        continue;
    end
    tl = prep.tl{s};
    if prep.tie(s) == 0
        act = find(g > 0 & ~prep.unobs{s});
        gn = zeros(size(g));
        if ~isempty(act)
            [p, n] = comp_stats(prep.LH{s}, Ci, QS, act);
            gn(act) = closed_form(0.5*T*p + bet*tl(act), 0.5*T*g(act).^2 .* n, ...
                (al(3) - 1) * tl(act) .* g(act) / trv(3));
        end
        st.gam{s} = gn;
    else
        [p, n] = comp_stats(prep.LH{s}, Ci, QS, 1:prep.V);
        Aa = 0.5*T*p + bet*tl; Bb = 0.5*T*(g.^2).*n;
        dd = (al(3) - 1) * tl .* g / trv(3);
        eta0 = log(g); d0 = eta0 - old.mu(s);
        lam = (prep.tieA + prep.V/2) / (prep.tieB(s) + (d0' * (prep.Ah * d0))/2);
        st.lamEff(s) = lam;
        st.gam{s} = exp(newton_tied(eta0, old.mu(s), Aa, Bb, dd, lam, prep.Ah));
    end
end
end

function eta = newton_tied(eta, mu, Aa, Bb, dd, lam, Ah)
f = @(e) sum(Aa.*exp(e) + Bb.*exp(-e) - dd.*e) + 0.5*lam*((e - mu)' * (Ah * (e - mu)));
fe = f(eta); V = numel(eta);
for it = 1:15
    ex = exp(eta);
    gr = Aa.*ex - Bb./ex - dd + lam * (Ah * (eta - mu));
    Hm = spdiags(Aa.*ex + Bb./ex, 0, V, V) + lam * Ah;
    step = -(Hm \ gr);
    t = 1; accepted = false;
    while t > 1e-6
        cand = eta + t * step; fc = f(cand);
        if isfinite(fc) && fc <= fe + 1e-4 * t * (gr' * step), accepted = true; break; end
        t = t / 2;
    end
    if ~accepted, break; end
    fold = fe; eta = cand; fe = fc;
    if abs(fold - fe) < 1e-10 * (1 + abs(fe)), break; end
end
end

function f = delta_J(gm, gev, nrot, t, T, alL, tauL, Atot, tau)
% exact J(gamma) - J(0) for adding a rank-nd ARD component, others fixed
gm = gm(:)';
GG = gev(:) * gm;
data = 0.5*T*(sum(log1p(GG), 1) - gm .* sum(nrot(:) ./ (1 + GG), 1));
f = data + Atot*log1p(gm*t/tau);
% With no local penalty, an empty local class must not evaluate 0*Inf.
if alL > 1
    f = f - (alL - 1)*log1p(gm*t/tauL);
end
end

function [gb, fb] = best_gamma(G, Nn, t, T, alL, tauL, Atot, tau)
% 1-D search of dJ(gamma) for adding a rank-nd ARD component: a decade grid
% around the LCMV reference scale catches optima away from 0; if no grid point
% lowers J, shrink toward 0 (<= 60 decades); then expand by decades while
% improving and refine by golden section in log(gamma). (0,0) if no decrease.
[gev, nrot] = eig_rot(G, Nn);
f = @(x) delta_J(x, gev, nrot, t, T, alL, tauL, Atot, tau);
ref = numel(gev) / max(sum(gev), realmin);
grid = ref * 10.^(-8:8);
fv = f(grid); [fg, k] = min(fv); g = grid(k);
gb = 0; fb = 0;
if ~(fg < 0)
    g = grid(1); j = 0;
    while ~(fg < 0) && j < 60, g = g / 10; fg = f(g); j = j + 1; end
    if ~(fg < 0), return; end
end
j = 0;
while j < 60
    g2 = g * 10; f2 = f(g2);
    if ~(f2 < fg), break; end
    g = g2; fg = f2; j = j + 1;
end
lo = log(g / 10); hi = log(g * 10);
gr = (sqrt(5) - 1)/2;
x1 = hi - gr*(hi - lo); x2 = lo + gr*(hi - lo);
f1 = f(exp(x1)); f2 = f(exp(x2));
for it = 1:40
    if f1 < f2
        hi = x2; x2 = x1; f2 = f1; x1 = hi - gr*(hi - lo); f1 = f(exp(x1));
    else
        lo = x1; x1 = x2; f1 = f2; x2 = lo + gr*(hi - lo); f2 = f(exp(x2));
    end
end
cand = [fg, f1, f2]; gcand = [g, exp(x1), exp(x2)];
[fb, j] = min(cand); gb = gcand(j);
end

function [gev, nrot] = eig_rot(G, Nn)
[U, Dg] = eig((G + G')/2);
gev = max(diag(Dg), 0); nrot = diag(U' * Nn * U);
end

function [kappa, nCand] = support_penalty(rule, T, prep)
% kappa is fixed for a whole fit and for every bootstrap replicate (it depends
% only on T and on the candidate set). nCand = observable ARD centres.
nCand = 0;
for s = 1:numel(prep.tie)
    if prep.tie(s) == 0, nCand = nCand + sum(~prep.unobs{s}); end
end
if ischar(rule)
    switch rule
        case 'none', kappa = 0;
        case 'aic',  kappa = 1;
        case 'bic',  kappa = 0.5 * log(T);
        otherwise,   kappa = log(max(nCand, 1));     % 'ric'
    end
else
    kappa = double(rule);
end
end

function n = n_active(st, prep)
% number of nonzero ARD centres (the only components the penalty counts)
n = 0;
for s = 1:numel(st.gam)
    if ~st.isStat(s) && prep.tie(s) == 0, n = n + nnz(st.gam{s}); end
end
end

function b = data_gain_bound(gev, nrot, T)
% upper bound of -Delta D over gamma >= 0: sum of per-eigendirection maxima
r = nrot ./ max(gev, realmin); pos = r > 1;
b = sum(0.5*T*(r(pos) - 1 - log(r(pos))));
end

function d = removal_delta(gm, gev, nrot, t, T, alL, tauL, Atot, tau)
% exact J(without) - J(with) for removing an ARD component of size gm; G, N
% taken WITH the component. Inf if removal would empty the local class.
d = inf;
x = 1 - gm * gev;
if any(x <= 0), return; end
dd = 0.5*T*(sum(log(x)) + gm*sum(nrot ./ x));
if alL > 1
    if tauL - gm*t <= 0, return; end
    dd = dd - (alL - 1)*log1p(-gm*t/tauL);
end
d = dd + Atot*log1p(-gm*t/tau);
end

function [st, J, ndel, nadd] = support_scan(st, prep, S, T, opts, J)
% One add/delete pass on the ARD support; each accepted change lowers
% J_kappa = J + kappa*N_active.
kappa = prep.kappa; ndel = 0; nadd = 0;
% ---- deletions: exact removal change, batch accepted on J_kappa (halving)
Ci = inv_spd(model_cov(st, prep)); QS = Ci * S * Ci;
[trv, trC, Atot, al] = tau_state(st, prep);
cand = zeros(0, 3);
for s = 1:numel(st.gam)
    if st.isStat(s) || prep.tie(s) > 0, continue; end
    act = find(st.gam{s});
    if isempty(act), continue; end
    [G, Nn] = comp_blocks(prep.LH{s}, Ci, QS, act);
    for k = 1:numel(act)
        [gev, nrot] = eig_rot(G(:,:,k), Nn(:,:,k));
        dJ = removal_delta(st.gam{s}(act(k)), gev, nrot, prep.tl{s}(act(k)), T, al(3), trv(3), Atot, trC);
        if dJ - kappa <= 0, cand(end+1, :) = [dJ - kappa, s, act(k)]; end %#ok<AGROW>
    end
end
if ~isempty(cand)
    cand = sortrows(cand, 1);
    Jk = J + kappa * n_active(st, prep);
    nb = size(cand, 1);
    for trial = 1:12
        nw = st;
        for r = 1:nb, nw.gam{cand(r,2)}(cand(r,3)) = 0; end
        Jn = objective(nw, prep, S, T);
        if isfinite(Jn) && Jn + kappa * n_active(nw, prep) <= Jk
            st = nw; J = Jn; ndel = nb; break;
        end
        if nb == 1, break; end
        nb = max(1, floor(nb / 2));
    end
end
% ---- additions: safe screening bound, 1-D search, sequential accepts
for rep = 1:opts.ResurrectK
    Ci = inv_spd(model_cov(st, prep)); QS = Ci * S * Ci;
    [trv, trC, Atot, al] = tau_state(st, prep);
    if al(3) > 1 && trv(3) <= 0, break; end
    tauL = max(trv(3), realmin);
    if al(3) > 1, pb = (al(3) - 1) * log(trC / tauL); else, pb = 0; end
    best = []; bestF = -kappa;
    for s = 1:numel(st.gam)
        if st.isStat(s) || prep.tie(s) > 0, continue; end
        off = find(st.gam{s} == 0 & ~prep.unobs{s});
        if isempty(off), continue; end
        if prep.nd == 1
            [p, n] = comp_stats(prep.LH{s}, Ci, QS, off);
            r = n ./ max(p, realmin);
            bnd = zeros(size(r)); pos = r > 1;
            bnd(pos) = 0.5*T*(r(pos) - 1 - log(r(pos)));
            bnd = bnd + pb;
            keep = find(bnd > kappa);
            if isempty(keep), continue; end
            [~, o2] = sort(bnd(keep), 'descend'); keep = keep(o2(1:min(20, numel(o2))));
            idx = off(keep);
            [G, Nn] = comp_blocks(prep.LH{s}, Ci, QS, idx);
        else
            [G, Nn] = comp_blocks(prep.LH{s}, Ci, QS, off);
            bnd = zeros(numel(off), 1);
            for k = 1:numel(off)
                [gev, nrot] = eig_rot(G(:,:,k), Nn(:,:,k));
                bnd(k) = data_gain_bound(gev, nrot, T) + pb;
            end
            keep = find(bnd > kappa);
            if isempty(keep), continue; end
            [~, o2] = sort(bnd(keep), 'descend'); keep = keep(o2(1:min(20, numel(o2))));
            G = G(:,:,keep); Nn = Nn(:,:,keep); idx = off(keep);
        end
        for k = 1:numel(idx)
            [gb, fb] = best_gamma(G(:,:,k), Nn(:,:,k), prep.tl{s}(idx(k)), T, al(3), tauL, Atot, trC);
            if fb < bestF, bestF = fb; best = [s, idx(k), gb]; end
        end
    end
    if isempty(best), break; end
    cnd = st; cnd.gam{best(1)}(best(2)) = best(3);
    Jt = objective(cnd, prep, S, T);
    if ~(isfinite(Jt) && Jt + kappa < J), break; end
    st = cnd; J = Jt; nadd = nadd + 1;
end
end


%% =========================================================================
%% DRIVERS
%% =========================================================================
function th = pack_st(st)
th = log(st.nu);
if st.useGlobal, th = [th; log(st.sg)]; end
for s = 1:numel(st.gam), th = [th; log(st.gam{s}(:))]; end %#ok<AGROW>
end

function st = unpack_st(st, th)
Mc = numel(st.nu); k = Mc;
st.nu = exp(th(1:Mc));
if st.useGlobal, k = k + 1; st.sg = exp(th(k)); end
for s = 1:numel(st.gam)
    n = numel(st.gam{s});
    st.gam{s} = exp(th(k+1:k+n)); k = k + n;
end
end

function [cand, Jc, nmm] = mm_cycle(st, prep, S, T, opts, nmm)
% One MM (or SQUAREM) cycle on a fixed support; never exceeds the MM budget.
if opts.Accelerate && nmm + 2 <= opts.MaxIter
    s1 = mm_step(st, prep, S, T, opts); s2 = mm_step(s1, prep, S, T, opts); nmm = nmm + 2;
    cand = s2; Jc = objective(s2, prep, S, T);
    t0 = pack_st(st); t1 = pack_st(s1); t2 = pack_st(s2);
    ok = isfinite(t0) & isfinite(t1) & isfinite(t2);
    r = zeros(size(t0)); v = r;
    r(ok) = t1(ok) - t0(ok); v(ok) = t2(ok) - t1(ok); v = v - r;
    nv = norm(v);
    if nv > 0 && isfinite(nv)
        stepA = -norm(r) / nv;
        if stepA < -1
            tp = t2;
            tp(ok) = t0(ok) - 2*stepA*r(ok) + stepA^2*v(ok);
            tp(ok) = t2(ok) + min(max(tp(ok) - t2(ok), -10), 10);   % cap the jump
            stp = unpack_st(st, tp);
            if nmm + 1 <= opts.MaxIter && all(isfinite(tp(ok))) && isfinite(objective(stp, prep, S, T))
                sp = mm_step(stp, prep, S, T, opts); nmm = nmm + 1;
                Jp = objective(sp, prep, S, T);
                if isfinite(Jp) && Jp < Jc, cand = sp; Jc = Jp; end
            end
        end
    end
else
    cand = mm_step(st, prep, S, T, opts); nmm = nmm + 1;
    Jc = objective(cand, prep, S, T);
end
end

function [st, J, hist, info] = run_h1(st, prep, S, T, opts, hist)
% MM on a fixed ARD support + add/delete scans; every accepted step lowers
% J_kappa = J + kappa*N_active (MM never creates new support). A scan runs on
% stall (or periodically) and always once before exit. hist rows: {tag, J, J_kappa}.
kappa = prep.kappa;
J = objective(st, prep, S, T);
Jk = J + kappa * n_active(st, prep);
hist(end+1, :) = {'H1', J, Jk};
nmm = 0; cyc = 0; stable = 0; reason = 'MaxIter'; ndel = 0; nadd = 0; nscan = 0;
sinceScan = 0; changed = true; lastCh = inf;
periodic = strcmp(opts.ActiveSetScan, 'periodic');
while true
    budgetLeft = nmm < opts.MaxIter;
    if budgetLeft
        [cand, Jc, nmm] = mm_cycle(st, prep, S, T, opts, nmm);
        Jkc = Jc + kappa * n_active(cand, prep);
        if ~isfinite(Jc) || Jkc > Jk + 1e-12 * abs(Jk)
            hist(end+1, :) = {'H1:reject', Jc, Jkc}; %#ok<AGROW>
            reason = 'Rejected'; budgetLeft = false;
        else
            lastCh = abs(Jk - Jkc) / (prep.Md * T);
            st = cand; J = Jc; Jk = Jkc; cyc = cyc + 1; sinceScan = sinceScan + 1;
            hist(end+1, :) = {'H1', J, Jk}; %#ok<AGROW>
            if lastCh < opts.Tol, stable = stable + 1; else, stable = 0; end
        end
    end
    converged = budgetLeft && stable >= 3 && cyc >= 5;
    final = ~budgetLeft || converged || nmm >= opts.MaxIter;
    if periodic
        due = sinceScan >= opts.ResurrectEvery;
    else
        due = (changed && sinceScan >= 1 && (stable >= 1 || lastCh < opts.ScanTol)) || ...
            sinceScan >= 10 * opts.ResurrectEvery;
    end
    if due || final
        [st, J, d, a] = support_scan(st, prep, S, T, opts, J);
        nscan = nscan + 1; ndel = ndel + d; nadd = nadd + a; sinceScan = 0;
        Jk = J + kappa * n_active(st, prep);
        changed = (d + a) > 0;
        if changed, hist(end+1, :) = {'H1:scan', J, Jk}; stable = 0; end %#ok<AGROW>
        if final && (~changed || nmm >= opts.MaxIter || strcmp(reason, 'Rejected'))
            if converged && ~changed, reason = 'Tolerance'; end
            break;
        end
    elseif final
        break;
    end
end
info = struct('MMEvaluations', nmm, 'Cycles', cyc, 'ExitReason', reason, 'Deleted', ndel, ...
    'Added', nadd, 'Scans', nscan, 'Kappa', kappa, 'ObjectivePenalized', Jk);
end

function res = fit_model(S, T, prep, opts, verbose)
Md = prep.Md; ns = numel(prep.scales); V = prep.V;
trS = trace(S);
sig = max(trS - prep.tn' * prep.sigma0, 0.1 * trS);
base = struct('nu', prep.sigma0, 'sg', 0, 'useGlobal', prep.useGlobal, 'gi', 1, ...
    'gam', {cell(1, ns)}, 'isStat', true(1, ns), 'mu', zeros(1, ns), 'm0', zeros(1, ns), ...
    'lamEff', nan(1, ns));
for s = 1:ns, base.gam{s} = 0.5 * sig / ns / prep.tF(s); end
if prep.useGlobal, ng = numel(prep.globalF); else, ng = 1; end
bestJ = inf; best = base; h0info = struct('Iterations', 0, 'ExitReason', 'None', 'GradNorm', NaN);
for gi = 1:ng
    st = base; st.gi = gi;
    if prep.useGlobal, st.sg = 0.5 * sig / Md; end
    [st, J, info] = h0_fisher(st, prep, S, T, opts.MaxIterH0);
    if verbose && prep.useGlobal
        fprintf('[H0] global rho=%.3g alpha=%g  J=%.6g (%s)\n', prep.globalRho(gi), ...
            prep.globalAlpha(gi), J, info.ExitReason);
    end
    if J < bestJ, bestJ = J; best = st; h0info = info; end
end
st = best; J0 = bestJ;
if ~isfinite(J0)
    error('seal_lbo_esi:H0Failed', 'No H0 candidate reached a finite objective.');
end
[~, D0] = objective(st, prep, S, T);
H0 = st;
hist = {'H0', J0, J0};
for s = 1:ns
    gbar = st.gam{s};
    g = gbar * ones(V, 1);
    if prep.tie(s) == 0, g(prep.unobs{s}) = 0; end
    st.gam{s} = g; st.mu(s) = log(gbar); st.m0(s) = log(gbar); st.isStat(s) = false;
end
if ~isfinite(objective(st, prep, S, T))
    error('seal_lbo_esi:H1Init', 'H1 initialization has a non-finite objective.');
end
[st, J1, hist, h1info] = run_h1(st, prep, S, T, opts, hist);
[~, D1] = objective(st, prep, S, T);
if verbose
    fprintf('[H1] J=%.6g  LR=%.4g  active ARD comps: %s  exit: %s\n', J1, 2*(D0 - D1), ...
        mat2str(cellfun(@(g) nnz(g), st.gam)), h1info.ExitReason);
end
res = struct('state', st, 'J', J1, 'H0', H0, 'J0', J0, 'D0', D0, 'D1', D1, ...
    'LR', 2*(D0 - D1), 'hist', {hist}, 'h0info', h0info, 'h1info', h1info);
end


%% =========================================================================
%% DIAGNOSTICS: Fisher information over variance blocks
%% =========================================================================
function out = fim_diag(st, prep, T)
Ci = inv_spd(model_cov(st, prep));
names = {'noise'}; B = {noise_cov(st.nu, prep)};
if st.useGlobal, names{end+1} = 'global'; B{end+1} = st.sg * prep.globalF{st.gi}; end
for s = 1:numel(st.gam)
    names{end+1} = sprintf('scale%d', s); %#ok<AGROW>
    if st.isStat(s), F = st.gam{s} * prep.Fs{s}; else, F = scale_cov(prep, s, st.gam{s}); end
    B{end+1} = F; %#ok<AGROW>
end
nb = numel(B); CiB = cellfun(@(F) Ci * F, B, 'UniformOutput', false);
I = zeros(nb);
for j = 1:nb
    for k = j:nb
        I(j,k) = 0.5 * T * sum(sum(CiB{j} .* CiB{k}')); I(k,j) = I(j,k);
    end
end
[U, Dv] = eig((I + I')/2);
ev = diag(Dv);
tol = 1e-8 * max(max(ev), realmin);
nullV = U(:, ev <= tol);
involved = diag(I) <= 0;
if ~isempty(nullV), involved = involved | max(abs(nullV), [], 2) > 1e-3; end
Cov = pinv((I + I')/2, tol);
se = sqrt(max(diag(Cov), 0)); se(involved) = NaN;
d = sqrt(max(diag(Cov), realmin));
Corr = Cov ./ (d * d'); Corr(involved, :) = NaN; Corr(:, involved) = NaN;
out = struct('Names', {names}, 'Information', I, 'Eigenvalues', ev, 'Rank', sum(ev > tol), ...
    'NullVectors', nullV, 'LogAmplitudeSE', se, 'Correlation', Corr, ...
    'Note', ['Conditional on fixed within-block shapes; local curvature of the data term ' ...
             'only (no priors, no nuisance profiling). NaN = not identifiable.']);
end
