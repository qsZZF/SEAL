function [Source_Estimate, Parameters] = seal_EB_GlobalCoarseLocal_Stage1(Data, L, sourceSpaceInfo, varargin)
%SEAL_EB_GLOBALCOARSELOCAL_STAGE1 Stage-1 global/coarse-local Bayesian ESI.
%
% Model
%   Yw = A * D * Z + E
%   D  = [Dglobal, Dcoarse]
%   Z_i(:,t) ~ N(0, theta_i I),   E(:,t) ~ N(0, beta I)
%
% Data may be channels x samples or channels x samples x trials.
% This implementation assumes one source component per cortical location.
%
% Default spatial construction
%   1) Compute cotangent LBO and lumped mass from sourceSpaceInfo.
%   2) Compute low-order LBO modes if GlobalBasis is not supplied.
%   3) Merge adjacent global spectral groups when their noise-whitened
%      sensor covariance patterns are not distinguishable.
%   4) Build coarse compact local patches from the cortical adjacency and
%      remove sensor-near-equivalent duplicates.
%
% Supported sourceSpaceInfo fields (aliases accepted)
%   Vertices / vertices / rr / GridLoc / SourceLoc
%   Faces    / faces    / tris / Triangles / tri
%   Stiffness / LBOStiffness / CotangentLaplacian       (optional)
%   MassMatrix / Mass / LumpedMass / VertexMass         (optional)
%   VertConn / Connectivity / Adjacency                 (optional)
%   SourceVertexIndices / VertexIndices / VertInd / inside (optional)
%
% Main options
%   GlobalBasis              []      precomputed physical-coordinate LBO modes
%   NumGlobalModes           80
%   GlobalMinGroupSize       2
%   GlobalMaxGroupSize       12
%   GlobalSensorSimilarity   0.97    adjacent covariance-shape similarity
%   CoarseHopRadius          5
%   CoarseCenterSpacing      5
%   MaxCoarseBlocks          200
%   LocalSensorSimilarity    0.995   remove sensor-near-equivalent patches
%   SourceMass               []
%   NoiseCovariance          []
%   NumOrientations          1       fixed orientation only
%   ClampNegativeCotangent   true
%   MaxIterations            100
%   Tolerance                1e-5
%   Damping                  0.2
%   Display                  true

%% ------------------------- Input parsing --------------------------------
p = inputParser;
p.CaseSensitive = false;

addRequired(p, 'Data', @(x) isnumeric(x) && (ismatrix(x) || ndims(x) == 3));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'GlobalBasis', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'NumGlobalModes', 80, @(x) isscalar(x) && x >= 1);
addParameter(p, 'GlobalMinGroupSize', 2, @(x) isscalar(x) && x >= 1);
addParameter(p, 'GlobalMaxGroupSize', 12, @(x) isscalar(x) && x >= 1);
addParameter(p, 'GlobalSensorSimilarity', 0.97, ...
    @(x) isscalar(x) && x >= 0 && x <= 1);

addParameter(p, 'CoarseHopRadius', 5, @(x) isscalar(x) && x >= 0);
addParameter(p, 'CoarseCenterSpacing', 5, @(x) isscalar(x) && x >= 1);
addParameter(p, 'MaxCoarseBlocks', 200, @(x) isscalar(x) && x >= 1);
addParameter(p, 'LocalSensorSimilarity', 0.995, ...
    @(x) isscalar(x) && x >= 0 && x <= 1);

addParameter(p, 'SourceMass', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'NoiseCovariance', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'NumOrientations', 1, ...
    @(x) isscalar(x) && x >= 1 && x == fix(x));
addParameter(p, 'ClampNegativeCotangent', true, ...
    @(x) islogical(x) || ismember(x, [0 1]));

addParameter(p, 'InitialPower', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'InitialNoise', 1, @(x) isscalar(x) && x > 0);
addParameter(p, 'UpdateNoise', true, @(x) islogical(x) || ismember(x, [0 1]));
addParameter(p, 'MaxIterations', 100, @(x) isscalar(x) && x >= 1);
addParameter(p, 'Tolerance', 1e-5, @(x) isscalar(x) && x > 0);
addParameter(p, 'Damping', 0.2, @(x) isscalar(x) && x >= 0 && x < 1);
addParameter(p, 'PowerFloor', 1e-12, @(x) isscalar(x) && x > 0);
addParameter(p, 'NoiseFloor', 1e-8, @(x) isscalar(x) && x > 0);
addParameter(p, 'Ridge', 1e-10, @(x) isscalar(x) && x > 0);
addParameter(p, 'Display', true, @(x) islogical(x) || ismember(x, [0 1]));

parse(p, Data, L, sourceSpaceInfo, varargin{:});
opt = p.Results;

%% ------------------------- Dimensions and trials -------------------------
[M, N] = size(L);
if opt.NumOrientations ~= 1
    error('seal_EB_GlobalCoarseLocal_Stage1:UnsupportedOrientations', ...
        'Stage1 currently supports fixed-orientation leadfields only.');
end
[Ycat, dataShape] = concatenate_trials(double(Data));
if size(Ycat, 1) ~= M
    error('Data and L must have the same number of channels.');
end
nSample = size(Ycat, 2);

%% ------------------------- Noise whitening ------------------------------
Cn = get_noise_covariance(opt.NoiseCovariance, M);
[Wn, CnUsed] = inverse_sqrt_spd(Cn, opt.Ridge);
Yw = Wn * Ycat;
Lw = Wn * double(L);

%% ------------------------- Surface geometry and LBO ---------------------
[surface, mass] = prepare_surface_geometry( ...
    sourceSpaceInfo, opt.SourceMass, N, ...
    logical(opt.ClampNegativeCotangent), opt.Ridge);

sqrtMass = sqrt(mass);
invSqrtMass = 1 ./ sqrtMass;
A = bsxfun(@times, Lw, invSqrtMass');

[PhiPhysical, mu, basisMethod] = get_or_compute_lbo_basis( ...
    opt.GlobalBasis, sourceSpaceInfo, surface, ...
    round(opt.NumGlobalModes), opt.Ridge);

% Convert physical source coordinates j to area-whitened coordinates x=M^(1/2)j.
PhiWhite = bsxfun(@times, PhiPhysical, sqrtMass);
PhiWhite = orthonormalize_columns(PhiWhite, opt.Ridge);

%% ------------------------- Global blocks --------------------------------
[Dglobal, globalInfo] = build_sensor_grouped_global_blocks( ...
    PhiWhite, mu, A, round(opt.GlobalMinGroupSize), ...
    round(opt.GlobalMaxGroupSize), opt.GlobalSensorSimilarity, opt.Ridge);

%% ------------------------- Coarse local blocks --------------------------
[DcoarseRaw, coarseInfo] = build_coarse_local_blocks( ...
    surface.Adjacency, sqrtMass, round(opt.CoarseHopRadius), ...
    round(opt.CoarseCenterSpacing), opt.MaxCoarseBlocks, opt.Ridge);

[Dcoarse, keepLocal, localSimilarity] = compress_local_blocks( ...
    DcoarseRaw, A, opt.LocalSensorSimilarity, opt.Ridge);
coarseInfo.RawNumBlocks = numel(DcoarseRaw);
coarseInfo.KeptIndices = keepLocal;
coarseInfo.NumBlocks = numel(Dcoarse);
coarseInfo.SensorSimilarity = localSimilarity;
coarseInfo.Centers = coarseInfo.Centers(keepLocal);
coarseInfo.Supports = coarseInfo.Supports(keepLocal);

Dblocks = [Dglobal; Dcoarse];
blockType = [repmat("global", numel(Dglobal), 1); ...
             repmat("coarse_local", numel(Dcoarse), 1)];
if isempty(Dblocks)
    error('No spatial blocks were constructed.');
end

Hblocks = cellfun(@(D) A * D, Dblocks, 'UniformOutput', false);
nBlock = numel(Dblocks);
blockSizes = cellfun(@(D) size(D, 2), Dblocks);
blockEnds = cumsum(blockSizes);
blockStarts = [1; blockEnds(1:end-1) + 1];
Dall = cat(2, Dblocks{:});
Hall = cat(2, Hblocks{:});
columnBlock = repelem((1:nBlock)', blockSizes);
sensorCovarianceAtoms = zeros(M * M, nBlock);
for iBlock = 1:nBlock
    atom = Hblocks{iBlock} * Hblocks{iBlock}';
    sensorCovarianceAtoms(:, iBlock) = atom(:);
end

%% ------------------------- Initialization -------------------------------
if isempty(opt.InitialPower)
    theta = initialize_power(Yw, Hblocks, opt.InitialNoise, opt.PowerFloor);
else
    theta = max(double(opt.InitialPower(:)), opt.PowerFloor);
    if numel(theta) ~= nBlock
        error('InitialPower must contain one value per spatial block.');
    end
end
beta = max(double(opt.InitialNoise), opt.NoiseFloor);

nllHistory = nan(opt.MaxIterations, 1);
thetaHistory = nan(nBlock, opt.MaxIterations);
betaHistory = nan(opt.MaxIterations, 1);

% Long real-valued records need only sensor sufficient statistics until output.
useSensorStatistics = nSample >= M && isreal(Yw) && isreal(Hall);
if useSensorStatistics
    dataCovariance = (Yw * Yw') / nSample;
end

if opt.Display
    fprintf('\n--- SEAL Stage-1 Global/Coarse-Local EB ---\n');
    fprintf('  Channels: %d, sources: %d, samples: %d, trials: %d\n', ...
        M, N, nSample, dataShape.NumTrials);
    fprintf('  Surface method: %s; LBO basis: %s\n', ...
        surface.Method, basisMethod);
    fprintf('  Global modes: %d -> %d sensor-distinguishable groups\n', ...
        size(PhiWhite, 2), numel(Dglobal));
    fprintf('  Coarse-local blocks: %d raw -> %d retained\n', ...
        numel(DcoarseRaw), numel(Dcoarse));
end

%% ------------------------- EM iterations --------------------------------
for iter = 1:opt.MaxIterations
    Cy = make_sensor_covariance(sensorCovarianceAtoms, theta, beta, M);
    [Rchol, Cy] = chol_spd(Cy, opt.Ridge);
    % P*S*P can square conditioning; retain time-domain products near singularity.
    useIterationStatistics = useSensorStatistics && rcond(Cy) >= eps^(1/4);
    if useIterationStatistics
        CyInverse = solve_chol(Rchol, eye(M));
        weightedCovariance = CyInverse * dataCovariance * CyInverse';
        sensitivity = real(reshape(CyInverse.', 1, []) * sensorCovarianceAtoms)';
        meanEnergy = nSample * theta.^2 .* max(real( ...
            reshape(weightedCovariance.', 1, []) * sensorCovarianceAtoms)', 0);
        trPost = max(theta .* blockSizes - theta.^2 .* sensitivity, 0);
        thetaNew = (meanEnergy + nSample * trPost) ./ max(nSample * blockSizes, 1);
        nllHistory(iter) = marginal_nll_sensor(Rchol, CyInverse, dataCovariance, nSample);
    else
        CyInvY = solve_chol(Rchol, Yw);
        CyInvHall = solve_chol(Rchol, Hall);
        HallTCyInvY = Hall' * CyInvY;
        nllHistory(iter) = marginal_nll(Rchol, CyInvY, Yw, nSample);

        thetaNew = zeros(nBlock, 1);
        for iBlock = 1:nBlock
            Hi = Hblocks{iBlock};
            di = size(Hi, 2);
            columns = blockStarts(iBlock):blockEnds(iBlock);

            Zi = theta(iBlock) * HallTCyInvY(columns, :);
            CyInvHi = CyInvHall(:, columns);
            trPost = theta(iBlock) * di ...
                - theta(iBlock)^2 * real(sum(Hi .* CyInvHi, 'all'));
            trPost = max(trPost, 0);

            thetaNew(iBlock) = ...
                (sum(abs(Zi).^2, 'all') + nSample * trPost) ...
                / max(nSample * di, 1);
        end
    end
    thetaHistory(:, iter) = theta;
    betaHistory(iter) = beta;
    thetaNew = max(real(thetaNew), opt.PowerFloor);

    if opt.UpdateNoise
        Kprior = Cy - beta * eye(M);
        if useIterationStatistics
            residualOperator = eye(M) - Kprior * CyInverse;
            residualEnergy = nSample * real(sum( ...
                (residualOperator * dataCovariance) .* residualOperator, 'all'));
            inverseTrace = trace(CyInverse);
        else
            fitted = Kprior * CyInvY;
            residual = Yw - fitted;
            residualEnergy = sum(abs(residual).^2, 'all');
            inverseTrace = trace(solve_chol(Rchol, eye(M)));
        end

        noisePosteriorTrace = max(real(M * beta - beta^2 * inverseTrace), 0);
        betaNew = ...
            (residualEnergy + nSample * noisePosteriorTrace) ...
            / max(M * nSample, 1);
        betaNew = max(real(betaNew), opt.NoiseFloor);
    else
        betaNew = beta;
    end

    rho = opt.Damping;
    thetaCandidate = rho * theta + (1-rho) * thetaNew;
    betaCandidate = rho * beta + (1-rho) * betaNew;

    CyCandidate = make_sensor_covariance( ...
        sensorCovarianceAtoms, thetaCandidate, betaCandidate, M);
    [Rcand, CyCandidate] = chol_spd(CyCandidate, opt.Ridge);
    if useSensorStatistics && rcond(CyCandidate) >= eps^(1/4)
        nllCandidate = marginal_nll_sensor( ...
            Rcand, solve_chol(Rcand, eye(M)), dataCovariance, nSample);
    else
        nllCandidate = marginal_nll( ...
            Rcand, solve_chol(Rcand, Yw), Yw, nSample);
    end

    if nllCandidate <= nllHistory(iter) + 1e-10
        theta = thetaCandidate;
        beta = betaCandidate;
    else
        CyUndamped = make_sensor_covariance( ...
            sensorCovarianceAtoms, thetaNew, betaNew, M);
        [Rundamped, CyUndamped] = chol_spd(CyUndamped, opt.Ridge);
        if useSensorStatistics && rcond(CyUndamped) >= eps^(1/4)
            nllUndamped = marginal_nll_sensor( ...
                Rundamped, solve_chol(Rundamped, eye(M)), dataCovariance, nSample);
        else
            nllUndamped = marginal_nll( ...
                Rundamped, solve_chol(Rundamped, Yw), Yw, nSample);
        end
        if nllUndamped <= nllHistory(iter) + 1e-10
            theta = thetaNew;
            beta = betaNew;
        end
    end

    if opt.Display && (iter == 1 || mod(iter, 10) == 0)
        fprintf('  Iter %3d: NLL=%.6g, beta=%.3e, active=%d/%d\n', ...
            iter, nllHistory(iter), beta, ...
            nnz(theta > 100 * opt.PowerFloor), nBlock);
    end

    if iter > 1
        relChange = abs(nllHistory(iter) - nllHistory(iter-1)) ...
            / max(abs(nllHistory(iter-1)), 1);
        if relChange < opt.Tolerance
            break;
        end
    end
end

nllHistory = nllHistory(1:iter);
thetaHistory = thetaHistory(:, 1:iter);
betaHistory = betaHistory(1:iter);

%% ------------------------- Final posterior -------------------------------
Cy = make_sensor_covariance(sensorCovarianceAtoms, theta, beta, M);
[Rchol, Cy] = chol_spd(Cy, opt.Ridge);
CyInvY = solve_chol(Rchol, Yw);

Zall = zeros(size(Dall, 2), nSample);

blockPosteriorMean = cell(nBlock, 1);
blockPosteriorTrace = zeros(nBlock, 1);
CyInvHall = solve_chol(Rchol, Hall);
HallTCyInvY = Hall' * CyInvY;

for iBlock = 1:nBlock
    columns = blockStarts(iBlock):blockEnds(iBlock);
    di = blockSizes(iBlock);

    Zi = theta(iBlock) * HallTCyInvY(columns, :);
    Zall(columns, :) = Zi;
    blockPosteriorMean{iBlock} = Zi;
    blockPosteriorTrace(iBlock) = max( ...
        theta(iBlock) * di ...
        - theta(iBlock)^2 * real(sum( ...
        Hall(:, columns) .* CyInvHall(:, columns), 'all')), 0);
end

globalColumns = blockType(columnBlock) == "global";
Xtotal = Dall * Zall;
Xglobal = Dall(:, globalColumns) * Zall(globalColumns, :);
Xcoarse = Xtotal - Xglobal;
columnVariance = theta(columnBlock);
priorVar = abs(Dall).^2 * columnVariance;
CxAt = (Dall .* columnVariance') * Hall';

CyInvAtCx = solve_chol(Rchol, CxAt');
posteriorVar = max(priorVar - sum(CxAt .* CyInvAtCx', 2), 0);
varianceReduction = 1 - posteriorVar ./ max(priorVar, opt.Ridge);

Jtotal = bsxfun(@times, Xtotal, invSqrtMass);
Jglobal = bsxfun(@times, Xglobal, invSqrtMass);
Jcoarse = bsxfun(@times, Xcoarse, invSqrtMass);
Source_Estimate = restore_trials(Jtotal, dataShape);

%% ------------------------- SEAL-style outputs ----------------------------
Parameters.AlgorithmMode = 'EB-GlobalCoarseLocal-Stage1';
Parameters.ModelEquation = ...
    'Yw = A * (Dglobal*Zglobal + Dcoarse*Zcoarse) + E';

Parameters.SourcePosteriorMean = Source_Estimate;
Parameters.SourceGlobalMean = restore_trials(Jglobal, dataShape);
Parameters.SourceCoarseLocalMean = restore_trials(Jcoarse, dataShape);

Parameters.GlobalBasis = PhiPhysical;
Parameters.GlobalEigenvalues = mu;
Parameters.GlobalBasisBlocks = Dglobal;
Parameters.CoarseLocalBasisBlocks = Dcoarse;
Parameters.AllBasisBlocks = Dblocks;
Parameters.BlockType = blockType;
Parameters.BlockPower = theta;
Parameters.GlobalPower = theta(blockType == "global");
Parameters.CoarseLocalPower = theta(blockType == "coarse_local");
Parameters.BlockPosteriorMean = blockPosteriorMean;
Parameters.BlockPosteriorTrace = blockPosteriorTrace;

Parameters.SensorForward = A;
Parameters.SensorBasisBlocks = Hblocks;
Parameters.SensorCovariance = Cy;
Parameters.NoiseVarianceWhite = beta;
Parameters.NoiseCovarianceUsed = CnUsed;

Parameters.SourceMass = mass;
Parameters.SurfaceInfo = surface;
Parameters.PriorVarianceWhiteSource = priorVar;
Parameters.PosteriorVarianceWhiteSource = posteriorVar;
Parameters.VarianceReduction = varianceReduction;
Parameters.GlobalBasisInfo = globalInfo;
Parameters.CoarseLocalBasisInfo = coarseInfo;

Parameters.CostHistory = nllHistory;
Parameters.PowerHistory = thetaHistory;
Parameters.NoiseHistory = betaHistory;
Parameters.NumIterationsPerformed = iter;
Parameters.NumTrials = dataShape.NumTrials;
Parameters.SamplesPerTrial = dataShape.NumSamples;
Parameters.OptionsPassed = opt;
end

%% ========================================================================
function [Ycat, info] = concatenate_trials(Data)
if ismatrix(Data)
    Ycat = Data;
    info.NumTrials = 1;
    info.NumSamples = size(Data, 2);
    info.WasThreeDimensional = false;
else
    [M, T, R] = size(Data);
    Ycat = reshape(Data, M, T * R);
    info.NumTrials = R;
    info.NumSamples = T;
    info.WasThreeDimensional = true;
end
end

function Data = restore_trials(DataCat, info)
if info.WasThreeDimensional
    Data = reshape(DataCat, size(DataCat, 1), ...
        info.NumSamples, info.NumTrials);
else
    Data = DataCat;
end
end

%% ========================================================================
function Cn = get_noise_covariance(CnInput, M)
if isempty(CnInput)
    Cn = eye(M);
elseif isscalar(CnInput)
    Cn = double(CnInput) * eye(M);
else
    Cn = double(CnInput);
    if ~isequal(size(Cn), [M M])
        error('NoiseCovariance must be scalar or channels x channels.');
    end
    Cn = (Cn + Cn') / 2;
end
end

%% ========================================================================
function [surface, mass] = prepare_surface_geometry(S, massInput, N, clampCot, ridge)
% Prefer precomputed cotangent operators; otherwise build them from the mesh.
idx = pick_source_indices(S, N);
Lraw = pick_field(S, {'Stiffness','LBOStiffness','CotangentLaplacian'});
Mraw = pick_field(S, {'MassMatrix','Mass','LumpedMass','VertexMass'});
Vfull = pick_field(S, {'Vertices','vertices','rr','GridLoc','SourceLoc'});
Ffull = pick_field(S, {'Faces','faces','tris','Triangles','tri'});
Araw = pick_field(S, {'VertConn','Connectivity','Adjacency'});

V = [];
F = [];
negFrac = 0;

if ~isempty(Lraw) && ~isempty(Mraw)
    [Lcot, Mgeom, idx] = select_precomputed_operators(Lraw, Mraw, idx, N);
    method = 'precomputed_cotangent';
elseif ~isempty(Vfull) && ~isempty(Ffull)
    [V, F, idx] = select_active_surface(Vfull, Ffull, idx, N);
    [Lcot, Mgeom, negFrac] = cotangent_surface_operators( ...
        V, F, clampCot, ridge);
    method = 'cotangent_from_mesh';
else
    Lcot = [];
    Mgeom = [];
    method = 'graph_only';
end

if isempty(massInput)
    if ~isempty(Mgeom)
        mass = full(sum(Mgeom, 2));
    else
        mass = pick_field(S, ...
            {'SourceMass','MassMatrix','Mass','LumpedMass','VertexMass'});
        if isempty(mass)
            mass = ones(N, 1);
            warning('No geometric mass found; using unit source mass.');
        elseif ~isvector(mass)
            mass = full(sum(mass, 2));
        end
    end
else
    mass = double(massInput(:));
end

mass = real(mass(:));
if numel(mass) ~= N || any(~isfinite(mass) | mass <= 0)
    error('Source mass must contain N positive finite entries.');
end

if ~isempty(F)
    adjacency = mesh_adjacency(F, N);
elseif ~isempty(Araw)
    Araw = sparse(Araw);
    if ~isempty(idx) && size(Araw,1) ~= N
        Araw = Araw(idx,idx);
    end
    adjacency = clean_adjacency(Araw, N);
elseif ~isempty(Lcot)
    adjacency = spones(-Lcot);
    adjacency = clean_adjacency(adjacency, N);
else
    adjacency = sparse(N, N);
end

surface = struct();
surface.Method = method;
surface.Vertices = V;
surface.Faces = F;
surface.SourceVertexIndices = idx;
surface.Stiffness = Lcot;
if isempty(Mgeom)
    surface.MassMatrix = spdiags(mass, 0, N, N);
else
    surface.MassMatrix = sparse(Mgeom);
end
surface.VertexMass = mass;
surface.Adjacency = adjacency;
surface.NegativeCotangentFraction = negFrac;

if ~isempty(Lcot)
    Mi = spdiags(1 ./ sqrt(mass), 0, N, N);
    Delta = Mi * sparse(Lcot) * Mi;
    surface.NormalizedLBO = (Delta + Delta') / 2;
else
    surface.NormalizedLBO = [];
end
end

%% ========================================================================
function [Phi, mu, method] = get_or_compute_lbo_basis(PhiInput, S, surface, nMode, ridge)
if ~isempty(PhiInput)
    Phi = double(PhiInput);
    mu = pick_field(S, {'GlobalEigenvalues','LBOEigenvalues','mu'});
    method = 'input_GlobalBasis';
elseif isfield(S, 'GlobalBasis') && ~isempty(S.GlobalBasis)
    Phi = double(S.GlobalBasis);
    mu = pick_field(S, {'GlobalEigenvalues','LBOEigenvalues','mu'});
    method = 'sourceSpaceInfo.GlobalBasis';
elseif isfield(S, 'Phi') && ~isempty(S.Phi)
    Phi = double(S.Phi);
    mu = pick_field(S, {'mu','GlobalEigenvalues','LBOEigenvalues'});
    method = 'sourceSpaceInfo.Phi';
elseif ~isempty(surface.Stiffness)
    [Phi, mu] = solve_generalized_lbo( ...
        surface.Stiffness, surface.MassMatrix, nMode, ridge);
    method = 'computed_cotangent_LBO';
else
    error(['Unable to construct global LBO basis. Provide a triangular mesh, ', ...
        'precomputed stiffness/mass, or GlobalBasis.']);
end

if size(Phi, 1) ~= numel(surface.VertexMass)
    error('GlobalBasis must have one row per source location.');
end
nKeep = min(nMode, size(Phi, 2));
Phi = Phi(:, 1:nKeep);
if isempty(mu)
    mu = nan(nKeep, 1);
else
    mu = double(mu(:));
    mu = mu(1:min(numel(mu), nKeep));
    if numel(mu) < nKeep
        mu(end+1:nKeep,1) = nan;
    end
end
end

function [Phi, mu] = solve_generalized_lbo(Lcot, M, nMode, ridge)
N = size(Lcot, 1);
nAsk = min(N, nMode + 1); % include constant mode, removed below
try
    eigopt = struct('issym', true, 'isreal', true, 'disp', 0);
    [E, D] = eigs(sparse(Lcot), sparse(M), nAsk, 'smallestabs', eigopt);
catch
    warning('eigs failed; using full generalized eigendecomposition.');
    [E, D] = eig(full(Lcot), full(M));
end

[d, order] = sort(real(diag(D)), 'ascend');
E = real(E(:, order));
constantTolerance = max(ridge, 1e-8 * max(max(d), 1));
keep = find(d > constantTolerance);
if isempty(keep)
    error('No non-constant LBO modes were found.');
end
keep = keep(1:min(nMode, numel(keep)));
Phi = E(:, keep);
mu = max(d(keep), 0);

for k = 1:size(Phi, 2)
    nk = sqrt(max(real(Phi(:,k)' * M * Phi(:,k)), ridge));
    Phi(:,k) = Phi(:,k) / nk;
end
end

%% ========================================================================
function [blocks, info] = build_sensor_grouped_global_blocks( ...
        PhiWhite, mu, A, minSize, maxSize, similarityThreshold, ridge)
% Adjacent agglomerative grouping using sensor covariance-shape similarity.
nMode = size(PhiWhite, 2);
if nMode < 1
    blocks = {};
    info = struct('NumBlocks', 0);
    return;
end

modeH = A * PhiWhite;
groups = arrayfun(@(k) k, (1:nMode)', 'UniformOutput', false);
sim = adjacent_group_similarities(groups, modeH, maxSize, ridge);

% Merge the most similar adjacent groups while the resulting block is bounded.
while numel(groups) > 1
    [bestSimilarity, bestPair] = max(sim);
    if ~isfinite(bestSimilarity) || bestSimilarity < similarityThreshold
        break;
    end
    groups{bestPair} = [groups{bestPair}, groups{bestPair+1}];
    groups(bestPair+1) = [];
    sim(bestPair) = [];
    updatePairs = unique([bestPair-1, bestPair]);
    updatePairs = updatePairs(updatePairs >= 1 & updatePairs < numel(groups));
    for k = updatePairs
        sim(k) = adjacent_group_similarity(groups, modeH, k, maxSize, ridge);
    end
end

% Avoid unstable singleton/tiny blocks by merging with the more similar neighbor.
while numel(groups) > 1
    small = find(cellfun(@numel, groups) < minSize, 1, 'first');
    if isempty(small), break; end

    candidates = [];
    if small > 1 && numel(groups{small-1}) + numel(groups{small}) <= maxSize
        candidates(end+1,:) = [small-1, covariance_shape_similarity( ...
            modeH(:, groups{small-1}), modeH(:, groups{small}), ridge)]; %#ok<AGROW>
    end
    if small < numel(groups) && numel(groups{small}) + numel(groups{small+1}) <= maxSize
        candidates(end+1,:) = [small, covariance_shape_similarity( ...
            modeH(:, groups{small}), modeH(:, groups{small+1}), ridge)]; %#ok<AGROW>
    end
    if isempty(candidates), break; end

    [~, best] = max(candidates(:,2));
    pair = candidates(best,1);
    groups{pair} = [groups{pair}, groups{pair+1}];
    groups(pair+1) = [];
end

blocks = cell(numel(groups), 1);
sensorCovariance = cell(numel(groups), 1);
for k = 1:numel(groups)
    Q = orthonormalize_columns(PhiWhite(:, groups{k}), ridge);
    blocks{k} = Q / sqrt(size(Q, 2));
    Hk = A * blocks{k};
    sensorCovariance{k} = normalized_covariance_shape(Hk, ridge);
end

adjacentSimilarity = nan(max(numel(groups)-1, 0), 1);
for k = 1:numel(adjacentSimilarity)
    adjacentSimilarity(k) = real(sum( ...
        sensorCovariance{k} .* sensorCovariance{k+1}, 'all'));
end

info.NumModes = nMode;
info.NumBlocks = numel(blocks);
info.ModeIndices = groups;
info.ModeCount = cellfun(@numel, groups);
info.EigenvalueRanges = cell(numel(groups),1);
for k = 1:numel(groups)
    idx = groups{k};
    info.EigenvalueRanges{k} = [mu(idx(1)), mu(idx(end))];
end
info.SensorCovarianceShape = sensorCovariance;
info.AdjacentSensorSimilarity = adjacentSimilarity;
info.MinGroupSize = minSize;
info.MaxGroupSize = maxSize;
info.SensorSimilarityThreshold = similarityThreshold;
end

function similarity = adjacent_group_similarities(groups, modeH, maxSize, ridge)
similarity = -inf(max(numel(groups) - 1, 0), 1);
for k = 1:numel(similarity)
    similarity(k) = adjacent_group_similarity(groups, modeH, k, maxSize, ridge);
end
end

function similarity = adjacent_group_similarity(groups, modeH, k, maxSize, ridge)
if numel(groups{k}) + numel(groups{k+1}) > maxSize
    similarity = -inf;
else
    similarity = covariance_shape_similarity( ...
        modeH(:, groups{k}), modeH(:, groups{k+1}), ridge);
end
end

function s = covariance_shape_similarity(H1, H2, ridge)
K1 = normalized_covariance_shape(H1, ridge);
K2 = normalized_covariance_shape(H2, ridge);
s = max(min(real(sum(K1 .* K2, 'all')), 1), 0);
end

function K = normalized_covariance_shape(H, ridge)
K = H * H';
K = real((K + K') / 2);
nrm = norm(K, 'fro');
if nrm <= ridge
    K = zeros(size(K));
else
    K = K / nrm;
end
end

%% ========================================================================
function [blocks, info] = build_coarse_local_blocks( ...
        adjacency, sqrtMass, hopRadius, centerSpacing, maxBlocks, ridge)
N = numel(sqrtMass);
if isempty(adjacency) || nnz(adjacency) == 0
    blocks = {};
    info = struct('NumBlocks', 0, 'Centers', [], ...
        'HopRadius', hopRadius, 'CenterSpacing', centerSpacing, ...
        'Supports', {{}});
    return;
end

A = clean_adjacency(adjacency, N);
centers = greedy_graph_centers(A, centerSpacing, maxBlocks);
blocks = cell(numel(centers), 1);
supports = cell(numel(centers), 1);

for k = 1:numel(centers)
    distance = graph_distance_within(A, centers(k), hopRadius);
    valid = isfinite(distance);

    u = zeros(N, 1);
    rho = distance(valid) / max(hopRadius + 1, 1);
    u(valid) = (1-rho).^2;

    D = sqrtMass .* u;
    nrm = norm(D);
    if nrm <= ridge
        error('Coarse local block at center %d has zero norm.', centers(k));
    end
    blocks{k} = D / nrm;
    supports{k} = find(valid);
end

info.NumBlocks = numel(blocks);
info.Centers = centers;
info.HopRadius = hopRadius;
info.CenterSpacing = centerSpacing;
info.Supports = supports;
end

function [keptBlocks, keep, similarity] = compress_local_blocks( ...
        blocks, A, threshold, ridge)
% Greedy removal of local atoms with nearly identical sensor topographies.
n = numel(blocks);
if n == 0
    keptBlocks = {};
    keep = zeros(0,1);
    similarity = zeros(0,0);
    return;
end

H = cellfun(@(D) A * D, blocks, 'UniformOutput', false);
G = zeros(size(A,1), n);
for k = 1:n
    hk = H{k};
    if size(hk,2) > 1
        [U,~,~] = svd(hk, 'econ');
        hk = U(:,1);
    end
    nk = norm(hk);
    if nk > ridge
        G(:,k) = hk / nk;
    end
end
similarity = abs(G' * G);

selected = false(n,1);
suppressed = false(n,1);
energy = sum(abs(G).^2, 1);
[~, order] = sort(energy, 'descend');
for ii = 1:n
    k = order(ii);
    if suppressed(k), continue; end
    selected(k) = true;
    duplicate = similarity(k,:) >= threshold;
    duplicate(k) = false;
    suppressed = suppressed | duplicate';
end
keep = find(selected);
keptBlocks = blocks(keep);
end

%% ========================================================================
function Q = orthonormalize_columns(D, ridge)
[Q, R] = qr(double(D), 0);
d = abs(diag(R));
if isempty(d)
    Q = zeros(size(D,1),0);
    return;
end
keep = d > ridge * max(max(d), 1);
Q = Q(:, keep);
if isempty(Q)
    error('A spatial block is numerically rank deficient.');
end
end

%% ========================================================================
function centers = greedy_graph_centers(A, spacing, maxBlocks)
N = size(A, 1);
covered = false(N, 1);
centers = zeros(0, 1);
while any(~covered) && numel(centers) < maxBlocks
    center = find(~covered, 1, 'first');
    centers(end+1, 1) = center; %#ok<AGROW>
    covered(khop_support(A, center, spacing)) = true;
end
end

function support = khop_support(A, center, nHop)
N = size(A, 1);
visited = false(N, 1);
frontier = false(N, 1);
frontier(center) = true;
visited(center) = true;
for k = 1:nHop
    next = (A * double(frontier)) > 0;
    next = next & ~visited;
    if ~any(next), break; end
    visited = visited | next;
    frontier = next;
end
support = find(visited);
end

function distance = graph_distance_within(A, center, maxHop)
N = size(A, 1);
distance = inf(N, 1);
distance(center) = 0;
frontier = false(N, 1);
frontier(center) = true;
for k = 1:maxHop
    next = (A * double(frontier)) > 0;
    next = next & isinf(distance);
    if ~any(next), break; end
    distance(next) = k;
    frontier = next;
end
end

%% ========================================================================
function theta = initialize_power(Y, Hblocks, beta, floorValue)
signalEnergy = max(mean(abs(Y(:)).^2) - beta, floorValue);
gain = cellfun(@(H) real(sum(abs(H).^2, 'all')) ...
    / max(size(H, 2), 1), Hblocks);
gain = max(gain(:), floorValue);
theta = signalEnergy ./ gain;
theta = theta / max(numel(theta), 1);
theta = max(theta, floorValue);
end

function Cy = make_sensor_covariance(atoms, theta, beta, M)
Cy = reshape(atoms * theta, M, M) + beta * eye(M);
Cy = real((Cy + Cy') / 2);
end

function nll = marginal_nll(R, CyInvY, Y, nSample)
logdet = 2 * sum(log(max(diag(R), realmin)));
quad = real(sum(conj(Y) .* CyInvY, 'all'));
nll = 0.5 * (nSample * logdet + quad);
end

function nll = marginal_nll_sensor(R, CyInverse, dataCovariance, nSample)
logdet = 2 * sum(log(max(diag(R), realmin)));
quad = real(sum(CyInverse.' .* dataCovariance, 'all'));
nll = 0.5 * nSample * (logdet + quad);
end

%% ========================================================================
function [W, Cused] = inverse_sqrt_spd(C, ridge)
C = real((C + C') / 2);
[V, d] = eig(C, 'vector');
d = real(d);
scale = max(max(d), 1);
d = max(d, ridge * scale);
W = diag(1 ./ sqrt(d)) * V';
Cused = V * diag(d) * V';
Cused = real((Cused + Cused') / 2);
end

function [R, C] = chol_spd(C, ridge)
C = real((C + C') / 2);
M = size(C, 1);
loading = ridge * max(trace(C) / max(M, 1), 1);
for attempt = 1:8
    [R, flag] = chol(C + loading * eye(M), 'lower');
    if flag == 0
        C = C + loading * eye(M);
        return;
    end
    loading = 10 * loading;
end
error('Unable to obtain a positive-definite sensor covariance.');
end

function X = solve_chol(R, B)
X = R' \ (R \ B);
end

%% ========================================================================
function value = pick_field(S, names)
value = [];
for k = 1:numel(names)
    if isfield(S, names{k}) && ~isempty(S.(names{k}))
        value = S.(names{k});
        return;
    end
end
end

function idx = pick_source_indices(S, N)
idx = pick_field(S, {'SourceVertexIndices','VertexIndices','VertInd', ...
    'UsedVertices','source_rr_indices','inside'});
if isempty(idx), return; end
if islogical(idx), idx = find(idx); end
idx = double(idx(:));
if min(idx) == 0, idx = idx + 1; end
if numel(idx) ~= N || numel(unique(idx)) ~= N || any(idx < 1)
    error('The active source-index field must contain N unique positive indices.');
end
end

function [L, M, idx] = select_precomputed_operators(Lraw, Mraw, idx, N)
Lraw = sparse(double(Lraw));
if size(Lraw,1) ~= size(Lraw,2)
    error('Precomputed stiffness matrix must be square.');
end
nFull = size(Lraw,1);
if isempty(idx)
    if nFull ~= N
        error('Precomputed operators require SourceVertexIndices for sub-selection.');
    end
    idx = (1:N)';
end
L = Lraw(idx,idx);
if isvector(Mraw)
    mass = double(Mraw(:));
    if numel(mass) ~= nFull
        error('Mass size does not match the stiffness matrix.');
    end
    M = spdiags(mass(idx), 0, N, N);
elseif ismatrix(Mraw) && isequal(size(Mraw), [nFull nFull])
    M = sparse(double(Mraw(idx, idx)));
    M = (M + M') / 2;
else
    error('Mass must be a vertex vector or a square matrix.');
end
if any(~isfinite(nonzeros(M))) || any(full(sum(M, 2)) <= 0)
    error('Mass matrix must have finite entries and positive row sums.');
end
[~, massFlag] = chol(M);
if massFlag ~= 0
    error('Mass matrix must be symmetric positive definite.');
end
end

function [V, F, idx] = select_active_surface(Vfull, Ffull, idx, N)
Vfull = double(Vfull);
Ffull = double(Ffull);
if size(Vfull,2) ~= 3 || size(Ffull,2) ~= 3
    error('Surface vertices and faces must be n x 3 arrays.');
end
if min(Ffull(:)) == 0, Ffull = Ffull + 1; end
if any(Ffull(:) < 1) || any(Ffull(:) > size(Vfull,1))
    error('Surface faces contain invalid vertex indices.');
end

nFull = size(Vfull,1);
if isempty(idx)
    if nFull ~= N
        error('Surface vertex count differs from source count; supply source indices.');
    end
    idx = (1:N)';
    V = Vfull;
    F = Ffull;
    return;
end

map = zeros(nFull,1);
map(idx) = 1:N;
keepFace = all(map(Ffull) > 0, 2);
F = map(Ffull(keepFace,:));
V = Vfull(idx,:);
if isempty(F)
    error('No surface triangles remain after selecting active source vertices.');
end
end

function [L, M, negFrac] = cotangent_surface_operators(V, F, clampCot, ridge)
N = size(V,1);
i1 = F(:,1); i2 = F(:,2); i3 = F(:,3);
v1 = V(i1,:); v2 = V(i2,:); v3 = V(i3,:);
doubleArea = sqrt(sum(cross(v2-v1, v3-v1, 2).^2, 2));
valid = isfinite(doubleArea) & doubleArea > eps(max(doubleArea));
i1=i1(valid); i2=i2(valid); i3=i3(valid);
v1=v1(valid,:); v2=v2(valid,:); v3=v3(valid,:);
doubleArea=doubleArea(valid);
if isempty(i1), error('Surface contains no valid triangles.'); end

c1 = local_cotangent(v2-v1, v3-v1);
c2 = local_cotangent(v3-v2, v1-v2);
c3 = local_cotangent(v1-v3, v2-v3);
W = 0.5 * [c1;c1;c2;c2;c3;c3];
W(~isfinite(W)) = 0;
negFrac = mean(W < 0);
if clampCot, W = max(W, 0); end
I = [i2;i3;i3;i1;i1;i2];
J = [i3;i2;i1;i3;i2;i1];
AdjW = sparse(I,J,W,N,N);
AdjW = (AdjW + AdjW') / 2;
L = spdiags(sum(AdjW,2),0,N,N) - AdjW;
L = (L + L') / 2;

area = 0.5 * doubleArea;
m = accumarray([i1;i2;i3], [area;area;area]/3, [N,1], @sum, 0);
pos = m(m > 0 & isfinite(m));
if isempty(pos), error('Unable to compute positive vertex mass.'); end
m(~isfinite(m) | m <= 0) = ridge * median(pos);
M = spdiags(m, 0, N, N);
end

function c = local_cotangent(a, b)
den = sqrt(sum(cross(a,b,2).^2, 2));
c = sum(a.*b, 2) ./ max(den, realmin);
end

function A = mesh_adjacency(F, N)
I = [F(:,1);F(:,2);F(:,2);F(:,3);F(:,3);F(:,1)];
J = [F(:,2);F(:,1);F(:,3);F(:,2);F(:,1);F(:,3)];
A = sparse(I,J,1,N,N);
A = clean_adjacency(A, N);
end

function A = clean_adjacency(A, N)
A = sparse(double(A ~= 0));
if ~isequal(size(A), [N N])
    error('Cortical adjacency must be N x N.');
end
A = spones(A + A');
A = A - spdiags(diag(A), 0, N, N);
end
