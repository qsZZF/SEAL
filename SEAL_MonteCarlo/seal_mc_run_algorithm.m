function [sourceEstimate, info] = seal_mc_run_algorithm(algorithmName, sensor, leadfield, noiseCovariance, cortex, cfg)
%SEAL_MC_RUN_ALGORITHM Run one solver with optional native name-value overrides.
%   cfg.algorithmOptions.ByAlgorithm.VSSI_GGD.MaxOuterIterations = 24;
%   info reports the resolved file, native iterations and convergence (NaN if unknown).

[name, solver] = resolveName(algorithmName);
file = which(solver);
if isfield(cfg,'paths')
    root = getOption(cfg.paths,'algorithmRoot','');
    if ~isempty(root), root = char(fullfile(root,filesep)); end
    if isempty(file) || (~isempty(root) && ~startsWith(file,root,'IgnoreCase',true))
        restore = seal_mc_setup(cfg,'solver'); %#ok<NASGU>
        file = which(solver);
    end
    if ~isempty(root) && ~strcmp(name,'SSM') && ~startsWith(file,root,'IgnoreCase',true)
        error('seal_mc:SolverPath','%s must resolve inside %s. Found "%s".',solver,root,file);
    end
end
if isempty(file), error('seal_mc:MissingSolver','Solver not found: %s.',solver); end

opts = getOption(cfg,'algorithmOptions',struct());
opt = @(field,default) getOption(opts,field,default);
overrides = solverOptions(opt('ByAlgorithm',struct()),name);
p.NumOrientations = opt('NumOrientations',1);
lambda = opt('RegularizationParameter',.1);
nIter = opt('MaxIterations',100);
tol = opt('Tolerance',1e-4);
extra = {};
if ~isfield(cortex,'Vertices') && isfield(cortex,'VertLoc'), cortex.Vertices = cortex.VertLoc; end
if isfield(cortex,'Vertices') && ~isfield(cortex,'VertLoc'), cortex.VertLoc = cortex.Vertices; end

% A shared whitening step transforms both matrices once. Native solvers then
% receive identity noise (or skip their optional whitening).
fixed = isfield(cfg,'profile') && ismember(cfg.profile,{'bem8','sphere16'});
prewhite = opt('UseNoiseWhitening',false) || fixed;
if prewhite
    if any(ismember(lower(fieldnames(overrides)),{'noisecov','noisecovariance'}))
        error('seal_mc:DoubleWhitening','Disable UseNoiseWhitening to supply a solver-specific covariance.');
    end
    if fixed
        % The reference benchmarks use the rank M-1 subspace and nAm coefficients.
        Q = null(ones(1,size(sensor,1)));
        [sensor,leadfield] = whiten(Q'*sensor,(Q'*leadfield)*1e-9,Q'*noiseCovariance*Q,0);
    else
        [sensor,leadfield] = whiten(sensor,leadfield,noiseCovariance,opt('NoiseWhiteningReg',1e-6));
    end
    noiseCovariance = eye(size(sensor,1));
elseif isempty(noiseCovariance) || ~any(noiseCovariance(:))
    noiseCovariance = eye(size(sensor,1));
end

switch name
    case {'MNE','dSPM','sLORETA','eLORETA','LORETA','LAURA','LOGURA'}
        if ismember(name,{'LORETA','LAURA','LOGURA'}), extra = {cortex}; end
        p.RegularizationParameter = lambda;
        p.NoiseCovariance = noiseCovariance;
    case {'LCMV','MCMV'}
        p.RegularizationParameter = opt('LCMVRegularizationParameter',.01);
        p.NoiseCovariance = noiseCovariance;
        if strcmp(name,'LCMV')
            p.Type = 'ua';
        else
            centered = double(sensor)-mean(double(sensor),2);
            p.DataCovariance = (centered*centered')/max(1,size(sensor,2)-1);
        end
    case 'Champagne'
        p.NoiseCovariance = noiseCovariance;
    case 'TS_Champagne'
        extra = {cortex.VertConn};
        p.PeakThreshold = opt('TSChampagnePeakThreshold',.01);
        p.ExpansionHops_k = opt('TSChampagneExpansionHops',5);
        p.BasisOrders_p = opt('TSChampagneBasisOrders',6);
        p.ChampagneOpts = {'NoiseCovariance',noiseCovariance,'MaxIterations',nIter,'Tolerance',tol};
    case 'Lq_ADMM'
        p.DataFidelity = opt('LqDataFidelity','L2');
        p.q_norm = opt('LqNorm',.5);
        p.RegularizationParameter = lambda;
        p.ADMM_Rho = opt('ADMMRho',[]);
        p.MaxIterations = nIter;
        p.Tolerance = tol;
    case {'MxNE','irMxNE'}
        p.Alpha = opt('MxNEAlpha',50);
        p.NoiseCovariance = noiseCovariance;
        p.SolverMaxIter = nIter;
        p.SolverTolerance = tol;
        p.Debias = opt('Debias',true);
        if strcmp(name,'irMxNE')
            p.NumIRMXNEIter = opt('IRMxNEIterations',5);
            p.IRMXNETolerance = tol;
        end
    case {'TFMxNE','TFMxNE_MNE'}
        p.TimeStep = opt('TFMxNETimeStep',4);
        p.WindowSize = opt('TFMxNEWindowSize',80);
        p.MaxIterations = nIter;
        p.Tolerance = tol;
        if strcmp(name,'TFMxNE_MNE')
            p.Alpha = 20; p.L1Ratio = .25;
            p.MaxIterations = 3000; p.Tolerance = 1e-8;
        elseif ~any(ismember(lower(fieldnames(overrides)),{'alpha','l1ratio'}))
            p.SpatialReg = opt('TFMxNESpatialReg',90);
            p.TemporalReg = opt('TFMxNETemporalReg',30);
        end
    case {'GroupLasso','GroupLasso_v2','SISSY_L21'}
        p.DynamicLambda = opt('DynamicLambda',true);
        p.JointEstNum = opt('JointEstNum',10);
        if strcmp(name,'SISSY_L21')
            extra = {cortex};
            p.lambda = opt('GroupLassoLambda',.1);
            p.max_iter = nIter; p.tol = tol; p.Verbose = false;
        else
            p.RegularizationParameter = opt('GroupLassoLambda',.1);
            p.Debias = opt('Debias',true);
            p.MaxIterations = nIter; p.Tolerance = tol;
        end
    case {'STARTS','STBFSI','BlockChampagne','uSTAR','BESTIES'}
        extra = {cortex};
        p.MaxIterations = nIter; p.Tolerance = tol;
        if ismember(name,{'STARTS','STBFSI','uSTAR'}), p.NumTBFs = opt('NumTBFs',4); end
        if ismember(name,{'STARTS','BlockChampagne','BESTIES'}), p.NoiseCovariance = noiseCovariance; end
        switch name
            case {'STARTS','BlockChampagne'}
                p.NeighborOrder = opt('NeighborOrder',2);
            case 'STBFSI'
                p.SpatialExtent = opt('SpatialExtent',4);
                p.UpdateNoise = opt('UpdateNoise',true);
            case 'uSTAR'
                p.RunAlgorithm = opt('uSTARRunAlgorithm','sSTARTS');
                p.PriorType = opt('uSTARPriorType','lap');
            case 'BESTIES'
                [~,~,v] = svd(double(sensor),'econ');
                extra = {v(:,1:min(opt('BESTIESNumTBFs',2),size(v,2)))',cortex.VertConn};
        end
    case {'FOCUSS','VSSI_ARD','VSSI_GGD'}
        if ~strcmp(name,'FOCUSS'), extra = {cortex}; end
        if ~prewhite
            if strcmp(name,'VSSI_GGD'), p.NoiseCovariance = noiseCovariance;
            else, p.NoiseCov = noiseCovariance;
            end
        end
        p.Verbose = false;
    case 'STOUT'
        if isfield(cortex,'Vertices')
            factor = 1;
            if max(abs(cortex.Vertices(:)))<10, factor = 1000; end
            factor = getOption(cortex,'CoordinateScaleToMm',factor);
            cortex.Vertices = double(cortex.Vertices)*factor;
        end
        extra = {cortex};
    case 'SSM'
        extra = {cortex.VertConn};
end

% Match inputParser's case-insensitive keys without passing duplicate pairs.
fields = fieldnames(p);
for key = fieldnames(overrides)'
    idx = find(strcmpi(fields,key{1}),1);
    if isempty(idx), dest = key{1}; else, dest = fields{idx}; end
    p.(dest) = overrides.(key{1});
end
if isfield(cortex,'Vertices') && size(cortex.Vertices,1)*p.NumOrientations ~= size(leadfield,2)
    error('seal_mc:SourceSize','Leadfield columns must match vertices times NumOrientations.');
end
args = namedargs2cell(p);
if nargout(solver)==1
    sourceEstimate = feval(solver,sensor,leadfield,extra{:},args{:});
    params = struct();
else
    [sourceEstimate,params] = feval(solver,sensor,leadfield,extra{:},args{:});
end
sourceEstimate = full(sourceEstimate);
if fixed && ~ismember(name,{'dSPM','sLORETA'}), sourceEstimate = 1e-9*sourceEstimate; end
if nargout>1, info = diagnostics(file,params); end
end

function [name,solver] = resolveName(raw)
persistent names keys
if isempty(names)
    names = {'MNE','dSPM','sLORETA','eLORETA','LORETA','LAURA','LOGURA','LCMV','MCMV', ...
        'Champagne','TS_Champagne','Lq_ADMM','MxNE','irMxNE','TFMxNE','TFMxNE_MNE', ...
        'GroupLasso','GroupLasso_v2','STARTS','STBFSI','BlockChampagne','SISSY_L21', ...
        'uSTAR','BESTIES','SSM','FOCUSS','STOUT','VSSI_ARD','VSSI_GGD'};
    keys = normalize(names);
end
idx = find(strcmp(normalize(char(raw)),keys),1);
if isempty(idx), error('seal_mc:UnknownAlgorithm','Unknown algorithm: %s.',raw); end
name = names{idx};
solver = ['seal_' name];
if startsWith(name,'GroupLasso'), solver = ['seal_debiased_' name]; end
if strcmp(name,'TFMxNE_MNE'), solver = 'seal_TFMxNE'; end
end

function key = normalize(name)
key = regexprep(lower(name),'[^a-z0-9]','');
key = regexprep(key,'^seal','');
key = regexprep(key,'^minimumnormestimate$','mne');
key = regexprep(key,'^dynamicstatisticalparametricmapping$','dspm');
key = regexprep(key,'^timeserieschampagne$','tschampagne');
key = regexprep(key,'^lq$','lqadmm');
key = regexprep(key,'^(debiasedgrouplasso|gl)$','grouplasso');
key = regexprep(key,'^(debiasedgrouplassov2|grouplasso2|gl2)$','grouplassov2');
key = regexprep(key,'^blocksbl$','blockchampagne');
key = regexprep(key,'^sissy$','sissyl21');
end

function options = solverOptions(byAlgorithm,name)
keys = fieldnames(byAlgorithm);
if isempty(keys), options = struct(); return; end
idx = find(strcmp(normalize(keys),normalize(name)));
if isempty(idx), options = struct(); return; end
assert(isscalar(idx),'seal_mc:DuplicateOptions','Duplicate overrides for %s.',name);
options = byAlgorithm.(keys{idx});
assert(isstruct(options) && isscalar(options),'seal_mc:InvalidOptions','Options for %s must be a scalar struct.',name);
end

function [y,L] = whiten(y,L,C,reg)
m = size(y,1);
validateattributes(C,{'numeric'},{'size',[m m],'real','finite'});
validateattributes(reg,{'numeric'},{'scalar','real','finite','nonnegative'});
C = full(double(C));
[U,d] = eig((C+C')/2,'vector');
if all(d==0), return; end
assert(min(d)>=-m*eps(max(abs(d))),'seal_mc:NoiseCovariance','Noise covariance must be positive semidefinite.');
floorValue = max(mean(d)*reg,eps(max(d)));
W = U'./sqrt(max(d,floorValue));
y = W*double(y);
L = W*double(L);
end

function info = diagnostics(file,p)
info = struct('file',file,'iterations',NaN,'converged',NaN,'exitReason',"");
if ~isstruct(p) || ~isscalar(p), return; end
for key = {'outer_iterations','TotalIterations','NumIterationsPerformed','NumIterations', ...
        'Iterations','iterations_run','NumIRMXNEIterActual'}
    if isfield(p,key{1}), info.iterations = scalarValue(p.(key{1})); break; end
end
if isnan(info.iterations)
    for key = {'CostFunction','CostHistory','SigmaHistory'}
        history = getOption(p,key{1},[]);
        if isnumeric(history) && isvector(history) && ~isempty(history)
            info.iterations = numel(history); break
        end
    end
end
reason = getOption(p,'ExitReason',getOption(p,'StopReason',""));
if (ischar(reason) && isrow(reason)) || (isstring(reason) && isscalar(reason))
    info.exitReason = string(reason);
end
if isfield(p,'Converged')
    info.converged = scalarValue(p.Converged);
elseif isfield(p,'ConvergedAt') || strcmp(info.exitReason,'max_iterations')
    info.converged = double(isfield(p,'ConvergedAt'));
end
end

function v = scalarValue(x)
v = NaN;
if (isnumeric(x) || islogical(x)) && isscalar(x) && isreal(x) && isfinite(x)
    v = double(x);
end
end

function value = getOption(s,key,fallback)
if isfield(s,key), value = s.(key); else, value = fallback; end
end
