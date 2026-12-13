function [Source_STOUT, Param_STOUT] = seal_STOUT(Data,L,sourceSpaceInfo,varargin)
%SEAL_STOUT Spatio-temporal unifying tomography using spatial and TF bases.
%   [S,P] = seal_STOUT(Data,L,sourceSpaceInfo) uses Gaussian fields on the
%   geodesic vertex graph (sourceSpaceInfo.Vertices and VertConn).
%   'SpatialBasis' supplies a vertices-by-atoms matrix, including rectangular
%   dictionaries. 'SpatialWidth' is the default Gaussian width (15 mm when
%   Vertices are in mm). Graph Gaussian columns are normalized and truncated
%   below 1e-3, as in the authors' example.
%
%   'NumOrientations' is 1 (default) or 3 interleaved common-frame components.
%   'DepthWeights' supplies optional positive weights per physical vertex.
%   'TimeStep', 'WindowSize', 'SpatialReg' and 'TemporalReg' default to
%   4, 80, 90 and 30, using the legacy STOUT threshold scale. TimeStep is an
%   even divisor of WindowSize. 'Tolerance' is the relative dual gap (1e-3).
%   'MaxIterations' bounds the TF solver sweeps and active-set passes (50).
%   'OptimizeResidual' (false by default) uses the mean held-out MNE
%   residual to guide the penalty search. The default searches until the
%   first nonempty estimate. 'MaxRegularizationSteps' bounds the search (50).
%   'Verbose' enables progress output. Data and L must share a sensor space.
%
%   P.DictionaryCoefficients are the time-domain atoms before spatial
%   back-projection. S = diag(repelem(DepthWeights,nd))*kron(B,I)*coefficients.
%
%   STOUT model: Castano-Candamil et al., NeuroImage (2015),
%   doi:10.1016/j.neuroimage.2015.05.052. Uses SEAL's weighted-frame
%   block coordinate solver for the STOUT mixed-norm objective.

    p = inputParser;
    p.CaseSensitive = false;
    finiteMatrix = @(x) isnumeric(x) && isreal(x) && ismatrix(x) && ~isempty(x) && all(isfinite(x(:)));
    finiteScalar = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
    nonnegative = @(x) finiteScalar(x) && x>=0;
    positive = @(x) finiteScalar(x) && x>0;
    positiveInteger = @(x) positive(x) && x==fix(x);
    boolean = @(x) islogical(x) && isscalar(x);
    addRequired(p,'Data',finiteMatrix);
    addRequired(p,'L',finiteMatrix);
    addRequired(p,'sourceSpaceInfo',@(x) isstruct(x) && isscalar(x));
    addParameter(p,'SpatialBasis',[],@(x) isempty(x) || finiteMatrix(x));
    addParameter(p,'SpatialWidth',15,positive);
    addParameter(p,'DepthWeights',[],@(x) isempty(x) || (finiteMatrix(x) && isvector(x) && all(x(:)>0)));
    addParameter(p,'TimeStep',4,positiveInteger);
    addParameter(p,'WindowSize',80,positiveInteger);
    addParameter(p,'SpatialReg',90,nonnegative);
    addParameter(p,'TemporalReg',30,nonnegative);
    addParameter(p,'MaxIterations',50,positiveInteger);
    addParameter(p,'MaxRegularizationSteps',50,positiveInteger);
    addParameter(p,'Tolerance',1e-3,nonnegative);
    addParameter(p,'Lipschitz',[],@(x) isempty(x) || positive(x));
    addParameter(p,'NumOrientations',1,@(x) positiveInteger(x) && ismember(x,[1 3]));
    addParameter(p,'OptimizeResidual',false,boolean);
    addParameter(p,'Verbose',false,boolean);
    parse(p,Data,L,sourceSpaceInfo,varargin{:});
    opts = p.Results;

    Data = double(Data);
    L = double(L);
    nd = double(opts.NumOrientations);
    nLocations = size(L,2)/nd;
    assert(size(Data,1)==size(L,1) && nLocations==fix(nLocations), ...
        'seal_STOUT:Dimensions','Data channels and lead-field orientations must agree.');
    windowSize = double(opts.WindowSize);
    step = double(opts.TimeStep);
    assert(mod(windowSize,4)==0 && mod(step,2)==0 && mod(windowSize,step)==0 && step<=windowSize/2, ...
        'seal_STOUT:InvalidWindow','Use a window divisible by four and an even step dividing at most half the window.');

    B = opts.SpatialBasis;
    if isempty(B)
        B = gaussianBasis(sourceSpaceInfo,nLocations,opts.SpatialWidth);
    else
        assert(size(B,1)==nLocations,'seal_STOUT:InvalidSpatialBasis', ...
            'SpatialBasis needs one row per physical source location.');
        B = double(B);
    end
    depth = double(opts.DepthWeights(:));
    if isempty(depth)
        depth = ones(nLocations,1);
    else
        assert(numel(depth)==nLocations,'seal_STOUT:InvalidDepthWeights', ...
            'DepthWeights needs one weight per physical source location.');
    end
    weights = repelem(depth,nd);
    spatialMap = spdiags(weights,0,size(L,2),size(L,2))*kron(B,speye(nd));
    gain = L*spatialMap;

    target = NaN;
    if opts.OptimizeResidual && any(Data(:)) && any(gain(:))
        target = heldOutMneResidual(Data,L.*weights');
    end

    spatial = double(opts.SpatialReg);
    temporal = double(opts.TemporalReg);
    ratio = temporal/max(spatial+temporal,realmin);
    history = zeros(opts.MaxRegularizationSteps,6);
    searchStatus = 'SearchBudget';
    for iteration = 1:opts.MaxRegularizationSteps
        [latent,solver] = seal_tfmxne_bcd(Data,gain,spatial,temporal,ratio,false,opts,true);
        Source_STOUT = spatialMap*latent;
        residual = norm(Data-L*Source_STOUT,'fro');
        history(iteration,:) = [spatial,temporal,residual,solver.NumIterations, ...
            solver.RelativeDualGap,solver.Converged];
        if strcmp(solver.StopReason,'ZeroDataOrGain')
            searchStatus = 'ZeroDataOrGain';
            break
        elseif opts.OptimizeResidual && residual<=target
            searchStatus = 'ResidualTargetReached';
            break
        elseif ~opts.OptimizeResidual && any(solver.ActiveSet)
            searchStatus = 'ActiveSolution';
            break
        end
        spatial = .6*spatial;
        temporal = .6*temporal;
    end
    if opts.Verbose
        fprintf('STOUT %s after %d regularization steps; residual %.6g, gap %.6g\n', ...
            searchStatus,iteration,residual,solver.RelativeDualGap);
    end
    Param_STOUT = solver;
    Param_STOUT.OptionsPassed = opts;
    Param_STOUT.SpatialBasis = B;
    Param_STOUT.DictionaryCoefficients = latent;
    Param_STOUT.SpatialMap = spatialMap;
    Param_STOUT.ResidualNorm = residual;
    Param_STOUT.ResidualTarget = target;
    Param_STOUT.RegularizationSteps = iteration;
    Param_STOUT.RegularizationHistory = array2table(history(1:iteration,:), ...
        'VariableNames',{'SpatialReg','TemporalReg','ResidualNorm','Iterations','RelativeDualGap','Converged'});
    Param_STOUT.TotalIterations = sum(history(1:iteration,4));
    Param_STOUT.SearchStatus = searchStatus;
    Param_STOUT.ExitReason = solver.StopReason;
end

function B = gaussianBasis(info,n,width)
    assert(isfield(info,'Vertices') && isfield(info,'VertConn'), ...
        'seal_STOUT:MissingGeometry','Supply Vertices and VertConn or an explicit SpatialBasis.');
    vertices = double(info.Vertices);
    validateattributes(vertices,{'double'},{'real','finite','2d','nrows',n,'nonempty'});
    assert(isequal(size(info.VertConn),[n n]),'seal_STOUT:InvalidGraph', ...
        'VertConn must be square and match the vertex count.');
    adjacency = sparse(info.VertConn~=0);
    [i,j] = find(triu(adjacency|adjacency',1));
    lengths = vecnorm(vertices(i,:)-vertices(j,:),2,2);
    mesh = graph(i,j,lengths,n);

    % Only keep one batch of dense shortest-path distances in memory.
    batchSize = max(1,min(n,floor(2e6/n)));
    blocks = cell(1,ceil(n/batchSize));
    for k = 1:numel(blocks)
        atoms = (k-1)*batchSize+1:min(k*batchSize,n);
        distance = distances(mesh,atoms)';
        basis = exp(-(distance/width).^2);
        basis = basis./vecnorm(basis,2,1);
        basis(basis<1e-3)=0;
        blocks{k}=sparse(basis);
    end
    B = horzcat(blocks{:});
end

function target = heldOutMneResidual(data,L)
    channels = size(L,1);
    assert(channels>=2,'seal_STOUT:TooFewChannels', ...
        'Residual calibration needs at least two channels.');
    % The held-out minimum-norm prediction depends only on the sensor Gram.
    gram = L*L';
    counts = 10;
    trainCount = round(channels/2);
    residuals = zeros(counts,1);
    for trial = 1:counts
        order = randperm(channels);
        train = order(1:trainCount);
        test = order(trainCount+1:end);
        training = gram(train,train);
        [basis,power] = eig((training+training')/2,'vector');
        largest = max(power);
        if largest<=0
            residuals(trial) = norm(data(test,:),'fro');
            continue
        end
        projected = basis'*data(train,:);
        normalized = max(power/largest,0);
        energy = sum(projected.^2,2);
        logPenalty = fminbnd(@(x) gcv(normalized,energy,exp(x)),log(1e-8),log(1e3));
        penalty = largest*exp(logPenalty);
        prediction = gram(test,train)*(basis*(projected./(max(power,0)+penalty)));
        residuals(trial) = norm(data(test,:)-prediction,'fro');
    end
    target = mean(residuals)/.75;
end

function value = gcv(power,energy,penalty)
    inverse = 1./(power+penalty);
    value = sum(energy.*inverse.^2)/sum(inverse)^2;
end
