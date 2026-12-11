function [S_final, Param_VSSI] = seal_VSSI_ARD(Data, L, sourceSpaceInfo, varargin)
%SEAL_VSSI_ARD Empirical Bayesian variation-sparse source imaging.
%   [S, Param] = seal_VSSI_ARD(Data, L, sourceSpaceInfo) reconstructs
%   sources by penalizing the row norms of cortical edge differences.
%   Data and L must be in the same sensor space. Data is assumed whitened
%   unless 'NoiseCov' is provided. sourceSpaceInfo.VertConn is the vertex graph.
%
%   'TBF' supplies orthonormal temporal basis rows. Otherwise the leading
%   SVD components are selected by the Kaiser rule or by 'NumTBF'.
%   'alpha' appends alpha*I to the variation operator. Default: 0.
%   'NumOrientations', 'rho', 'AdaptiveRho' default to 1, 1, and true.
%   'delta' and 'tol' control evidence and ADMM tolerances (1e-3 and 1e-6).
%   'max_outer' and 'max_iter' default to 15 and 500. 'gamma_min' is 1e-6.
%   'ExactThreshold' selects the dense or sparse exact matrix path (2000).
%   'LanczosRank' and 'LanczosSeed' remain accepted as legacy options.
%   'Verbose' prints the optimization history. Default: true.

    p = inputParser;
    p.CaseSensitive = false;
    finiteMatrix = @(x) isnumeric(x) && isreal(x) && ismatrix(x) && all(isfinite(x(:)));
    realScalar = @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x);
    positive = @(x) realScalar(x) && x > 0;
    integer = @(x) positive(x) && x == fix(x);
    addRequired(p,'Data',@(x) finiteMatrix(x) && ~isempty(x));
    addRequired(p,'L',@(x) finiteMatrix(x) && ~isempty(x));
    addRequired(p,'sourceSpaceInfo',@isstruct);
    addParameter(p,'NoiseCov',[],@(x) isempty(x) || finiteMatrix(x));
    addParameter(p,'TBF',[],@(x) isempty(x) || finiteMatrix(x));
    addParameter(p,'NumTBF',[],@(x) isempty(x) || integer(x));
    addParameter(p,'alpha',0,@(x) realScalar(x) && x >= 0);
    addParameter(p,'NumOrientations',1,integer);
    addParameter(p,'rho',1,positive);
    addParameter(p,'AdaptiveRho',true,@(x) islogical(x) && isscalar(x));
    addParameter(p,'delta',1e-3,positive);
    addParameter(p,'tol',1e-6,positive);
    addParameter(p,'max_outer',15,integer);
    addParameter(p,'max_iter',500,integer);
    addParameter(p,'ExactThreshold',2000,integer);
    addParameter(p,'LanczosRank',200,@(x) integer(x) && x >= 10);
    addParameter(p,'LanczosSeed',0,@(x) isempty(x) || realScalar(x));
    addParameter(p,'gamma_min',1e-6,positive);
    addParameter(p,'Verbose',true,@(x) islogical(x) && isscalar(x));
    parse(p,Data,L,sourceSpaceInfo,varargin{:});
    opts = p.Results;

    nSources = size(L,2);
    nChannels = size(Data,1);
    nLocations = nSources/opts.NumOrientations;
    assert(size(L,1)==nChannels,'seal_VSSI_ARD:InvalidLeadfield', ...
        'Data and lead field must have the same number of sensor rows.');
    assert(isequal(size(sourceSpaceInfo.VertConn),[nLocations nLocations]), ...
        'seal_VSSI_ARD:InvalidGraph','Vertex graph and lead field dimensions do not agree.');
    L = double(L);
    Data = double(Data);
    if ~isempty(opts.NoiseCov)
        assert(isequal(size(opts.NoiseCov),[nChannels nChannels]), ...
            'seal_VSSI_ARD:InvalidNoiseCov','NoiseCov must be square in sensor space.');
        [basis,variance] = eig(double(opts.NoiseCov+opts.NoiseCov')/2,'vector');
        floorValue = 1e-12*max(variance);
        assert(floorValue>0,'seal_VSSI_ARD:InvalidNoiseCov', ...
            'NoiseCov must have positive variance in at least one direction.');
        whitener = basis'./sqrt(max(variance,floorValue));
        Data = whitener*Data;
        L = whitener*L;
    end

    Phi = opts.TBF;
    if isempty(Phi)
        [~,D,temporalVectors] = svd(Data,'econ');
        energy = diag(D).^2;
        count = opts.NumTBF;
        if isempty(count), count = nnz(energy > mean(energy)); end
        Phi = temporalVectors(:,1:max(1,min(count,numel(energy))))';
    else
        assert(size(Phi,2)==size(Data,2),'seal_VSSI_ARD:InvalidTBF', ...
            'TBF must have one column for each data sample.');
        Phi = double(Phi);
    end
    K = size(Phi,1);
    B = Data*Phi';

    conn = sparse(sourceSpaceInfo.VertConn~=0);
    [i,j] = find(triu(conn|conn',1));
    edge = (1:numel(i))';
    V = sparse([edge;edge],[i;j],[ones(size(i));-ones(size(j))],numel(edge),nLocations);
    if opts.NumOrientations>1, V = kron(V,speye(opts.NumOrientations)); end
    if opts.alpha>0, V = [V;opts.alpha*speye(nSources)]; end
    nEdges = size(V,1);

    dense = nSources<=opts.ExactThreshold;
    backend = 'sparse_exact';
    if dense, backend = 'dense_exact'; end
    model = buildModel(V,L,B,opts.alpha,dense);
    if opts.Verbose
        fprintf('Initializing VSSI-ARD (%s, Ns=%d, K=%d)...\n',backend,nSources,K);
    end

    R = factorVariation(model.V,ones(nEdges,1),dense);
    T = R\model.L';
    cache = struct('R',R,'gain',R'\T,'gram',T'*T,'sensorFactor',[], 'rho',0);
    X = zeros(numel(model.free),K);
    U = zeros(nEdges,K);
    dual = U;
    xi = ones(nEdges,1);
    rho = opts.rho;
    acceptedCost = Inf;
    converged = false;
    exitReason = 'max_outer';
    scalarHistory = {'psi_hist','trial_psi','admm_iters','rho_hist','primal_residual', ...
        'dual_residual','primal_tolerance','dual_tolerance'};
    for i = 1:numel(scalarHistory)
        history.(scalarHistory{i}) = nan(opts.max_outer,1);
    end
    history.inner_converged = false(opts.max_outer,1);
    history.evidence_accepted = false(opts.max_outer,1);

    for outer = 1:opts.max_outer
        weight = sqrt(K*xi);
        [X,U,dual,rho,cache,inner] = solveAdmm(X,U,dual,rho,cache,model,V,weight,opts);
        feasibleVariation = model.V*X;
        rowNorm = full(vecnorm(feasibleVariation,2,2));
        trialGamma = max(rowNorm./weight,opts.gamma_min);
        [variance,logdetA] = evidenceMoments(model,trialGamma,dense);
        trialXi = max((1-variance./trialGamma)./trialGamma,eps);
        trialCost = norm(model.B-model.L*X,'fro')^2 + sum(rowNorm.^2./trialGamma) + ...
            K*(logdetA+sum(log(trialGamma)));
        assert(isfinite(trialCost),'seal_VSSI_ARD:InvalidEvidence','VSSI evidence became nonfinite.');

        % A truncated subproblem may fail to improve the evidence. In that
        % case continue the same ADMM problem from its current split state.
        accepted = outer==1 || trialCost<=acceptedCost+64*eps(max(1,abs(acceptedCost)));
        change = Inf;
        if accepted
            if outer>1
                change = abs(trialCost-acceptedCost)/max(abs(acceptedCost),eps);
            end
            acceptedCost = trialCost;
            acceptedX = X;
            gamma = trialGamma;
            xi = trialXi;
        end
        history.psi_hist(outer) = acceptedCost;
        history.trial_psi(outer) = trialCost;
        history.admm_iters(outer) = inner.iterations;
        history.rho_hist(outer) = inner.rho;
        history.primal_residual(outer) = inner.primal;
        history.dual_residual(outer) = inner.dual;
        history.primal_tolerance(outer) = inner.primalTolerance;
        history.dual_tolerance(outer) = inner.dualTolerance;
        history.inner_converged(outer) = inner.converged;
        history.evidence_accepted(outer) = accepted;
        if opts.Verbose
            fprintf('  Outer %2d | ADMM Iters: %3d | rho: %.2e | psi: %.4e | rel_psi: %.2e | inner=%d | accepted=%d\n', ...
                outer,inner.iterations,inner.rho,acceptedCost,change,inner.converged,accepted);
        end
        if inner.converged && accepted && change<opts.delta
            converged = true;
            exitReason = 'converged';
            break
        end
        if inner.converged && ~accepted
            exitReason = 'evidence_increase';
            break
        end
    end
    if strcmp(exitReason,'max_outer') && ~inner.converged, exitReason = 'inner_limit'; end

    S_tilde = recoverSources(model,acceptedX,nSources);
    S_final = S_tilde*Phi;
    fields = fieldnames(history);
    for i = 1:numel(fields), history.(fields{i}) = history.(fields{i})(1:outer); end

    Param_VSSI.OptionsPassed = opts;
    Param_VSSI.UsedLanczos = false;
    Param_VSSI.MatrixBackend = backend;
    Param_VSSI.NumTBF = K;
    Param_VSSI.TBF = Phi;
    Param_VSSI.history = history;
    Param_VSSI.FinalGamma = gamma;
    Param_VSSI.FinalXi = xi;
    Param_VSSI.S_tilde = S_tilde;
    Param_VSSI.outer_iterations = outer;
    Param_VSSI.total_admm_iterations = sum(history.admm_iters);
    Param_VSSI.Converged = converged;
    Param_VSSI.ExitReason = exitReason;
end

function model = buildModel(V,L,B,alpha,dense)
    n = size(L,2);
    free = 1:n;
    model.constantLogdet = 0;
    model.components = sparse(n,0);
    if alpha==0
        % Pin one coefficient per graph component and solve its constant
        % mode through the data. This removes the graph nullspace exactly.
        adjacency = spones(V'*V);
        labels = conncomp(graph(adjacency,'omitselfloops'))';
        counts = accumarray(labels,1);
        anchors = accumarray(labels,(1:n)',[],@min);
        free = setdiff(free,anchors);
        model.components = sparse((1:n)',labels,1./sqrt(counts(labels)));
        model.constantGain = L*model.components;
        [dataBasis,D,sourceBasis] = svd(model.constantGain,'econ');
        values = diag(D);
        visible = values>max(size(model.constantGain))*eps(max(values));
        model.visibleData = dataBasis(:,visible);
        model.visibleSource = sourceBasis(:,visible);
        model.visibleValues = values(visible);
        % Jacobian of the pinned coordinates on the observable subspace.
        model.constantLogdet = sum(log(counts))+2*sum(log(model.visibleValues));
        retainedSensors = null(model.visibleData')';
        model.originalLeadfield = L;
        model.originalData = B;
        L = retainedSensors*L;
        B = retainedSensors*B;
    end
    if ~dense && ~isempty(free)
        free = free(symamd(V(:,free)'*V(:,free)));
    end
    model.free = free;
    model.V = V(:,free);
    model.L = L(:,free);
    model.B = B;

    if ~dense && ~isempty(model.V)
        [columns,rows,values] = find(model.V');
        counts = accumarray(rows,1,[size(V,1),1]);
        endpoints = cumsum([1;counts]);
        model.twoEndpoints = find(counts==2);
        starts = endpoints(model.twoEndpoints);
        model.edgePairs = sub2ind([numel(free),numel(free)],columns(starts),columns(starts+1));
        model.crossTerms = 2*values(starts).*values(starts+1);
        model.VSquared = model.V.^2;
    end
end

function [X,U,dual,rho,cache,info] = solveAdmm(X,U,dual,rho,cache,model,V,weight,opts)
    % Z is an unscaled multiplier. Graph factors are independent of rho.
    absTol = 1e-2*opts.tol;
    primalBase = sqrt(numel(U))*absTol;
    dualBase = sqrt(size(V,2)*size(U,2))*absTol;
    converged = false;
    for k = 1:opts.max_iter
        stepRho = rho;
        if stepRho~=cache.rho
            cache.sensorFactor = chol(stepRho*eye(size(cache.gram))+cache.gram,'lower');
            cache.rho = stepRho;
        end
        previousU = U;
        H = model.V'*(U-dual/stepRho);
        base = cache.R'\(cache.R\H);
        innovation = model.B-model.L*base;
        correction = cache.sensorFactor'\(cache.sensorFactor\innovation);
        X = base+cache.gain*correction;

        variation = model.V*X;
        center = variation+dual/stepRho;
        radius = vecnorm(center,2,2);
        % Eliminate gamma >= gamma_min before taking this proximal step.
        % The bounded surrogate is quadratic below gamma_min*weight.
        cutoff = weight*(opts.gamma_min+1/stepRho);
        small = radius<=cutoff;
        proxRadius = radius-weight/stepRho;
        proxRadius(small) = radius(small)*(stepRho/(stepRho+1/opts.gamma_min));
        scale = zeros(size(radius));
        nonzero = radius>0;
        scale(nonzero) = proxRadius(nonzero)./radius(nonzero);
        U = center.*scale;
        primalError = variation-U;
        dual = dual+stepRho*primalError;

        primal = norm(primalError,'fro');
        dualResidual = stepRho*norm(V'*(U-previousU),'fro');
        primalScale = max(norm(variation,'fro'),norm(U,'fro'));
        dualScale = norm(V'*dual,'fro');
        pTol = primalBase+opts.tol*primalScale;
        dTol = dualBase+opts.tol*dualScale;
        converged = primal<=pTol && dualResidual<=dTol;
        if converged, break; end

        if opts.AdaptiveRho && mod(k,10)==0
            rp = primal/(primalScale+eps);
            rd = dualResidual/(dualScale+eps);
            if rp>10*rd
                rho = 2*rho;
            elseif rd>10*rp
                rho = rho/2;
            end
        end
    end
    info = struct('iterations',k,'rho',stepRho,'converged',converged, ...
        'primal',primal,'dual',dualResidual,'primalTolerance',pTol,'dualTolerance',dTol);
end

function [d,logdet] = evidenceMoments(model,gamma,dense)
    V = model.V;
    L = model.L;
    weight = 1./gamma;
    if dense
        A = full(V'*(weight.*V))+L'*L;
        R = lowerGramFactor(A,@() [sqrt(weight).*V;L]);
        d = triangularEdgeNorms(R,V);
        logdet = model.constantLogdet+2*sum(log(diag(R)));
        return
    end

    R = factorVariation(V,weight,false);
    T = R\L';
    C = chol(eye(size(T,2))+T'*T,'lower');
    logdet = model.constantLogdet+2*(sum(log(full(diag(R))))+sum(log(diag(C))));
    base = selectedEdgeNorms(R,model);
    projected = (V*(R'\T))/C';
    d = base-sum(projected.^2,2);

    % Recover differences lost by subtraction in exceptionally strong data directions.
    small = d<sqrt(eps)*base;
    indices = find(small);
    for offset = 1:128:numel(indices)
        edges = indices(offset:min(offset+127,end));
        Y = R\V(edges,:)';
        scaled = C'\(C\(T'*Y));
        d(edges) = sum((Y-T*scaled).^2,1)'+sum(scaled.^2,1)';
    end
end

function d = selectedEdgeNorms(R,model)
    n = size(R,1);
    V = model.V;
    if n==0
        d = zeros(size(V,1),1);
        return
    end
    % Takahashi recursion in the filled Cholesky pattern.
    [row,col,Rval] = find(R);
    starts = cumsum([1;accumarray(col,1,[n,1])]);
    indices = (1:numel(Rval))';
    lower = row~=col;
    lookup = sparse([row;col(lower)],[col;row(lower)],[indices;indices(lower)],n,n);
    RinvValues = zeros(size(Rval));
    for i = n:-1:1
        below = starts(i)+1:starts(i+1)-1;
        RinvValues(starts(i)) = 1/Rval(starts(i))^2;
        if isempty(below), continue; end
        J = row(below);
        sub = full(lookup(J,J));
        if any(sub(:)==0)
            d = triangularEdgeNorms(R,V);
            return
        end
        t = Rval(below)/Rval(starts(i));
        RinvValues(below) = -reshape(RinvValues(sub),size(sub))*t;
        RinvValues(starts(i)) = RinvValues(starts(i))-t'*RinvValues(below);
    end
    diagonalTerms = model.VSquared*RinvValues(starts(1:end-1));
    d = diagonalTerms;
    pairs = full(lookup(model.edgePairs));
    if any(pairs==0)
        d = triangularEdgeNorms(R,V);
        return
    end
    d(model.twoEndpoints) = d(model.twoEndpoints)+model.crossTerms.*RinvValues(pairs);
    % Use squared triangular solves when effective resistance loses digits.
    bad = d<=sqrt(eps)*diagonalTerms & diagonalTerms>0;
    if any(bad), d(bad) = triangularEdgeNorms(R,V(bad,:)); end
end

function d = triangularEdgeNorms(R,V)
    d = zeros(size(V,1),1);
    for i = 1:128:numel(d)
        rows = i:min(i+127,numel(d));
        Y = R\V(rows,:)';
        d(rows) = full(sum(Y.^2,1))';
    end
end

function R = factorVariation(V,weight,dense)
    Q = V'*(weight.*V);
    if dense, Q = full(Q); end
    R = lowerGramFactor(Q,@() sqrt(weight).*V);
end

function R = lowerGramFactor(gram,rows)
    [R,flag] = chol((gram+gram')/2,'lower');
    if flag~=0
        % QR retains the intended Gram matrix when normal equations lose precision.
        R = qr(rows(),0)';
        R = R.*sign(full(diag(R)))';
        assert(all(diag(R)>0),'seal_VSSI_ARD:InvalidPrecision', ...
            'The graph precision is singular in the retained coordinates.');
    end
end

function S = recoverSources(model,X,n)
    S = zeros(n,size(X,2));
    S(model.free,:) = X;
    if isempty(model.components), return; end
    % Center the invisible constant modes and fit the observable ones.
    center = model.components'*S;
    visibleFit = zeros(size(center));
    if ~isempty(model.visibleValues)
        remaining = model.originalData-model.originalLeadfield*S+model.constantGain*center;
        visibleFit = model.visibleSource*((model.visibleData'*remaining)./model.visibleValues);
    end
    S = S+model.components*(visibleFit-center);
end
