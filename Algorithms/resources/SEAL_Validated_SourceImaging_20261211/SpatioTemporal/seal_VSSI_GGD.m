function [Source_GGD,Param_GGD] = seal_VSSI_GGD(Data,L,sourceSpaceInfo,varargin)
%SEAL_VSSI_GGD Variation-sparse source imaging with a generalized Gaussian prior.
%   [S,P] = seal_VSSI_GGD(Data,L,sourceSpaceInfo) uses a fixed shape P=.7.
%   Data and L are in the same sensor space, and NoiseCovariance optionally
%   whitens both. VertConn contains the connections between source locations.
%
%   Transform defaults to Sparse+Variation with SparseWeight=.67. Variation,
%   Sparse, Laplacian, Laplacian+Variation and Sparse+Laplacian are supported.
%   NumOrientations is 1 or 3. TBF supplies orthonormal rows, or NumTBF
%   determines the SVD rank (default 6, subject to the available dimensions).
%   Lambda is fixed during fitting. Its default is the reference data-scale
%   estimate. Rho defaults to the ratio of squared lead-field and variation
%   operator norms. AdaptiveRho uses residual balancing and a curvature
%   safeguard for P<1. If progress stalls, feasible MM steps share the
%   MaxADMMIterations budget. A real ADMM step must certify the result.
%   AdaptiveRho=false keeps the specified penalty fixed and disables rescue.
%   MaxOuterIterations / MaxADMMIterations default to 10 / 400. Tolerance
%   and ADMMTolerance default to 1e-3 and 1e-6. ExactThreshold (2000) chooses
%   dense or sparse exact covariance evaluation.
%
%   The returned evidence uses the feasible variation V*S, the current
%   precision and the full log determinant. Constants independent of the
%   fitted parameters are omitted. SourceScale is the RMS whitened column
%   norm. Stopping uses normalized coordinates, with outputs in input units.
%   Converged also requires a feasible source residual <= FinalSourceTolerance
%   and FinalGammaRelativeStep <= Tolerance. LastAcceptedIteration (0 for
%   the initial state) identifies the output and FinalRho. LastTrialRho and
%   the residual histories refer to attempted steps, including rejections.
%   history.inner_iters counts ADMM and MM updates per outer solve.
%   See Liu et al., doi:10.1109/TNSRE.2024.3383452.

    parser = inputParser;
    parser.CaseSensitive = false;
    matrix = @(x) isnumeric(x) && isreal(x) && ismatrix(x) && ...
        ~isempty(x) && all(isfinite(x(:)));
    scalar = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
    positive = @(x) scalar(x) && x>0;
    integer = @(x) positive(x) && x==fix(x);
    boolean = @(x) islogical(x) && isscalar(x);
    optionalMatrix = @(x) isempty(x) || matrix(x);
    optionalPositive = @(x) isempty(x) || positive(x);

    addRequired(parser,'Data',matrix);
    addRequired(parser,'L',matrix);
    addRequired(parser,'sourceSpaceInfo',@(x) isstruct(x) && isscalar(x));
    addParameter(parser,'NoiseCovariance',[],optionalMatrix);
    addParameter(parser,'TBF',[],optionalMatrix);
    addParameter(parser,'NumTBF',6,integer);
    addParameter(parser,'NumOrientations',1,@(x) integer(x) && ismember(x,[1,3]));
    addParameter(parser,'Transform','Sparse+Variation', ...
        @(x) (ischar(x) && isrow(x)) || (isstring(x) && isscalar(x)));
    addParameter(parser,'SparseWeight',.67,@(x) scalar(x) && x>=0);
    addParameter(parser,'P',.7,@(x) positive(x) && x<=1);
    addParameter(parser,'Lambda',[],optionalPositive);
    addParameter(parser,'Rho',[],optionalPositive);
    addParameter(parser,'AdaptiveRho',true,boolean);
    addParameter(parser,'MaxOuterIterations',10,integer);
    addParameter(parser,'MaxADMMIterations',400,integer);
    addParameter(parser,'Tolerance',1e-3,positive);
    addParameter(parser,'ADMMTolerance',1e-6,positive);
    addParameter(parser,'ExactThreshold',2000,integer);
    addParameter(parser,'Verbose',true,boolean);
    parse(parser,Data,L,sourceSpaceInfo,varargin{:});
    opts = parser.Results;

    Data = double(Data);
    L = double(L);
    n = size(L,2);
    nd = double(opts.NumOrientations);
    assert(size(Data,1)==size(L,1) && mod(n,nd)==0, ...
        'seal_VSSI_GGD:Dimensions','Data, lead field and orientation dimensions must agree.');
    if ~isempty(opts.NoiseCovariance)
        noise = double(opts.NoiseCovariance);
        assert(isequal(size(noise),[size(L,1),size(L,1)]), ...
            'seal_VSSI_GGD:NoiseCovariance','Noise covariance must match the sensor count.');
        [R,flag] = chol((noise+noise')/2,'lower');
        assert(flag==0,'seal_VSSI_GGD:NoiseCovariance', ...
            'Noise covariance must be positive definite in the retained sensor space.');
        Data = R\Data;
        L = R\L;
    end

    Phi = double(opts.TBF);
    if isempty(Phi)
        [~,~,temporal] = svd(Data,'econ');
        Phi = temporal(:,1:min(opts.NumTBF,size(temporal,2)))';
    else
        assert(size(Phi,2)==size(Data,2) && ...
            norm(Phi*Phi'-eye(size(Phi,1)),'fro')<=1e-8*sqrt(size(Phi,1)), ...
            'seal_VSSI_GGD:TBF','TBF must have orthonormal rows and one column per sample.');
    end
    B = Data*Phi';
    K = size(B,2);

    [V,labels] = variationOperator(sourceSpaceInfo,n,nd,opts);
    nVariations = size(V,1);
    p = double(opts.P);
    % L/g and g*S have the same units for any choice of source units.
    % Work here for the whole solve, including the absolute ADMM tolerances.
    g = norm(L,'fro')/sqrt(n);
    if g==0, g=1; end
    L = L/g;
    lambda = double(opts.Lambda)*g;
    if isempty(lambda)
        projection = max([0;full(vecnorm(V*(L'*B),2,2))]);
        lambda = 1;
        if projection>0, lambda = 100/projection; end
    end
    initialRho = double(opts.Rho)/g^2;
    if isempty(initialRho), initialRho = balanceScale(L,V); end
    weight = p*lambda^(-p);

    system = seal_ggd_system(L,B,V,labels,opts.ExactThreshold);
    % Restore the physical log determinant and prior constant only for reporting.
    costOffset = 2*(K*system.PrecisionRank-nVariations)*log(g);
    S = zeros(n,K);
    U = zeros(nVariations,K);
    Z = U;
    gamma = repmat(lambda^(-2),nVariations,1);
    [xi,determinant] = system.evidence(gamma);
    assert(all(isfinite(xi)) && all(xi>0),'seal_VSSI_GGD:InvalidPosterior', ...
        'The edge posterior variances must be finite and positive.');
    acceptedS = S;
    acceptedRho = initialRho;
    lastAccepted = 0;
    acceptedCost = modelEvidence(B,L,S,U,gamma,determinant,p,lambda);
    rho = initialRho;
    fields = {'psi_hist','trial_psi','admm_iters','rho_hist','primal_residual', ...
        'primal_tolerance','dual_residual','dual_tolerance','source_stationarity', ...
        'source_tolerance','variation_stationarity','variation_tolerance', ...
        'relative_change','gamma_relative_step','feasible_source_stationarity','feasible_source_tolerance', ...
        'mm_iters','inner_iters','rho_floor','rho_updates'};
    for f = 1:numel(fields), history.(fields{f}) = nan(opts.MaxOuterIterations,1); end
    history.inner_converged = false(opts.MaxOuterIterations,1);
    history.evidence_accepted = false(opts.MaxOuterIterations,1);
    converged = false;
    exitReason = 'max_outer';

    for outer = 1:opts.MaxOuterIterations
        % The same posterior moments define both the surrogate and its gamma update.
        c = K*xi;
        [S,U,Z,rho,inner] = solveAdmm(acceptedS,U,Z,rho,system,V,L,B,c,p,weight,opts);
        variation = V*S;
        trialGamma = inner.gamma;
        [trialXi,trialDeterminant] = system.evidence(trialGamma);
        trialCost = modelEvidence(B,L,S,variation,trialGamma,trialDeterminant,p,lambda);
        assert(isfinite(trialCost) && all(isfinite(trialXi)) && all(trialXi>0), ...
            'seal_VSSI_GGD:InvalidEvidence','Evidence and posterior variances must remain finite.');

        % A truncated ADMM solve can fail to improve the majorized objective.
        % Retain the last accepted state and continue the same inner problem.
        accepted = trialCost<=acceptedCost+64*eps(max(1,abs(acceptedCost)));
        change = abs(trialCost-acceptedCost)/max(1,abs(acceptedCost));
        gammaStep = precisionStep(variation,trialGamma,trialXi,p,weight);
        if accepted
            acceptedS = S;
            acceptedRho = inner.rho;
            lastAccepted = outer;
            acceptedCost = trialCost;
            gamma = trialGamma;
            xi = trialXi;
        end
        history.psi_hist(outer) = acceptedCost+costOffset;
        history.trial_psi(outer) = trialCost+costOffset;
        history.relative_change(outer) = change;
        history.gamma_relative_step(outer) = gammaStep;
        history.admm_iters(outer) = inner.iterations;
        history.mm_iters(outer) = inner.mmIterations;
        history.inner_iters(outer) = inner.iterations+inner.mmIterations;
        history.rho_floor(outer) = inner.rhoFloor*g^2;
        history.rho_updates(outer) = inner.rhoUpdates;
        history.rho_hist(outer) = inner.rho*g^2;
        history.primal_residual(outer) = inner.primal/g;
        history.primal_tolerance(outer) = inner.primalTolerance/g;
        history.dual_residual(outer) = inner.dual*g;
        history.dual_tolerance(outer) = inner.dualTolerance*g;
        history.source_stationarity(outer) = inner.source*g;
        history.source_tolerance(outer) = inner.sourceTolerance*g;
        history.variation_stationarity(outer) = inner.variation*g;
        history.variation_tolerance(outer) = inner.variationTolerance*g;
        history.feasible_source_stationarity(outer) = inner.feasibleSource*g;
        history.feasible_source_tolerance(outer) = inner.feasibleTolerance*g;
        history.inner_converged(outer) = inner.converged;
        history.evidence_accepted(outer) = accepted;
        if opts.Verbose
            fprintf('VSSI-GGD outer=%d ADMM=%d MM=%d rho=%.4g evidence=%.8g inner=%d accepted=%d\n', ...
                outer,inner.iterations,inner.mmIterations,history.rho_hist(outer), ...
                history.psi_hist(outer),inner.converged,accepted);
        end
        if inner.converged && accepted && change<opts.Tolerance && gammaStep<=opts.Tolerance
            converged=true;
            exitReason='converged';
            break
        end
        if inner.converged && ~accepted
            exitReason='evidence_increase';
            break
        end
    end
    if strcmp(exitReason,'max_outer') && ~inner.converged, exitReason='inner_limit'; end

    fields = fieldnames(history);
    for f = 1:numel(fields), history.(fields{f}) = history.(fields{f})(1:outer); end
    if lastAccepted>0
        finalError = history.feasible_source_stationarity(lastAccepted);
        finalTol = history.feasible_source_tolerance(lastAccepted);
        finalStep = history.gamma_relative_step(lastAccepted);
    else
        finalError = g*norm(L'*B,'fro');
        finalTol = opts.ADMMTolerance*(.01*g*sqrt(numel(acceptedS))+finalError);
        finalStep = precisionStep(V*acceptedS,gamma,xi,p,weight);
    end
    acceptedS = acceptedS/g;
    Source_GGD = acceptedS*Phi;
    Param_GGD = struct('OptionsPassed',opts,'P',p,'Lambda',lambda/g, ...
        'InitialRho',initialRho*g^2,'FinalRho',acceptedRho*g^2,'NumTBF',K,'TBF',Phi, ...
        'LastAcceptedIteration',lastAccepted,'LastTrialRho',history.rho_hist(end), ...
        'SourceScale',g,'FinalSourceStationarity',finalError,'FinalSourceTolerance',finalTol, ...
        'FinalGammaRelativeStep',finalStep, ...
        'S_tilde',acceptedS,'FinalGamma',gamma*g^2,'FinalXi',xi/g^2, ...
        'history',history,'outer_iterations',outer,'total_admm_iterations',sum(history.admm_iters), ...
        'total_mm_iterations',sum(history.mm_iters),'total_inner_iterations',sum(history.inner_iters), ...
        'MatrixBackend',system.MatrixBackend,'Converged',converged,'ExitReason',exitReason);
end

function change = precisionStep(variation,gamma,xi,p,weight)
    % Holding S fixed, a joint stationary point reproduces its precision
    % with the posterior moments of this same gamma.
    next = weight*hypot(sqrt(size(variation,2)*xi),full(vecnorm(variation,2,2))).^(p-2);
    change = norm(next-gamma)/max(norm(gamma),realmin);
end

function [V,labels] = variationOperator(info,n,nd,opts)
    mode = validatestring(opts.Transform,{'Variation','Sparse','Sparse+Variation', ...
        'Laplacian','Sparse+Laplacian','Laplacian+Variation'});
    labels = [];
    if strcmp(mode,'Sparse')
        V = speye(n);
        return
    end
    locations = n/nd;
    assert(isfield(info,'VertConn') && isequal(size(info.VertConn),[locations locations]), ...
        'seal_VSSI_GGD:Graph','VertConn must match the number of source locations.');
    adjacency = sparse(info.VertConn~=0);
    adjacency = adjacency|adjacency';
    [i,j] = find(triu(adjacency,1));
    edges = (1:numel(i))';
    D = sparse([edges;edges],[i;j],[ones(size(i));-ones(size(j))],numel(i),locations);
    if contains(mode,'Laplacian')
        adjacency = triu(adjacency,1);
        adjacency = double(adjacency+adjacency');
        degree = max(1,full(sum(adjacency,2)));
        H = speye(locations)-.95*spdiags(1./degree,0,locations,locations)*adjacency;
    end
    beta = opts.SparseWeight;
    switch mode
        case 'Variation'
            V = D;
        case 'Sparse+Variation'
            V = D;
            if beta>0, V = [beta*speye(locations);D]; end
        case 'Laplacian'
            V = H;
        case 'Sparse+Laplacian'
            V = H;
            if beta>0, V = [beta*speye(locations);H]; end
        case 'Laplacian+Variation'
            V = D;
            if beta>0, V = [beta*H;D]; end
    end
    pureVariation = strcmp(mode,'Variation') || (beta==0 && contains(mode,'Variation'));
    if pureVariation
        component = conncomp(graph(i,j,ones(size(i)),locations))';
        labels = reshape(nd*(component'-1)+(1:nd)',[],1);
    end
    if nd>1, V = kron(V,speye(nd)); end
end

function rho = balanceScale(L,V)
    dataScale = norm(L*L',2);
    variationScale = 0;
    if ~isempty(V)
        if size(V,2)<=2000
            variationScale = norm(full(V'*V),2);
        else
            Q = V'*V;
            [~,variationScale,flag] = eigs(Q,1,'largestreal','Tolerance',1e-9, ...
                'SubspaceDimension',64,'MaxIterations',1000);
            if flag~=0 || ~isfinite(variationScale) || variationScale<=0
                variationScale = norm(Q,inf);
            end
        end
    end
    rho = 1;
    if dataScale>0 && variationScale>0, rho = dataScale/variationScale; end
end

function cost = modelEvidence(B,L,S,U,gamma,logdetA,p,lambda)
    % Recover the conjugate term from the same precision used in A.
    conjugate = (2-p)*exp((p/(p-2))*(log(gamma)+2*log(lambda)-log(p)));
    cost = norm(B-L*S,'fro')^2 + sum(gamma.*sum(U.^2,2)) + ...
        size(B,2)*logdetA + sum(conjugate) + 2*numel(gamma)*log(lambda);
end

function [S,U,Z,rho,info] = solveAdmm(S,U,Z,rho,system,V,L,B,c,p,weight,opts)
    tol = opts.ADMMTolerance;
    epsSource = .01*tol*sqrt(numel(S));
    epsVariation = .01*tol*sqrt(numel(U));
    softScale = sqrt(c);
    % The most negative radial curvature occurs at r^2=3*c/(1-p).
    % Above this bound the scalar proximal problem is strictly convex.
    rhoFloor = 0;
    if p<1 && ~isempty(c)
        rhoFloor = 2*weight*min(c)^(p/2-1)*((4-p)/(1-p))^((p-4)/2);
    end
    seed = S;
    cachedRho = 0;
    converged = false;
    k = 0;
    mmIterations = 0;
    rhoUpdates = 0;
    window = 10;
    while k+mmIterations<opts.MaxADMMIterations
        k = k+1;
        rhoUsed = rho;
        if rhoUsed~=cachedRho
            proxWeight = weight/rhoUsed;
            [leftTurn,rightTurn] = curvatureTurns(softScale,proxWeight,p);
            cachedRho = rhoUsed;
        end
        previousU = U;
        S = system.solve(U,Z,rhoUsed);
        VS = V*S;
        U = ggdProx(VS+Z/rhoUsed,softScale,proxWeight,p,leftTurn,rightTurn);
        mismatch = VS-U;
        Z = Z+rhoUsed*mismatch;

        primal = norm(mismatch,'fro');
        dual = rhoUsed*norm(V'*(U-previousU),'fro');
        primalScale = max(norm(VS,'fro'),norm(U,'fro'));
        dualScale = norm(V'*Z,'fro');
        pTol = epsVariation+tol*primalScale;
        dTol = epsSource+tol*dualScale;
        remaining = opts.MaxADMMIterations-k-mmIterations;
        if (primal<=pTol && dual<=dTol) || remaining==0
            sourceGradient = L'*(L*S-B);
            variationGradient = U.*(weight*hypot(softScale,vecnorm(U,2,2)).^(p-2));
            sourceError = norm(sourceGradient+V'*Z,'fro');
            variationError = norm(variationGradient-Z,'fro');
            sTol = epsSource+tol*max(norm(sourceGradient,'fro'),dualScale);
            uTol = epsVariation+tol*max(norm(variationGradient,'fro'),norm(Z,'fro'));
            % Split KKT residuals can be small while a stiff prior amplifies
            % the remaining mismatch at the returned feasible variation V*S.
            gamma = weight*hypot(softScale,full(vecnorm(VS,2,2))).^(p-2);
            priorGradient = V'*(gamma.*VS);
            feasibleError = norm(sourceGradient+priorGradient,'fro');
            feasibleTol = epsSource+tol*max(norm(sourceGradient,'fro'),norm(priorGradient,'fro'));
            converged = primal<=pTol && dual<=dTol && sourceError<=sTol && ...
                variationError<=uTol && feasibleError<=feasibleTol;
            if converged, break; end
        end
        if opts.AdaptiveRho && mod(k,window)==0 && remaining>0
            rp = primal/pTol;
            rd = dual/dTol;
            if rp>10*rd && isfinite(2*rho)
                rho = 2*rho;
            elseif rd>10*rp && rho/2>0
                rho = rho/2;
            end
            if rhoFloor>0 && remaining>=window
                % Do not keep reducing rho through a two-minimum region.
                % Reserve the rest of a slowly contracting solve for a
                % feasible descent step, leaving at least one ADMM check.
                atFloor = rho<2*rhoFloor;
                rho = max(rho,2*rhoFloor);
                if mmIterations==0 && (atFloor || k>=max(2*window,opts.MaxADMMIterations/4))
                    [S,mmIterations] = system.refine(S,seed,c,p,weight,remaining-1,.1*tol);
                    U = V*S;
                    precision = weight*hypot(softScale,full(vecnorm(U,2,2))).^(p-2);
                    Z = precision.*U;
                    rho = max(rho,max(precision));
                end
            end
            rhoUpdates = rhoUpdates+(rho~=rhoUsed);
        end
    end
    info = struct('iterations',k,'rho',rhoUsed,'converged',converged, ...
        'mmIterations',mmIterations,'rhoFloor',rhoFloor,'rhoUpdates',rhoUpdates, ...
        'primal',primal,'primalTolerance',pTol,'dual',dual,'dualTolerance',dTol, ...
        'source',sourceError,'sourceTolerance',sTol,'variation',variationError,'variationTolerance',uTol, ...
        'gamma',gamma,'feasibleSource',feasibleError,'feasibleTolerance',feasibleTol);
end

function [leftTurn,rightTurn] = curvatureTurns(s,a,p)
    leftTurn = inf(size(s));
    rightTurn = leftTurn;
    if p==1 || a==0, return; end

    negativePriorStarts = s/sqrt(1-p);
    minimumAt = sqrt(3)*negativePriorStarts;
    bends = curvature(minimumAt,s,a,p)<0;
    if ~any(bends), return; end
    s = s(bends);
    minimumAt = minimumAt(bends);
    % In the negative region the prior curvature magnitude is bounded
    % by a*(1-p)*r^(p-2), so the larger root is below this upper bound.
    upperBound = 2*(a*(1-p))^(1/(2-p));
    leftTurn(bends) = curvatureZero(negativePriorStarts(bends),minimumAt,s,a,p,-1);
    rightTurn(bends) = curvatureZero(minimumAt,repmat(upperBound,nnz(bends),1),s,a,p,1);
end

function value = ggdProx(center,s,a,p,leftTurn,rightTurn)
    % The optimal U row is parallel to its center. Its radial objective
    % can have two minima. Compare the minima of both increasing branches.
    norms = full(vecnorm(center,2,2));
    nonzero = norms>0;
    scale = zeros(size(norms));
    if ~any(nonzero), value = center.*scale; return; end
    b = norms(nonzero);
    s = s(nonzero);
    leftTurn = leftTurn(nonzero);
    rightTurn = rightTurn(nonzero);
    leftEnd = min(b,leftTurn);
    left = b<=leftTurn;
    checkLeft = ~left;
    left(checkLeft) = radialDerivative(leftEnd(checkLeft),b(checkLeft),s(checkLeft),a,p)>=0;
    radius = zeros(size(b));
    radius(left) = increasingRoot(zeros(nnz(left),1),leftEnd(left),b(left),s(left),a,p);
    best = inf(size(b));
    best(left) = radialCost(radius(left),b(left),s(left),a,p);

    right = b>rightTurn;
    right(right) = radialDerivative(rightTurn(right),b(right),s(right),a,p)<=0;
    indices = find(right);
    alternative = increasingRoot(rightTurn(right),b(right),b(right),s(right),a,p);
    better = radialCost(alternative,b(right),s(right),a,p)<best(right);
    radius(indices(better)) = alternative(better);
    scale(nonzero) = radius./b;
    value = center.*scale;
end

function x = curvatureZero(lo,hi,s,a,p,direction)
    for k=1:45
        x = lo+(hi-lo)/2;
        advance = direction*curvature(x,s,a,p)<=0;
        lo(advance) = x(advance);
        hi(~advance) = x(~advance);
    end
    x = lo+(hi-lo)/2;
end

function r = increasingRoot(lo,hi,b,s,a,p)
    r = min(hi,max(lo,b./(1+a*hypot(s,b).^(p-2))));
    threshold = 1e-12*b+4*eps(b);
    for iteration=1:60
        g = radialDerivative(r,b,s,a,p);
        unfinished = abs(g)>threshold & hi-lo>threshold;
        if ~any(unfinished), break; end
        lower = unfinished & g<0;
        upper = unfinished & g>0;
        lo(lower) = r(lower);
        hi(upper) = r(upper);
        proposal = r-g./curvature(r,s,a,p);
        outside = ~isfinite(proposal) | proposal<=lo | proposal>=hi;
        proposal(outside) = lo(outside)+(hi(outside)-lo(outside))/2;
        r(unfinished) = proposal(unfinished);
    end
end

function value = radialDerivative(r,b,s,a,p)
    value = r-b+a*r.*hypot(s,r).^(p-2);
end

function value = curvature(r,s,a,p)
    magnitude = hypot(s,r);
    value = 1+a*magnitude.^(p-2).*(1+(p-2)*(r./magnitude).^2);
end

function value = radialCost(r,b,s,a,p)
    value = .5*(r-b).^2+(a/p)*hypot(s,r).^p;
end
