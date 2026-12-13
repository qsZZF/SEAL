function [Source_Lq, Param_Lq] = seal_Lq_ADMM(Data, L, varargin)
%SEAL_LQ_ADMM Solve a sparsity-regularized inverse problem by grouped ADMM.
%   [Source, Param] = seal_Lq_ADMM(Data, L, 'ParameterName', ParameterValue, ...)
%   Data is channels by time, and L is channels by source components.
%   The penalty groups all orientations and time coefficients of a location.
%
%   'Phi' projects Data into a time basis with Data*pinv(Phi). Default: [].
%   'DataFidelity' is 'L2' (squared error) or 'L1' (smoothed absolute error
%   after dividing Data and L by 1.01*norm(L,2)). Default: 'L2'.
%   'q_norm' is the source penalty exponent in [0,1]. Default: 0.5.
%   'RegularizationParameter' is the source penalty weight. Default: 0.1.
%   'ADMM_Rho' is the initial penalty. Default: 1 (L2) or 100 (L1).
%   'NumOrientations' is the number of components per location. Default: 1.
%   'MaxIterations' is the ADMM iteration limit. Default: 500.
%   'Tolerance' controls the residuals per matrix entry. Default: 1e-5.
%   Param.ConvergedAt is present when the residual checks are satisfied.
%
%   For the single-time, fixed-orientation LAPPS model, use 'L1' with a
%   single data column, NumOrientations = 1 and an empty Phi.

    p = inputParser;
    p.CaseSensitive = false;
    matrix = @(x) isnumeric(x) && ismatrix(x) && isreal(x) && all(isfinite(x(:)));
    scalar = @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x);
    addRequired(p,'Data',@(x) matrix(x) && ~isempty(x));
    addRequired(p,'L',@(x) matrix(x) && ~isempty(x));
    addParameter(p,'Phi',[],@(x) isempty(x) || matrix(x));
    addParameter(p,'DataFidelity','L2',@(x) (ischar(x) && isrow(x)) || (isstring(x) && isscalar(x)));
    addParameter(p,'q_norm',0.5,@(x) scalar(x) && x >= 0 && x <= 1);
    addParameter(p,'RegularizationParameter',0.1,@(x) scalar(x) && x >= 0);
    addParameter(p,'ADMM_Rho',[],@(x) isempty(x) || (scalar(x) && x > 0));
    addParameter(p,'NumOrientations',1,@(x) scalar(x) && x >= 1 && x == fix(x));
    addParameter(p,'MaxIterations',500,@(x) scalar(x) && x >= 1 && x == fix(x));
    addParameter(p,'Tolerance',1e-5,@(x) scalar(x) && x >= 0);

    parse(p,Data,L,varargin{:});
    opts = p.Results;
    nd = opts.NumOrientations;
    fidelity = upper(char(opts.DataFidelity));
    assert(any(strcmp(fidelity,{'L1','L2'})), 'seal_Lq_ADMM:InvalidFidelity', ...
        'DataFidelity must be L1 or L2.');
    assert(size(Data,1) == size(L,1) && mod(size(L,2),nd) == 0, ...
        'seal_Lq_ADMM:IncompatibleLeadfield', ...
        'The lead field must match the data channels and contain complete orientation groups.');

    Y = Data;
    if ~isempty(opts.Phi)
        assert(size(opts.Phi,2) == size(Data,2), 'seal_Lq_ADMM:IncompatibleBasis', ...
            'Phi must have one column per data time point.');
        Y = Data*pinv(opts.Phi);
    end

    fprintf('Running Spatio-Temporal L2,q-%s ADMM (q=%g, lambda=%g, nd=%d, K=%d)...\n', ...
        fidelity,opts.q_norm,opts.RegularizationParameter,nd,size(Y,2));

    if ~any(L(:)) || ~any(Y(:))
        W = zeros(size(L,2),size(Y,2),'like',Y);
        Param_Lq = solverDiagnostics(0,0,0,NaN,true);
    elseif strcmp(fidelity,'L2') && opts.RegularizationParameter == 0
        W = lsqminnorm(L,Y);
        Param_Lq = solverDiagnostics(0,0,0,NaN,true);
    elseif strcmp(fidelity,'L2')
        [W,Param_Lq] = solveLeastSquares(Y,L,opts);
    else
        [W,Param_Lq] = solveAbsoluteDeviation(Y,L,opts);
    end

    Source_Lq = W;
    if ~isempty(opts.Phi)
        Source_Lq = W*opts.Phi;
    end
    Param_Lq.BasisCoefficients = W;
    Param_Lq.OptionsPassed = opts;
end

function [Z,diagnostics] = solveLeastSquares(Y,L,opts)
    q = opts.q_norm;
    lambda = opts.RegularizationParameter;
    nd = opts.NumOrientations;
    rho = opts.ADMM_Rho;
    if isempty(rho), rho = 1; end

    gram = L*L';
    sensorEye = eye(size(gram),'like',gram);
    sensorSolver = decomposition(gram+(rho/2)*sensorEye,'chol');
    Z = zeros(size(L,2),size(Y,2),'like',Y);
    U = Z;
    twoBack = Z;
    repeats = 0;
    tolerance = opts.Tolerance*sqrt(numel(Z));
    converged = false;
    for iteration = 1:opts.MaxIterations
        previous = Z;
        center = Z-U;
        X = center+L'*(sensorSolver\(Y-L*center));
        Z = groupProx(X+U,q,lambda,rho,nd);
        U = U+(X-Z);
        primal = norm(X-Z,'fro');
        change = norm(Z-previous,'fro');
        dual = rho*change;

        restart = false;
        if primal < tolerance && dual < tolerance
            gradient = 2*(L'*(L*Z-Y));
            dual = max(dual,norm(stationarityByGroup(Z,gradient,q,lambda,nd)));
            restart = dual >= tolerance;
            if ~restart && q < 1 && ~any(Z(:))
                lipschitz = 2*norm(gram,2);
                trial = groupProx(-gradient/lipschitz,q,lambda,lipschitz,nd);
                restart = any(trial(:));
            end
            if ~restart
                converged = true;
                break
            end
        elseif q < 1
            % The fractional proximal can repeatedly drop and restore a group.
            if iteration >= 3 && primal >= tolerance && dual >= tolerance && ...
                    change > 0 && norm(Z-twoBack,'fro') <= .25*change
                repeats = repeats+1;
            else
                repeats = 0;
            end
            restart = repeats >= 2;
        end
        if restart && iteration < opts.MaxIterations
            [Z,diagnostics] = recoverLeastSquares(Y,L,opts,rho,gram,Z,iteration);
            return
        end
        twoBack = previous;
    end
    diagnostics = solverDiagnostics(iteration,primal,dual,rho,converged);
end

function [Z,diagnostics] = recoverLeastSquares(Y,L,opts,rho,gram,Z,completed)
    q = opts.q_norm;
    lambda = opts.RegularizationParameter;
    nd = opts.NumOrientations;
    lipschitz = 2*norm(gram,2);
    % Restart from the better of descent steps taken from the estimate and zero.
    X = groupProx(Z-(2/lipschitz)*(L'*(L*Z-Y)),q,lambda,lipschitz,nd);
    fromZero = groupProx((2/lipschitz)*(L'*Y),q,lambda,lipschitz,nd);
    if l2Objective(fromZero,Y,L,q,lambda,nd) < l2Objective(X,Y,L,q,lambda,nd)
        X = fromZero;
    end
    gradient = 2*(L'*(L*X-Y));
    rhoSafe = 2*lipschitz;
    rho = min(rho,rhoSafe);
    sensorEye = eye(size(gram),'like',gram);
    sensorSolver = decomposition(gram+(rho/2)*sensorEye,'chol');

    tolerance = opts.Tolerance*sqrt(numel(X));
    converged = false;
    for iteration = completed+1:opts.MaxIterations
        while true
            Z = groupProx(X-gradient/rho,q,lambda,rho,nd);
            center = Z+gradient/rho;
            correction = L'*(sensorSolver\(Y-L*center));
            nextX = center+correction;
            primal = norm(nextX-Z,'fro');
            change = norm(nextX-X,'fro');
            dual = rho*change;
            if primal < tolerance && dual < tolerance
                lossGradient = 2*(L'*(L*Z-Y));
                dual = max(dual,norm(stationarityByGroup(Z,lossGradient,q,lambda,nd)));
                converged = dual < tolerance;
            end
            % With the smooth block last, its curvature bounds dual ascent.
            % Increase rho and retry steps that cannot ensure descent.
            if converged || rho >= rhoSafe || primal <= change/sqrt(2)
                break
            end
            rho = min(rhoSafe,max(2*rho,1.5*rho*(primal/max(change,realmin))));
            sensorSolver = decomposition(gram+(rho/2)*sensorEye,'chol');
        end
        X = nextX;
        gradient = -rho*correction;
        if converged, break; end
    end
    diagnostics = solverDiagnostics(iteration,primal,dual,rho,converged);
    diagnostics.SafeguardIterations = iteration-completed;
end

function [X,diagnostics] = solveAbsoluteDeviation(Y,L,opts)
    q = opts.q_norm;
    lambda = opts.RegularizationParameter;
    nd = opts.NumOrientations;
    rho = opts.ADMM_Rho;
    if isempty(rho), rho = 100; end
    % Work with fidelity plus lambda times the penalty. A zero lambda is LAD.
    rhoScale = lambda;
    if rhoScale == 0, rhoScale = 1; end
    rho = rho*rhoScale;

    scale = 1.01*sqrt(norm(L*L',2));
    A = L/scale;
    y = Y/scale;
    smoothing = 1e-3;
    % Equilibrate each source group and transform its penalty by the same change of variables.
    sensitivity = groupRadius(A',nd);
    sensitivity(sensitivity == 0) = 1;
    sensitivity = max(sensitivity,sqrt(realmin));
    sourceScale = repelem(1./sensitivity,nd);
    A = A.*sourceScale';
    weight = lambda./sensitivity.^q;
    step = 0.99/norm(A*A',2);
    X = zeros(size(A,2),size(y,2),'like',y);
    V = zeros(size(y),'like',y);
    multiplier = V;
    residual = -y;
    sensorTolerance = opts.Tolerance*min(sqrt(numel(y)),norm(y,'fro'));
    sourceTolerance = opts.Tolerance*sqrt(numel(X));
    converged = false;
    for iteration = 1:opts.MaxIterations
        Vprev = V;
        center = X-step*(A'*(residual-V-multiplier/rho));
        X = groupProx(center,q,weight*step,rho,nd);

        residual = A*X-y;
        V = smoothAbsoluteProx(residual-multiplier/rho,1/rho,smoothing);
        % Exact residual-block optimality gives the updated unscaled multiplier.
        multiplier = -V./hypot(V,smoothing);
        primal = norm(residual-V,'fro');
        stalled = false;
        if primal < sensorTolerance || iteration == opts.MaxIterations
            gradient = A'*(residual./hypot(residual,smoothing));
            prox = groupProx(X-(step/rho)*gradient,q,weight*step,rho,nd);
            mapping = (rho/step)*norm(X-prox,'fro');
            direct = norm(stationarityByGroup(X,gradient,q,weight,nd));
            % An overly large rho can round a proximal update to zero.
            stalled = mapping <= sourceTolerance && direct >= sourceTolerance;
            dual = max(mapping,direct);
            converged = primal < sensorTolerance && dual < sourceTolerance;
            if converged, break; end
        end
        if mod(iteration,5) == 0 && iteration < opts.MaxIterations
            projectedChange = rho*norm(A'*(V-Vprev),'fro');
            if stalled || projectedChange > 10*primal
                rho = rho/2;
            elseif primal > 10*projectedChange
                rho = 2*rho;
            end
        end
    end
    X = X.*sourceScale;
    diagnostics = solverDiagnostics(iteration,primal,dual,rho/rhoScale,converged);
end

function groupResidual = stationarityByGroup(X,gradient,q,lambda,nd)
    if ~any(lambda)
        groupResidual = groupRadius(gradient,nd);
        return
    end
    radius = groupRadius(X,nd);
    lambda = lambda+zeros(size(radius),'like',radius);
    active = radius > 0;
    if q > 0
        divisor = radius;
        divisor(~active) = 1;
        magnitude = zeros(size(radius),'like',radius);
        magnitude(active) = (lambda(active)*q).*radius(active).^(q-1);
        gradient = gradient+(X./repelem(divisor,nd)).*repelem(magnitude,nd);
    end
    groupResidual = groupRadius(gradient,nd);
    if q == 1
        groupResidual(~active) = max(groupResidual(~active)-lambda(~active),0);
    else
        groupResidual(~active) = 0;
    end
end

function X = groupProx(X,q,lambda,rho,nd)
    if ~any(lambda), return; end
    radius = groupRadius(X,nd);
    magnitude = radiusProx(radius,q,lambda,rho);
    scale = zeros(size(radius),'like',radius);
    nonzero = radius > 0;
    scale(nonzero) = magnitude(nonzero)./radius(nonzero);
    X = X.*repelem(scale,nd);
end

function objective = l2Objective(X,Y,L,q,lambda,nd)
    radius = groupRadius(X,nd);
    objective = norm(L*X-Y,'fro')^2+lambda*sum(radius(radius > 0).^q);
end

function radius = groupRadius(X,nd)
    if nd == 1
        radius = vecnorm(X,2,2);
    else
        tensor = reshape(X,nd,[],size(X,2));
        stacked = reshape(permute(tensor,[1 3 2]),nd*size(X,2),[]);
        radius = vecnorm(stacked,2,1)';
    end
end

function magnitude = radiusProx(radius,q,lambda,rho)
    if q == 1
        magnitude = max(radius-lambda/rho,0);
        return
    end
    logWeight = log(lambda)-log(rho);
    if q == 0
        magnitude = radius;
        magnitude(radius <= exp((log(2)+logWeight)/2)) = 0;
        return
    end

    % Compare against the global switch to zero before solving for the root.
    logMinimum = (logWeight+log(2*(1-q)))/(2-q);
    cutoff = exp(logMinimum+log1p(q/(2*(1-q))));
    active = radius > cutoff;
    b = radius(active);
    if ~isscalar(logWeight)
        logWeight = logWeight(active);
    end
    coefficient = exp(logWeight+log(q)-(2-q)*log(b));
    if q == 0.5
        % Substituting sqrt(magnitude/b) gives a cubic with a known large root.
        ratio = (2/sqrt(3)*cos(acos(-(3*sqrt(3)/2)*coefficient)/3)).^2;
    else
        % On the active branch the derivative in this relative variable is
        % bounded away from zero. Newton descends from the upper endpoint.
        ratio = ones(size(b),'like',b);
        for iteration = 1:32
            term = coefficient.*ratio.^(q-1);
            adjustment = (ratio+term-1)./(1+(q-1)*term./ratio);
            ratio = ratio-adjustment;
            if all(abs(adjustment) <= 4*eps(ratio)), break; end
        end
    end
    magnitude = zeros(size(radius),'like',radius);
    magnitude(active) = b.*min(ratio,1);
end

function V = smoothAbsoluteProx(center,weight,smoothing)
    % Solve v + weight*v/hypot(v,smoothing) = abs(center) on its positive branch.
    target = abs(center);
    lower = max(target-weight,target*(smoothing/(smoothing+weight)));
    upper = target;
    v = lower;
    tolerance = 4*eps(target);
    for iteration = 1:50
        h = hypot(v,smoothing);
        rootResidual = v+weight*(v./h)-target;
        active = abs(rootResidual) > tolerance & upper-lower > tolerance;
        if ~any(active(:)), break; end
        tooLow = active & rootResidual < 0;
        tooHigh = active & rootResidual > 0;
        lower(tooLow) = v(tooLow);
        upper(tooHigh) = v(tooHigh);
        candidate = v-rootResidual./(1+(weight./h).*(smoothing./h).^2);
        outside = candidate <= lower | candidate >= upper;
        candidate(outside) = lower(outside)+(upper(outside)-lower(outside))/2;
        v(active) = candidate(active);
    end
    V = sign(center).*v;
end

function diagnostics = solverDiagnostics(iteration,primal,dual,rho,converged)
    diagnostics = struct('Iterations',iteration,'PrimalResidual',primal, ...
        'DualResidual',dual,'FinalRho',rho,'ExitReason','max_iterations');
    if converged
        diagnostics.ConvergedAt = iteration;
        diagnostics.ExitReason = 'converged';
    end
end
