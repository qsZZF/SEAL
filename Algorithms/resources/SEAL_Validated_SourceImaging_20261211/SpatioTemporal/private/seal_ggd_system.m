function sys = seal_ggd_system(L,B,V,labels,exactThreshold)
%SEAL_GGD_SYSTEM Exact source updates and posterior moments for VSSI-GGD.
%   A graph with constant null modes is specified by its component labels.
%   Empty labels indicate a full-column-rank variation operator.

    n = size(L,2);
    dense = n<=exactThreshold;
    free = 1:n;
    components = sparse(n,0);
    precisionRank = n;
    constantLogdet = 0;
    Lfree = L;
    Bfree = B;
    if ~isempty(labels)
        % Remove one representative per component and solve the remaining
        % constant modes through the data, including any invisible gauge.
        [~,~,component] = unique(labels(:));
        counts = accumarray(component,1);
        anchors = accumarray(component,(1:n)',[],@min);
        free = setdiff(free,anchors);
        % Sum first so a normalized constant cannot turn cancellation into gain.
        membership = sparse((1:n)',component,1);
        components = sparse((1:n)',component,1./sqrt(counts(component)));
        constantGain = (L*membership)./sqrt(counts');
        % Bound roundoff using each component's original lead-field magnitudes.
        % A small, coherent component can still be visible next to a null one.
        gainError = (abs(L)*components).*(counts'*eps);
        constantGain(abs(constantGain)<=gainError) = 0;
        [sensorBasis,D,coefficientBasis] = svd(constantGain,'econ');
        singularValues = diag(D);
        svdError = max(size(constantGain))*eps(max(singularValues));
        modeError = vecnorm(gainError*abs(coefficientBasis),2,1)';
        visible = singularValues>max(svdError,modeError);
        visibleSensors = sensorBasis(:,visible);
        visibleCoefficients = coefficientBasis(:,visible);
        visibleValues = singularValues(visible);
        precisionRank = numel(free)+numel(visibleValues);
        retain = null(visibleSensors')';
        Lfree = retain*L;
        Bfree = retain*B;
        % The pinned-coordinate Jacobian also applies on the observable subspace.
        constantLogdet = sum(log(counts))+2*sum(log(visibleValues));
    end

    if ~dense && ~isempty(free)
        free = free(symamd(V(:,free)'*V(:,free)));
    end
    Vfree = V(:,free);
    Lfree = Lfree(:,free);

    Q = Vfree'*Vfree;
    if dense, Q = full(Q); end
    graphFactor = gramFactor(Q,@() Vfree);
    compressedGain = graphFactor\Lfree';
    gain = graphFactor'\compressedGain;
    gram = compressedGain'*compressedGain;
    factorRho = 0;
    sensorFactor = [];

    sys.solve = @solveSource;
    sys.refine = @refineSource;
    sys.evidence = @posteriorMoments;
    sys.PrecisionRank = precisionRank;
    sys.MatrixBackend = 'sparse exact';
    if dense, sys.MatrixBackend = 'dense exact'; end

    function S = solveSource(U,Z,rho)
        if rho~=factorRho
            identity = eye(size(gram));
            sensorFactor = gramFactor(rho*identity+gram,@() [sqrt(rho)*identity;compressedGain]);
            factorRho = rho;
        end
        base = graphFactor'\(graphFactor\(Vfree'*(U-Z/rho)));
        innovation = Bfree-Lfree*base;
        correction = sensorFactor'\(sensorFactor\innovation);
        S = expandSource(base+gain*correction);
    end

    function [S,steps] = refineSource(S,seed,c,p,weight,budget,tol)
        % Use the same pinned graph and projected measurements as the ADMM solve.
        if ~isempty(components)
            S = S-S(anchors(component),:);
            seed = seed-seed(anchors(component),:);
        end
        [X,steps] = refineFeasible(S(free,:),seed(free,:),Bfree,Lfree,Vfree,c,p,weight,budget,tol);
        S = expandSource(X);
    end

    function S = expandSource(X)
        S = zeros(n,size(B,2));
        S(free,:) = X;
        if ~isempty(components)
            center = components'*S;
            fit = zeros(size(center));
            if ~isempty(visibleValues)
                target = B-L*S+constantGain*center;
                fit = visibleCoefficients*((visibleSensors'*target)./visibleValues);
            end
            S = S+components*(fit-center);
        end
    end

    function [xi,logdetA] = posteriorMoments(gamma)
        gamma = gamma(:);
        assert(numel(gamma)==size(Vfree,1) && all(isfinite(gamma) & gamma>0), ...
            'seal_VSSI_GGD:InvalidPrecision','Edge precisions must be finite and positive.');
        weighted = sqrt(gamma).*Vfree;
        Qgamma = weighted'*weighted;
        if dense
            R = gramFactor(full(Qgamma)+Lfree'*Lfree,@() [weighted;Lfree]);
            logdetA = constantLogdet+2*sum(log(diag(R)));
            xi = zeros(size(gamma));
            for first = 1:128:numel(gamma)
                edge = first:min(first+127,numel(gamma));
                Y = R\Vfree(edge,:)';
                xi(edge) = full(sum(Y.^2,1))';
            end
            return
        end

        R = gramFactor(Qgamma,@() weighted);
        T = R\Lfree';
        identity = eye(size(T,2));
        C = gramFactor(identity+T'*T,@() [identity;T]);
        logdetA = constantLogdet+2*(sum(log(full(diag(R))))+sum(log(diag(C))));
        posteriorGain = (R'\T)/C';
        xi = zeros(size(gamma));
        for first = 1:128:numel(gamma)
            edge = first:min(first+127,numel(gamma));
            edgeOperator = Vfree(edge,:);
            Y = R\edgeOperator';
            baseVariance = full(sum(Y.^2,1))';
            value = baseVariance-sum((edgeOperator*posteriorGain).^2,2);
            % In strong sensor directions, evaluate the same expression
            % as the residual of a ridge least-squares problem.
            small = value<sqrt(eps)*baseVariance;
            if any(small)
                Ysmall = Y(:,small);
                coeff = C'\(C\(T'*Ysmall));
                value(small) = sum((Ysmall-T*coeff).^2,1)'+sum(coeff.^2,1)';
            end
            xi(edge) = value;
        end
    end
end

function [X,steps] = refineFeasible(X,seed,B,L,V,c,p,weight,budget,tol)
    % Tangent majorization in squared row norms of V*X. Every candidate
    % competes against the exact weighted least-squares step on the same loss.
    depth = 5;
    deltaX = zeros(numel(X),depth);
    deltaG = deltaX;
    pairs = 0;
    [cost,energy,residual] = surrogate(X,B,L,V,c,p,weight);
    [initial,seedEnergy,seedFit] = surrogate(seed,B,L,V,c,p,weight);
    if initial<cost
        X = seed;
        cost = initial;
        energy = seedEnergy;
        residual = seedFit;
    end
    gamma = weight*(c+energy).^(p/2-1);
    gradient = L'*residual+V'*(gamma.*(V*X));
    steps = 0;
    while steps<budget
        weighted = sqrt(gamma).*V;
        R = gramFactor(weighted'*weighted,@() weighted);
        T = R\L';
        I = eye(size(T,2));
        C = gramFactor(I+T'*T,@() [I;T]);
        trial = R'\(T*(C'\(C\B)));
        [best,trialEnergy,fit] = surrogate(trial,B,L,V,c,p,weight);
        steps = steps+1;
        if pairs>0
            order = mod(max(0,pairs-depth):pairs-1,depth)+1;
            direction = lbfgsStep(gradient,deltaX(:,order),deltaG(:,order),R,T,C);
            if gradient(:)'*direction(:)<0
                for scale = [1 .5 2]
                    candidate = X+scale*direction;
                    [value,candidateEnergy,candidateFit] = surrogate(candidate,B,L,V,c,p,weight);
                    if isfinite(value) && value<best-64*eps(max(1,abs(best)))
                        best = value;
                        trial = candidate;
                        trialEnergy = candidateEnergy;
                        fit = candidateFit;
                    end
                end
            end
        end
        if ~isfinite(best) || best>cost+64*eps(max(1,abs(cost))), break; end
        gamma = weight*(c+trialEnergy).^(p/2-1);
        dataTerm = L'*fit;
        priorTerm = V'*(gamma.*(V*trial));
        newGradient = dataTerm+priorTerm;
        step = trial(:)-X(:);
        change = newGradient(:)-gradient(:);
        X = trial;
        cost = best;
        gradient = newGradient;
        threshold = tol*(.01*sqrt(numel(X))+max(norm(dataTerm,'fro'),norm(priorTerm,'fro')));
        if norm(gradient,'fro')<=threshold, break; end
        if step'*change>1e-12*norm(step)*norm(change)
            column = mod(pairs,depth)+1;
            deltaX(:,column) = step;
            deltaG(:,column) = change;
            pairs = pairs+1;
        end
    end
end

function direction = lbfgsStep(gradient,steps,changes,R,T,C)
    % Two-loop recursion with the same MM precision as the initial Hessian.
    curvature = sum(steps.*changes,1);
    alpha = zeros(size(curvature));
    q = gradient(:);
    for i=numel(curvature):-1:1
        alpha(i) = (steps(:,i)'*q)/curvature(i);
        q = q-alpha(i)*changes(:,i);
    end
    a = R\reshape(q,size(gradient));
    b = R'\(a-T*(C'\(C\(T'*a))));
    r = b(:);
    for i=1:numel(curvature)
        beta = (changes(:,i)'*r)/curvature(i);
        r = r+steps(:,i)*(alpha(i)-beta);
    end
    direction = -reshape(r,size(gradient));
end

function [cost,energy,residual] = surrogate(X,B,L,V,c,p,weight)
    energy = sum((V*X).^2,2);
    residual = L*X-B;
    cost = .5*norm(residual,'fro')^2+(weight/p)*sum((c+energy).^(p/2));
end

function R = gramFactor(gram,rows)
    [R,flag] = chol((gram+gram')/2,'lower');
    pivots = full(diag(R));
    illConditioned = ~isempty(pivots) && min(pivots)<=eps^(1/4)*max(pivots);
    if flag~=0 || illConditioned
        % Factor the unsquared model when the Gram matrix loses precision.
        upper = qr(rows(),0);
        R = upper(1:size(gram,1),:)';
        R = R.*sign(full(diag(R)))';
        assert(all(diag(R)>0),'seal_VSSI_GGD:SingularPrecision', ...
            'Precision is singular outside the declared constant modes.');
    end
end
