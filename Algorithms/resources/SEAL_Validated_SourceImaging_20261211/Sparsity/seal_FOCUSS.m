function [S_final, Param_FOCUSS] = seal_FOCUSS(Data,L,varargin)
%SEAL_FOCUSS Classic per-sample FOCUSS and joint M-FOCUSS.
%   [S,P] = seal_FOCUSS(Data,L) estimates joint spatiotemporal support by
%   iteratively reweighted least squares. For fixed lambda the objective is
%   ||X-L*S||_F^2 + (2*lambda/p)*sum((||S_i||_F^2+eps)^(p/2)). At p=0,
%   the penalty is lambda*sum(log(||S_i||_F^2+eps)).
%
%   'Mode' is 'MFOCUSS' (default) or 'SMV' (per-timepoint FOCUSS).
%   'p' in [0,1] defaults to 0.8. 'InitMethod' is 'wMNE' (default),
%   'sLORETA', or 'MNE' (uniform lead-field scaling).
%   'RegMethod' is 'fixed' (default), 'gcv', or 'adaptive'. 'lambda' is a
%   relative regularization ratio (default 1e-2), unused by GCV.
%   'DepthWeight' defaults to 0.5. 'NoiseCov' whitens the sensors when
%   supplied; [] and an all-zero covariance leave the input space unchanged.
%   'NumOrientations' defaults to 1. 'max_iter' and 'tol' default to
%   50 and 1e-5, for the relative change of successive source estimates.
%   'PruneThresh' defaults to 1e-6 (0 disables pruning). A proposed
%   pruned update must reduce the objective at its current lambda.
%   'EpsSmooth' defaults to 1e-12 (floor 1e-16 for the log penalty).
%   'Verbose' prints each accepted state's progress (default true).
%
%   P.ExitReason describes the stop. TerminalStationarity is the relative
%   first-order residual on the retained support for the final lambda.
%   In SMV mode its scalar value is the maximum over time points.

    finiteMatrix = @(x) isnumeric(x) && isreal(x) && ismatrix(x) && ...
        ~isempty(x) && all(isfinite(x(:)));
    scalar = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
    nonnegative = @(x) scalar(x) && x>=0;
    unit = @(x) scalar(x) && x>=0 && x<=1;
    positiveInteger = @(x) scalar(x) && x>=1 && x==fix(x);
    name = @(x) (ischar(x) && isrow(x)) || (isstring(x) && isscalar(x));
    parser = inputParser;
    parser.CaseSensitive = false;
    addRequired(parser,'Data',finiteMatrix);
    addRequired(parser,'L',finiteMatrix);
    addParameter(parser,'Mode','MFOCUSS',name);
    addParameter(parser,'p',0.8,unit);
    addParameter(parser,'RegMethod','fixed',name);
    addParameter(parser,'lambda',1e-2,nonnegative);
    addParameter(parser,'InitMethod','wMNE',name);
    addParameter(parser,'DepthWeight',0.5,unit);
    addParameter(parser,'NoiseCov',[],@(x) isempty(x) || finiteMatrix(x));
    addParameter(parser,'NumOrientations',1,positiveInteger);
    addParameter(parser,'max_iter',50,positiveInteger);
    addParameter(parser,'tol',1e-5,@(x) scalar(x) && x>0);
    addParameter(parser,'PruneThresh',1e-6,nonnegative);
    addParameter(parser,'EpsSmooth',1e-12,nonnegative);
    addParameter(parser,'Verbose',true,@(x) islogical(x) && isscalar(x));
    parse(parser,Data,L,varargin{:});
    opts = parser.Results;

    Param_FOCUSS.OptionsPassed = opts;
    opts.Mode = validatestring(opts.Mode,{'MFOCUSS','SMV'});
    opts.RegMethod = validatestring(opts.RegMethod,{'fixed','gcv','adaptive'});
    opts.InitMethod = validatestring(opts.InitMethod,{'mne','wmne','sloreta'});
    if opts.p==0, opts.EpsSmooth=max(opts.EpsSmooth,1e-16); end
    Param_FOCUSS.EffectiveEpsSmooth = opts.EpsSmooth;

    [nChannels,nTimes] = size(Data);
    nComponents = size(L,2);
    nd = opts.NumOrientations;
    assert(size(L,1)==nChannels && mod(nComponents,nd)==0, ...
        'seal_FOCUSS:Dimensions','Data channels and lead-field orientations must agree.');

    Data = double(Data);
    L = double(L);
    whitening = 'none';
    if ~isempty(opts.NoiseCov)
        covariance = full(double(opts.NoiseCov));
        assert(isequal(size(covariance),[nChannels nChannels]), ...
            'seal_FOCUSS:NoiseCovDimensions','NoiseCov must match the sensor count.');
        if ~any(covariance(:))
            % A zero covariance has no scale or direction to use for whitening.
            whitening = 'identity_zero_covariance';
        else
            [U,D] = eig((covariance+covariance')/2);
            d = diag(D);
            largest = max(d);
            assert(largest>0 && min(d)>=-1e-12*largest, ...
                'seal_FOCUSS:InvalidNoiseCov','NoiseCov must be positive semidefinite.');
            d = max(d,max(1e-12*largest,realmin));
            whitener = U'./sqrt(d);
            Data = whitener*Data;
            L = whitener*L;
            whitening = 'whitened';
        end
    end
    Param_FOCUSS.Whitening = whitening;

    dataScale = norm(Data,'fro');
    assert(isfinite(dataScale) && all(isfinite(L(:))), ...
        'seal_FOCUSS:InvalidScale','The whitened input scale must be finite.');
    Param_FOCUSS.DataScale = dataScale;
    if ~any(L(:)) || dataScale==0
        S_final = zeros(nComponents,nTimes);
        Param_FOCUSS.SourceScale = ones(nComponents,1);
        Param_FOCUSS.iterations_run = 0;
        Param_FOCUSS.FinalLambda = 0;
        Param_FOCUSS.ActiveCount = 0;
        Param_FOCUSS.Converged = true;
        Param_FOCUSS.TerminalStationarity = 0;
        if ~any(L(:)), reason = 'zero_leadfield'; else, reason = 'zero_data'; end
        Param_FOCUSS.ExitReason = reason;
        if strcmp(opts.Mode,'SMV')
            Param_FOCUSS.history = struct('iters_per_t',zeros(1,nTimes), ...
                'active_per_t',zeros(1,nTimes),'lam_per_t',zeros(1,nTimes), ...
                'exit_reason_per_t',repmat({reason},1,nTimes));
        else
            Param_FOCUSS.history = struct('cost',[],'rel_change',[],'lambda_hist',[], ...
                'active_sources',[],'relative_cost_change',[],'prune_rejected',false(0,1), ...
                'pruned_locations',[],'terminal_stationarity',0,'full_stationarity',0,'exit_reason',reason);
        end
        return
    end
    X = Data/dataScale;

    % Retain the original depth-coordinate conventions for each initializer.
    nLocations = nComponents/nd;
    blockNorms = zeros(nLocations,1);
    for s = 1:nLocations
        idx = (s-1)*nd+(1:nd);
        blockNorms(s) = norm(L(:,idx),'fro');
    end
    referenceNorm = mean(blockNorms(blockNorms>0));
    if strcmp(opts.InitMethod,'mne') && opts.DepthWeight>0
        locationScale = repmat(referenceNorm,nLocations,1);
    else
        locationScale = max(blockNorms,eps).^opts.DepthWeight*referenceNorm^(1-opts.DepthWeight);
    end
    sourceScale = repelem(locationScale,nd);
    L = L./sourceScale';

    if strcmp(opts.Mode,'MFOCUSS')
        if opts.Verbose
            fprintf('Running M-FOCUSS (p=%.2f, Init=%s, Reg=%s, nd=%d)...\n', ...
                opts.p,opts.InitMethod,opts.RegMethod,nd);
        end
        [S,history] = runCore(X,L,opts);
        Param_FOCUSS.history = history;
        Param_FOCUSS.iterations_run = numel(history.rel_change);
        Param_FOCUSS.FinalLambda = history.lambda_hist(end);
        Param_FOCUSS.ActiveCount = history.active_sources(end);
        Param_FOCUSS.TerminalStationarity = history.terminal_stationarity;
        Param_FOCUSS.ExitReason = history.exit_reason;
        Param_FOCUSS.Converged = strcmp(history.exit_reason,'relative_change');
    else
        if opts.Verbose
            fprintf('Running SMV-FOCUSS across %d samples (p=%.2f, Reg=%s)...\n',nTimes,opts.p,opts.RegMethod);
        end
        opts.Verbose = false;
        S = zeros(nComponents,nTimes);
        iterations = zeros(1,nTimes);
        active = zeros(1,nTimes);
        lambda = zeros(1,nTimes);
        stationarity = zeros(1,nTimes);
        exits = repmat({'zero_data'},1,nTimes);
        for t = 1:nTimes
            scale = norm(X(:,t));
            if scale==0, continue; end
            [estimate,h] = runCore(X(:,t)/scale,L,opts);
            S(:,t) = estimate*scale;
            iterations(t) = numel(h.rel_change);
            active(t) = h.active_sources(end);
            lambda(t) = h.lambda_hist(end);
            stationarity(t) = h.terminal_stationarity;
            exits{t} = h.exit_reason;
        end
        Param_FOCUSS.history.iters_per_t = iterations;
        Param_FOCUSS.history.active_per_t = active;
        Param_FOCUSS.history.lam_per_t = lambda;
        Param_FOCUSS.history.exit_reason_per_t = exits;
        Param_FOCUSS.history.stationarity_per_t = stationarity;
        Param_FOCUSS.iterations_run = mean(iterations);
        Param_FOCUSS.ActiveCount = mean(active);
        Param_FOCUSS.TerminalStationarity = max(stationarity);
        Param_FOCUSS.Converged = all(ismember(exits,{'relative_change','zero_data'}));
        if any(strcmp(exits,'non_descent_step'))
            Param_FOCUSS.ExitReason = 'non_descent_step';
        elseif Param_FOCUSS.Converged
            Param_FOCUSS.ExitReason = 'relative_change';
        else
            Param_FOCUSS.ExitReason = 'max_iterations';
        end
    end

    S_final = (S./sourceScale)*dataScale;
    Param_FOCUSS.SourceScale = sourceScale;
end

function [S,history] = runCore(X,L,opts)
    [nChannels,nTimes] = size(X);
    nComponents = size(L,2);
    nd = opts.NumOrientations;
    nLocations = nComponents/nd;
    power = 1-.5*opts.p;

    K0 = symmetricGram(L,L);
    if strcmp(opts.RegMethod,'gcv')
        [lambda,U,d] = select_lambda_gcv(K0,X);
        S = L'*(U*((U'*X)./(d+lambda)));
        if strcmp(opts.InitMethod,'sloreta')
            H = (U'*L)./sqrt(d+lambda);
            S = standardize_from_H(S,H,nd,nLocations);
        end
    else
        lambda = max(opts.lambda,1e-6)*trace(K0)/nChannels;
        [alpha,R,U,d] = sensorSolve(K0,lambda,X);
        S = L'*alpha;
        if strcmp(opts.InitMethod,'sloreta')
            if isempty(R), H = (U'*L)./sqrt(d); else, H = R'\L; end
            S = standardize_from_H(S,H,nd,nLocations);
        end
    end

    fit = norm(X-L*S,'fro')^2;
    energy = groupedEnergy(S,nd,nLocations,nTimes);
    prior = sourcePenalty(energy,opts);
    alive = true(nLocations,1);
    fixedLambda = [];
    reason = 'max_iterations';
    fields = {'cost','rel_change','lambda_hist','active_sources','relative_cost_change','pruned_locations'};
    for i = 1:numel(fields), history.(fields{i})=zeros(opts.max_iter,1); end
    history.prune_rejected = false(opts.max_iter,1);

    for k = 1:opts.max_iter
        g = (energy+opts.EpsSmooth).^power;
        proposed = alive;
        amplitude = sqrt(energy);
        largest = max(amplitude);
        if opts.PruneThresh>0 && largest>0
            proposed = alive & (amplitude>=opts.PruneThresh*largest);
        end
        if ~any(proposed)
            eligible = find(alive);
            [~,strongest] = max(amplitude(eligible));
            proposed(eligible(strongest)) = true;
        end
        dropped = nnz(alive & ~proposed);

        [trial,trialFit,lambda,trialEnergy] = weightedUpdate(X,L,g.*proposed,opts,fixedLambda);
        trialPrior = sourcePenalty(trialEnergy,opts);
        [before,after,accepted] = compareObjectives(fit,prior,trialFit,trialPrior,lambda);
        if dropped>0 && ~accepted
            % The previous iterate is feasible only on the retained support.
            % Retry there with its original MM weights.
            history.prune_rejected(k) = true;
            [trial,trialFit,lambda,trialEnergy] = weightedUpdate(X,L,g.*alive,opts,fixedLambda);
            trialPrior = sourcePenalty(trialEnergy,opts);
            [before,after,accepted] = compareObjectives(fit,prior,trialFit,trialPrior,lambda);
            proposed = alive;
            dropped = 0;
        end
        if strcmp(opts.RegMethod,'fixed') && isempty(fixedLambda)
            fixedLambda = lambda;
        end

        change = 0;
        if accepted
            change = norm(trial-S,'fro')/(norm(S,'fro')+eps);
            S = trial;
            fit = trialFit;
            energy = trialEnergy;
            prior = trialPrior;
            alive = proposed;
        else
            reason = 'non_descent_step';
            after = before;
            dropped = 0;
        end
        history.cost(k) = after;
        history.rel_change(k) = change;
        history.lambda_hist(k) = lambda;
        history.active_sources(k) = nnz(alive);
        history.relative_cost_change(k) = abs(after-before)/max(abs(before),eps);
        history.pruned_locations(k) = dropped;
        if opts.Verbose
            fprintf('  Iter %2d | Active: %5d/%d | Lambda: %.2e | Cost: %.4e | RelChange: %.2e\n', ...
                k,nnz(alive),nLocations,lambda,after,change);
        end
        if ~accepted, break; end
        if change<opts.tol
            reason = 'relative_change';
            break
        end
    end
    fields = fieldnames(history);
    for i = 1:numel(fields), history.(fields{i})=history.(fields{i})(1:k,:); end
    [history.terminal_stationarity,history.full_stationarity] = ...
        terminalStationarity(X,L,S,energy,alive,lambda,opts);
    history.exit_reason = reason;
end

function [before,after,accepted] = compareObjectives(fit,prior,trialFit,trialPrior,lambda)
    before = fit+lambda*prior;
    after = trialFit+lambda*trialPrior;
    if lambda==0
        % The normalized data has unit Frobenius norm.
        accepted = isfinite(after) && sqrt(after)<=sqrt(before)+64*eps(max([1,sqrt(before),sqrt(after)]));
    else
        accepted = isfinite(after) && after<=before+64*eps(max(abs(before),abs(after)));
    end
end

function [S,fit,lambda,energy] = weightedUpdate(X,L,locationWeights,opts,fixedLambda)
    weights = repelem(locationWeights,opts.NumOrientations);
    active = weights>0;
    L_active = L(:,active);
    LG = L_active.*weights(active)';
    K = symmetricGram(LG,L_active);
    if strcmp(opts.RegMethod,'gcv')
        [lambda,U,d] = select_lambda_gcv(K,X);
        alpha = U*((U'*X)./(d+lambda));
    else
        if isempty(fixedLambda)
            lambda = opts.lambda*trace(K)/size(K,1);
        else
            lambda = fixedLambda;
        end
        alpha = sensorSolve(K,lambda,X);
    end
    S = zeros(size(L,2),size(X,2));
    activeSource = LG'*alpha;
    S(active,:) = activeSource;
    fit = norm(X-L_active*activeSource,'fro')^2;
    activeLocations = locationWeights>0;
    energy = zeros(size(locationWeights));
    energy(activeLocations) = groupedEnergy(activeSource,opts.NumOrientations, ...
        nnz(activeLocations),size(X,2));
end

function K = symmetricGram(A,B)
    K = A*B';
    K = (K+K')/2;
end

function energy = groupedEnergy(S,nd,locations,nTimes)
    group = reshape(S,nd,locations,nTimes);
    energy = reshape(sum(sum(group.^2,1),3),locations,1);
end

function prior = sourcePenalty(energy,opts)
    if opts.p>0
        prior = (2/opts.p)*sum((energy+opts.EpsSmooth).^(opts.p/2));
    else
        prior = sum(log(energy+opts.EpsSmooth));
    end
end

function [activeError,fullError] = terminalStationarity(X,L,S,energy,alive,lambda,opts)
    % The data and penalty gradients share the same norm scale. At a
    % nonsmooth zero (unsmoothed p<1), report the differentiable groups.
    radiusPower = (energy+opts.EpsSmooth).^(1-opts.p/2);
    differentiable = radiusPower>0;
    nd = opts.NumOrientations;
    usable = repelem(differentiable,nd);
    groups = repelem(radiusPower,nd);
    dataGradient = L'*(L*S-X);
    priorGradient = zeros(size(S));
    priorGradient(usable,:) = lambda*(S(usable,:)./groups(usable));
    activeError = gradientRatio(dataGradient,priorGradient,usable & repelem(alive,nd));
    fullError = gradientRatio(dataGradient,priorGradient,usable);
end

function value = gradientRatio(dataGradient,priorGradient,mask)
    a = dataGradient(mask,:);
    b = priorGradient(mask,:);
    value = norm(a+b,'fro')/max(norm(a,'fro')+norm(b,'fro'),eps);
end

function [alpha,R,U,d] = sensorSolve(K,lambda,X)
    R = [];
    U = [];
    d = [];
    if lambda>0
        [candidate,flag] = chol(K+lambda*eye(size(K,1)));
        if flag==0
            R = candidate;
            alpha = R\(R'\X);
            return
        end
    end

    % A zero penalty permits a singular Gram. Solve in its range rather
    % than adding a diagonal shift to the stated objective.
    [U,D] = eig(K);
    d = max(diag(D),0);
    if lambda==0
        valid = d>max(size(K))*eps(max(d));
        U = U(:,valid);
        d = d(valid);
    end
    d = d+lambda;
    alpha = U*((U'*X)./d);
end

function [lam_opt,U,sig] = select_lambda_gcv(K,X)
    [U,D] = eig(K);
    sig = max(diag(D),0);
    sig_max = max(sig);
    if sig_max<=0
        lam_opt = 1e-6;
        return
    end
    y_sq = sum((U'*X).^2,2);
    mask = (sig>1e-12*sig_max) | (y_sq>1e-12*max(y_sq));
    s_use = sig(mask);
    y_use = y_sq(mask);
    if isempty(s_use)
        lam_opt = 1e-3*sig_max;
        return
    end
    log_grid = linspace(log(1e-6*sig_max),log(1e1*sig_max),40);
    score = @(x) eval_gcv(exp(x),s_use,y_use);
    [~,idx] = min(arrayfun(score,log_grid));
    lo = log_grid(max(idx-1,1));
    hi = log_grid(min(idx+1,numel(log_grid)));
    if lo<hi
        log_opt = fminbnd(score,lo,hi,optimset('TolX',1e-4,'Display','off'));
    else
        log_opt = log_grid(idx);
    end
    lam_opt = exp(log_opt);
end

function val = eval_gcv(lambda,sig,y_sq)
    denom = sig+lambda;
    val = sum(y_sq./denom.^2)/max(mean(1./denom)^2,eps);
end

function S_std = standardize_from_H(S_mne,H,nd,nLocations)
    if nd==1
        S_std = S_mne./sqrt(max(sum(H.^2,1)',eps));
        return
    end
    S_std = zeros(size(S_mne));
    for s = 1:nLocations
        idx = (s-1)*nd+(1:nd);
        block = H(:,idx);
        R = symmetricGram(block',block');
        [basis,D] = eig(R);
        d = diag(D);
        largest = max(d);
        if largest>0
            d = max(d,1e-12*largest);
            S_std(idx,:) = basis*((basis'*S_mne(idx,:))./sqrt(d));
        end
    end
end
