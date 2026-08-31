function [dst_val, details] = calculate_emd_sinkhorn( ...
        dist1, dist2, cost_matrix, lambda, max_iter, tol, ...
        solverPolicy, exactThreshold)
%CALCULATE_EMD_SINKHORN Calculate EMD or Sinkhorn-regularized transport cost.
%
% input:
%   dist1 (Nx1 double)
%   dist2 (Nx1 double)
%   cost_matrix (NxN double): transport cost matrix
%   lambda: double, entropic regularization parameter. Smaller values are
%                       closer to exact EMD but less stable.
%   max_iter (int): Maximum number of Sinkhorn iterations. Default is 1000.
%   tol (double): Convergence tolerance. Default is 1e-5.
%   solverPolicy (text): 'auto' (default), 'exact', or 'sinkhorn'.
%   exactThreshold (integer): Largest exact LP allowed. Default: 200.
%
% output:
%   dst_val (double): exact EMD for small problems when linprog is available;
%                     otherwise debiased Sinkhorn transport divergence.
%   details (struct): actual solver path and Sinkhorn convergence metadata.
%
% The historical six-input, one-output call remains supported.
% Sinkhorn convergence is determined by both transport-plan marginal
% residuals. Scaling-vector updates are retained only as diagnostics because
% the reciprocal gauge freedom of u and v makes their absolute changes
% unsuitable as a formal stopping criterion.

    if nargin < 4 || isempty(lambda)
        lambda = 1;
    end
    if nargin < 5 || isempty(max_iter)
        max_iter = 1000;
    end
    if nargin < 6 || isempty(tol)
        tol = 1e-5;
    end
    if nargin < 7 || isempty(solverPolicy)
        solverPolicy = 'auto';
    end
    if nargin < 8 || isempty(exactThreshold)
        exactThreshold = 200;
    end

    if ~(isnumeric(dist1) && isreal(dist1) && isvector(dist1) && ...
            ~isempty(dist1) && all(isfinite(dist1(:))))
        error('calculate_emd_sinkhorn:InvalidFirstDistribution', ...
            'dist1 must be a nonempty, finite, real numeric vector.');
    end
    if ~(isnumeric(dist2) && isreal(dist2) && isvector(dist2) && ...
            ~isempty(dist2) && all(isfinite(dist2(:))))
        error('calculate_emd_sinkhorn:InvalidSecondDistribution', ...
            'dist2 must be a nonempty, finite, real numeric vector.');
    end
    dist1 = double(dist1(:));
    dist2 = double(dist2(:));
    N = length(dist1);

    if length(dist2) ~= N
        error('calculate_emd_sinkhorn:DistributionSizeMismatch', ...
            'dist1 and dist2 must have the same length.');
    end
    validCost = isnumeric(cost_matrix) && isreal(cost_matrix) && ...
        isequal(size(cost_matrix), [N, N]) && ...
        all(isfinite(cost_matrix(:))) && ...
        all(cost_matrix(:) >= 0);
    if ~validCost
        error('calculate_emd_sinkhorn:InvalidCostMatrix', ...
            ['cost_matrix must be a finite, nonnegative N-by-N matrix ' ...
             'matching the distributions.']);
    end
    cost_matrix = double(cost_matrix);
    if any(dist1 < 0) || any(dist2 < 0)
        error('calculate_emd_sinkhorn:NegativeDistribution', ...
            'Input distributions must be nonnegative.');
    end

    mass1 = sum(dist1);
    mass2 = sum(dist2);
    if mass1 <= eps || mass2 <= eps
        error('calculate_emd_sinkhorn:ZeroDistributionMass', ...
            'Input distributions must have positive total mass.');
    end
    inputsNormalized = ...
        abs(mass1 - 1) > 1e-6 || abs(mass2 - 1) > 1e-6;
    if inputsNormalized
        warning('calculate_emd_sinkhorn:NormalizeDistribution', ...
            'The sum of a distribution is not equal to 1; normalizing inputs.');
        dist1 = dist1 / mass1;
        dist2 = dist2 / mass2;
    end

    if ~(isnumeric(lambda) && isreal(lambda) && isscalar(lambda) && ...
            isfinite(lambda) && lambda > 0)
        error('calculate_emd_sinkhorn:InvalidRegularization', ...
            'lambda must be a positive finite scalar.');
    end
    lambda = double(lambda);
    if ~(isnumeric(max_iter) && isreal(max_iter) && ...
            isscalar(max_iter) && isfinite(max_iter) && ...
            max_iter >= 1 && max_iter == fix(max_iter))
        error('calculate_emd_sinkhorn:InvalidMaxIterations', ...
            'max_iter must be a positive integer.');
    end
    max_iter = double(max_iter);
    if ~(isnumeric(tol) && isreal(tol) && isscalar(tol) && ...
            isfinite(tol) && tol > 0)
        error('calculate_emd_sinkhorn:InvalidTolerance', ...
            'tol must be a positive finite scalar.');
    end
    tol = double(tol);
    if ~(ischar(solverPolicy) || ...
            (isstring(solverPolicy) && isscalar(solverPolicy)))
        error('calculate_emd_sinkhorn:InvalidSolverPolicy', ...
            'solverPolicy must be auto, exact, or sinkhorn.');
    end
    solverPolicy = lower(strtrim(char(solverPolicy)));
    if ~any(strcmp(solverPolicy, ...
            {'auto', 'exact', 'sinkhorn'}))
        error('calculate_emd_sinkhorn:InvalidSolverPolicy', ...
            'solverPolicy must be auto, exact, or sinkhorn.');
    end
    if ~(isnumeric(exactThreshold) && isreal(exactThreshold) && ...
            isscalar(exactThreshold) && isfinite(exactThreshold) && ...
            exactThreshold >= 1 && ...
            exactThreshold == fix(exactThreshold))
        error('calculate_emd_sinkhorn:InvalidExactThreshold', ...
            'exactThreshold must be a positive integer.');
    end
    exactThreshold = double(exactThreshold);

    linprogAvailable = exist('linprog', 'file') == 2;
    details = struct();
    details.SchemaVersion = 'seal-emd-transport-details-v1';
    details.NumSources = N;
    details.ExactThreshold = exactThreshold;
    details.RequestedSolverPolicy = solverPolicy;
    details.LinprogAvailable = linprogAvailable;
    details.InputDistributionsNormalized = inputsNormalized;
    details.InputMassBeforeNormalization = [mass1, mass2];
    details.Lambda = lambda;
    details.MaxIterations = max_iter;
    details.Tolerance = tol;
    details.TransportMethod = '';
    details.ExactDecision = '';
    details.ExactAttempted = false;
    details.ExactSucceeded = false;
    details.ExactExitFlag = NaN;
    details.ExactIterations = NaN;
    details.ExactFallbackIdentifier = '';
    details.ExactFallbackReason = '';
    details.SinkhornIterations = NaN;
    details.SinkhornConverged = NaN;
    details.SinkhornFinalUpdateResidual = NaN;
    details.SinkhornMarginalResidual = NaN;
    details.SinkhornComponents = struct();
    details.RegularizationApplied = false;

    if strcmp(solverPolicy, 'exact')
        if N > exactThreshold
            error('calculate_emd_sinkhorn:ExactProblemTooLarge', ...
                ['Exact transport requested for %d sources, exceeding ' ...
                 'EMDExactMaxSources=%d.'], N, exactThreshold);
        end
        if ~linprogAvailable
            error('calculate_emd_sinkhorn:LinprogUnavailable', ...
                'Exact transport requires linprog.');
        end
    end

    if strcmp(solverPolicy, 'sinkhorn')
        details.ExactDecision = 'skipped_by_solver_policy';
    elseif N > exactThreshold
        details.ExactDecision = 'skipped_above_exact_threshold';
    elseif ~linprogAvailable
        details.ExactDecision = 'skipped_linprog_unavailable';
    else
        details.ExactDecision = 'attempt_exact';
    end

    shouldAttemptExact = ...
        strcmp(solverPolicy, 'exact') || ...
        (strcmp(solverPolicy, 'auto') && ...
         N <= exactThreshold && linprogAvailable);
    if shouldAttemptExact
        details.ExactAttempted = true;
        try
            [dst_val, exactInfo] = ...
                emd_lin(dist1, dist2, cost_matrix);
            details.TransportMethod = 'exact_linear_program';
            details.ExactSucceeded = true;
            details.ExactExitFlag = exactInfo.ExitFlag;
            details.ExactIterations = exactInfo.Iterations;
            return;
        catch ME
            if strcmp(solverPolicy, 'exact')
                rethrow(ME);
            end
            details.ExactDecision = 'exact_failed_fallback_sinkhorn';
            details.ExactFallbackIdentifier = ME.identifier;
            details.ExactFallbackReason = ME.message;
            warning('calculate_emd_sinkhorn:LinearProgramFailed', ...
                ['Exact EMD via linprog failed (%s). Falling back to ' ...
                 'Sinkhorn.'], ME.message);
        end
    end

    % Use debiased Sinkhorn divergence so identical distributions map to 0.
    [ot12, info12] = sinkhorn_ot_cost( ...
        dist1, dist2, cost_matrix, lambda, max_iter, tol);
    [ot11, info11] = sinkhorn_ot_cost( ...
        dist1, dist1, cost_matrix, lambda, max_iter, tol);
    [ot22, info22] = sinkhorn_ot_cost( ...
        dist2, dist2, cost_matrix, lambda, max_iter, tol);
    dst_val = max(ot12 - 0.5 * (ot11 + ot22), 0);
    if ~(isreal(dst_val) && isfinite(dst_val))
        error('calculate_emd_sinkhorn:NonfiniteSinkhornResult', ...
            'Sinkhorn transport produced a nonfinite result.');
    end
    details.TransportMethod = 'debiased_sinkhorn_divergence';
    details.RegularizationApplied = true;
    details.SinkhornComponents = struct( ...
        'Cross', info12, ...
        'SelfFirst', info11, ...
        'SelfSecond', info22);
    details.SinkhornIterations = max([ ...
        info12.Iterations, info11.Iterations, info22.Iterations]);
    details.SinkhornConverged = ...
        info12.Converged && info11.Converged && info22.Converged;
    details.SinkhornFinalUpdateResidual = max([ ...
        info12.FinalUpdateResidual, ...
        info11.FinalUpdateResidual, ...
        info22.FinalUpdateResidual]);
    details.SinkhornMarginalResidual = max([ ...
        info12.MarginalResidual, ...
        info11.MarginalResidual, ...
        info22.MarginalResidual]);
end

function [dst_val, info] = emd_lin(dist1, dist2, cost_matrix)
% Solve exact EMD using linear programming.
    N = length(dist1);
    c = cost_matrix(:);

    Aeq = zeros(2 * N, N * N);
    for i = 1:N
        % sum(F(i,:)) = dist1(i)
        indices = (0:N-1) * N + i;
        Aeq(i, indices) = 1;

        % sum(F(:,i)) = dist2(i)
        indices = (i-1) * N + (1:N);
        Aeq(N + i, indices) = 1;
    end

    beq = [dist1; dist2];
    lb = zeros(N * N, 1);
    options = optimoptions('linprog', 'Display', 'none');

    [~, dst_val, exitflag, output] = ...
        linprog(c, [], [], Aeq, beq, lb, [], options);
    if exitflag <= 0
        error('calculate_emd_sinkhorn:LinprogDidNotConverge', ...
            'linprog did not converge. Exit flag: %d', exitflag);
    end
    info = struct();
    info.ExitFlag = double(exitflag);
    info.Iterations = NaN;
    if isstruct(output) && isfield(output, 'iterations') && ...
            isnumeric(output.iterations) && ...
            isscalar(output.iterations) && ...
            isfinite(output.iterations)
        info.Iterations = double(output.iterations);
    end
end

function [ot_cost, info] = sinkhorn_ot_cost( ...
        dist1, dist2, cost_matrix, lambda, max_iter, tol)
% Compute the entropic OT cost used by the debiased Sinkhorn divergence.
    N = length(dist1);
    K = exp(-cost_matrix / lambda);
    v = ones(N, 1);
    u = ones(N, 1);
    iterations = 0;
    finalUpdateResidual = Inf;
    rowResidual = Inf;
    columnResidual = Inf;
    marginalResidual = Inf;
    marginalConverged = false;

    for i = 1:max_iter
        iterations = i;
        kernelTimesV = K * v;
        u_new = dist1 ./ max(kernelTimesV, realmin);
        u_new(~isfinite(u_new)) = 0;

        kernelTransposeTimesU = K' * u_new;
        v_new = dist2 ./ max(kernelTransposeTimesU, realmin);
        v_new(~isfinite(v_new)) = 0;

        finalUpdateResidual = max( ...
            norm(v_new - v, 1), norm(u_new - u, 1));

        % The column marginal reuses K'*u_new from the v update. Only the
        % new K*v_new product is needed to evaluate the row marginal.
        kernelTimesVNew = K * v_new;
        rowResidual = norm( ...
            u_new .* kernelTimesVNew - dist1, 1);
        columnResidual = norm( ...
            v_new .* kernelTransposeTimesU - dist2, 1);
        marginalResidual = max(rowResidual, columnResidual);
        % Require a second complete scaling sweep before accepting
        % feasibility. A degenerate one-point distribution can satisfy both
        % marginals constructively on the first sweep without demonstrating
        % iterative convergence.
        marginalConverged = ...
            i > 1 && ...
            isfinite(rowResidual) && isfinite(columnResidual) && ...
            rowResidual <= tol && columnResidual <= tol;

        u = u_new;
        v = v_new;
        if marginalConverged
            break;
        end
    end

    P = bsxfun(@times, bsxfun(@times, K, u), v');
    ot_cost = sum(P(:) .* cost_matrix(:));
    updateConverged = isfinite(finalUpdateResidual) && ...
        finalUpdateResidual <= tol;

    info = struct();
    info.Iterations = double(iterations);
    info.UpdateConverged = logical(updateConverged);
    info.MarginalConverged = logical(marginalConverged);
    info.Converged = logical(marginalConverged);
    info.FinalUpdateResidual = double(finalUpdateResidual);
    info.RowMarginalResidual = double(rowResidual);
    info.ColumnMarginalResidual = double(columnResidual);
    info.MarginalResidual = double(marginalResidual);
end
