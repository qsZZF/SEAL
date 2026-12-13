function dst_val = calculate_emd_sinkhorn(dist1, dist2, cost_matrix, lambda, max_iter, tol)
% calculate_emd_sinkhorn: calculate sinkhorn distance
%
% input:
%   dist1 (Nx1 double)
%   dist2 (Nx1 double)
%   cost_matrix (NxN double): cost matrix
%   lambda: double, The parameter of entropic regularization. Small gamma (~0.01)
%                       is closer to EMD but less stable. Larger gamma
%                       (~1) is more stable but a looser approximation.
%   max_iter (int): Maximum number of iterations. Default is 1000.
%   tol (double):   Convergence tolerance. Default is 1e-5.
% output:
%   dst_val (double): distance values
    if abs(sum(dist1) - 1) > 1e-6 || abs(sum(dist2) - 1) > 1e-6
        warning('the sum of distribution not equal to 1');
        dist1 = dist1/sum(dist1);
        dist2 = dist2/sum(dist2);
    end
    dist1 = dist1(:);
    dist2 = dist2(:);
    if nargin<4 || isempty(lambda)
       lambda =  1;
    end
    if nargin<5 || isempty(max_iter)
       max_iter =  500;
    end
    if nargin<6 || isempty(tol)
       tol =  1e-5;
    end
    N = length(dist1);
    if length(dist2) ~= N
        error('calculate_emd_sinkhorn:DistributionSizeMismatch', ...
            'dist1 and dist2 must have the same length.');
    end
    if ~isequal(size(cost_matrix), [N, N])
        error('calculate_emd_sinkhorn:CostMatrixSizeMismatch', ...
            'cost_matrix must be an N-by-N matrix matching the distributions.');
    end
    if N <= 200
        % if dimension is low, then calculate EMD with linear program
       dst_val = emd_lin(dist1, dist2, cost_matrix);
       return;
    end
    % For large problems, use the debiased Sinkhorn divergence rather than
    % the raw entropic OT cost so that identical distributions map to zero.
    ot12 = sinkhorn_ot_cost(dist1, dist2, cost_matrix, lambda, max_iter, tol);
    ot11 = sinkhorn_ot_cost(dist1, dist1, cost_matrix, lambda, max_iter, tol);
    ot22 = sinkhorn_ot_cost(dist2, dist2, cost_matrix, lambda, max_iter, tol);
    dst_val = max(ot12 - 0.5 * (ot11 + ot22), 0);

end

function dst_val = emd_lin(dist1, dist2, cost_matrix)
% solve EMD using linear program
    N = length(dist1);
 c = cost_matrix(:);

    Aeq = zeros(2 * N, N * N);
    for i = 1:N
        %  sum(F(i,:)) = dist1(i)
        indices = (0:N-1)*N + i;
        Aeq(i, indices) = 1;

        % sum(F(:,j)) = dist2(j)
        indices = (i-1)*N + (1:N);
        Aeq(N + i, indices) = 1;
    end

    beq = [dist1; dist2];

    lb = zeros(N * N, 1);

    options = optimoptions('linprog', 'Display', 'none');

    % [f_sol, emd_val] = linprog(f, A, b, Aeq, beq, lb, ub, options)
    [~, dst_val, exitflag] = linprog(c, [], [], Aeq, beq, lb, [], options);
    if exitflag <= 0
        error('calculate_emd_sinkhorn:LinprogFailed', ...
            'linprog failed to solve the exact transport problem.');
    end



end

function ot_cost = sinkhorn_ot_cost(dist1, dist2, cost_matrix, lambda, max_iter, tol)
    K = exp(-cost_matrix / lambda);
    v = ones(size(dist2));
    u = ones(size(dist1));

    for i = 1:max_iter
        u_new = dist1 ./ (K * v);
        u_new(~isfinite(u_new)) = 0;

        v_new = dist2 ./ (K' * u_new);
        v_new(~isfinite(v_new)) = 0;

        if norm(v_new - v, 1) < tol && norm(u_new - u, 1) < tol
            u = u_new;
            v = v_new;
            break;
        end

        u = u_new;
        v = v_new;
    end

    P = diag(u) * K * diag(v);
    ot_cost = sum(P .* cost_matrix, 'all');
end
