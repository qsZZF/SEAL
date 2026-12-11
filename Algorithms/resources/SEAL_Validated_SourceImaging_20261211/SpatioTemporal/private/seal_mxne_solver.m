function [source,active,objectives] = seal_mxne_solver(data,gain,alpha,orientations,max_iter,tol,dgap_freq)
% MNE expands the convex working set by ten locations, preserving warm starts.
n_components=size(gain,2);n_locations=n_components/orientations;
if n_locations<=10
    [source,active,objectives,converged]=local_mxne_bcd_solver( ...
        data,gain,alpha,orientations,max_iter,tol,dgap_freq,[]);
else
    active=false(n_components,1);initial=[];best_dual=-Inf;objectives=[];
    scores=local_groups_norm2(gain'*data,orientations,n_locations);
    [~,order]=sort(scores);
    groups=false(n_locations,1);groups(order(end-9:end))=true;
    active=active|repelem(groups,orientations);
    converged=false;
    for iteration=1:max_iter
        selected=find(active);
        [source,local_active]=local_mxne_bcd_solver(data,gain(:,active),alpha, ...
            orientations,max_iter,tol,dgap_freq,initial);
        active=false(n_components,1);active(selected(local_active))=true;
        full_source=zeros(n_components,size(data,2));full_source(active,:)=source;
        [~,primal,dual]=local_dgap_l21(data,gain,full_source,alpha,orientations);
        best_dual=max(best_dual,dual);objectives(end+1)=primal; %#ok<AGROW>
        if primal-best_dual<tol || ~any(data(:))
            converged=true;
            break;
        end
        if iteration<max_iter
            old_selected=find(active);
            residual=data-gain(:,active)*source;
            scores=local_groups_norm2(gain'*residual,orientations,n_locations);
            [~,order]=sort(scores);
            groups=false(n_locations,1);groups(order(end-9:end))=true;
            active=active|repelem(groups,orientations);
            selected=find(active);
            [~,indices]=ismember(old_selected,selected);
            initial=zeros(numel(selected),size(data,2));initial(indices,:)=source;
        end
    end
end
if ~converged
    warning('seal_MxNE:BCDSolverMaxIter','BCD solver reached max iterations.');
end
end

function [X_solved_active, active_set_mask, E_path, converged] = local_mxne_bcd_solver(...
    M_data, G_solver, alpha_penalty_val, O_orient, max_iter, tol, dgap_freq, initial)
% Solves L1/L2 MxNE using Block Coordinate Descent.

    [~, Nt_proc] = size(M_data);
    [~, Ns_proc] = size(G_solver);
    N_pos_proc = Ns_proc / O_orient;

    if isempty(initial)
        X = zeros(Ns_proc, Nt_proc);
        R = M_data;
    else
        X = initial;
        R = M_data-G_solver*X;
    end
    active_set_mask = false(Ns_proc, 1);

    E_path = [];
    highest_d_obj = -Inf;
    converged = false;
    if ~any(M_data(:))
        X_solved_active = X(active_set_mask,:);
        E_path = 0;
        converged = true;
        return;
    end
    % MNE BCD uses five-step Anderson extrapolation, accepted only if primal decreases.
    history = zeros(Ns_proc,Nt_proc,6);

    % Calculate Lipschitz constants (lc) for each source position block
    lc = zeros(N_pos_proc, 1);
    if O_orient == 1
        lc = sum(G_solver.^2, 1)';
    else
        for j_pos = 1:N_pos_proc
            idx = (j_pos-1)*O_orient + (1:O_orient);
            G_j_block = G_solver(:, idx);
            lc(j_pos) = norm(G_j_block' * G_j_block, 2);
%             lc(j_pos) = norm(G_solver(:, idx), 'fro')^2;
        end
    end
    lc(lc < eps) = eps;
    alpha_scaled_per_block = alpha_penalty_val ./ lc;

    fprintf('  BCD Solver: MaxIter=%d, Tol=%.1e, Nsources_proc=%d, Npos_proc=%d\n', max_iter, tol, Ns_proc, N_pos_proc);

    for iter_bcd = 1:max_iter
        for j_pos = 1:N_pos_proc
            idx_block = (j_pos-1)*O_orient + (1:O_orient);
            G_j = G_solver(:, idx_block);
            X_j_current = X(idx_block, :);

            % Gradient step
            X_j_unthres = X_j_current + (1/lc(j_pos)) * (G_j' * R);
            group_norm_L2F = norm(X_j_unthres, 'fro');

            % Soft Thresholding
            if group_norm_L2F <= alpha_scaled_per_block(j_pos)
                X_j_new = zeros(O_orient, Nt_proc);
                active_set_mask(idx_block) = false;
            else
                shrink_factor = 1 - alpha_scaled_per_block(j_pos) / group_norm_L2F;
                X_j_new = X_j_unthres * shrink_factor;
                active_set_mask(idx_block) = true;
            end

            if any(X_j_new(:) ~= X_j_current(:))
                R = R - G_j * (X_j_new - X_j_current);
            end

            X(idx_block, :) = X_j_new;
        end

        % --- Convergence Check via True Duality Gap ---
        if mod(iter_bcd, dgap_freq) == 0 || iter_bcd == max_iter
            [~, p_obj, d_obj] = local_dgap_l21(M_data, G_solver, X, alpha_penalty_val, O_orient);

            E_path(end+1) = p_obj;
            highest_d_obj = max(highest_d_obj, d_obj);
            gap = p_obj - highest_d_obj;
            fprintf('    BCD Iter %4d: Pobj=%.4e, DGap=%.2e (Tol=%.1e), Nactive_locs=%d\n', ...
                iter_bcd, p_obj, gap, tol, sum(any(reshape(active_set_mask,O_orient,[]),1)));
            if gap < tol
                converged = true;
                break;
            end
        end
        history(:,:,mod(iter_bcd-1,6)+1) = X;
        if mod(iter_bcd,6) == 0
            differences = reshape(diff(history,1,3),[],5)';
            [U,S,~] = svd(differences*differences','econ');
            singular = diag(S);
            if all(isfinite(singular)) && singular(end) > 1e-6*singular(1)
                z = U*((U'*ones(5,1))./singular);
                coefficients = z/sum(z);
                candidate = sum(bsxfun(@times,history(:,:,1:5),reshape(coefficients,1,1,5)),3);
                candidate_primal = local_primal_l21(M_data,G_solver,candidate,alpha_penalty_val,O_orient);
                current_primal = local_primal_l21(M_data,G_solver,X,alpha_penalty_val,O_orient);
                if candidate_primal < current_primal
                    X = candidate;
                    active_set_mask = repelem(local_groups_norm2(X,O_orient,N_pos_proc)~=0,O_orient);
                    R = M_data-G_solver*X;
                end
            end
        end
    end

    X_solved_active = X(active_set_mask, :);
end


function [gap, p_obj, d_obj] = local_dgap_l21(M_data, G_full, X_full, alpha_val, nd)
% Computes the rigorous Duality Gap for the L1/L2 mixed-norm across the FULL leadfield.

    [p_obj,R,GX] = local_primal_l21(M_data,G_full,X_full,alpha_val,nd);
    nR2 = sum(R(:).^2);

    % --- Dual Objective ---
    Gt_R = G_full' * R;

    % Vectorized L2,inf norm of G^T R
    if nd > 1
        Gt_R_tensor = reshape(Gt_R, nd, [], size(Gt_R, 2));
        dual_norms = sqrt(sum(sum(Gt_R_tensor.^2, 1), 3));
        dual_norm_l2inf = max(dual_norms);
    else
        dual_norm_l2inf = max(sqrt(sum(Gt_R.^2, 2)));
    end

    % Safe scaling to enforce dual feasibility
    scaling = min(alpha_val / max(dual_norm_l2inf, eps), 1.0);

    % Dual Objective Evaluation
    % Derived from: <Y, scaling*R> - 0.5 * scaling^2 * ||R||^2
    d_obj = (scaling - 0.5 * (scaling^2)) * nR2 + scaling * sum(sum(R .* GX));

    gap = p_obj - d_obj;
    if isnan(gap) && ~isnan(p_obj), gap = p_obj; end
end

function [objective,residual,prediction] = local_primal_l21(data,gain,source,alpha,orientations)
prediction = gain*source;
residual = data-prediction;
groups = reshape(source,orientations,[],size(source,2));
penalty = sum(sqrt(sum(sum(groups.^2,1),3)));
objective = 0.5*sum(residual(:).^2)+alpha*penalty;
end

function group_L2_norms_sq_val = local_groups_norm2(A_matrix, n_orient_val, n_positions_val)
% Compute squared L2 norms of groups (Frobenius norm for each block over time)
% A_matrix is (n_positions_val*n_orient_val) x Ntime
% Output is n_positions_val x 1
    group_L2_norms_sq_val = zeros(n_positions_val, 1);
    for i_pos = 1:n_positions_val
        idx_block = (i_pos-1)*n_orient_val + (1:n_orient_val);
        block_A = A_matrix(idx_block, :); % n_orient_val x Ntime
        group_L2_norms_sq_val(i_pos) = sum(block_A(:).^2); % Squared Frobenius norm of block
    end
end

