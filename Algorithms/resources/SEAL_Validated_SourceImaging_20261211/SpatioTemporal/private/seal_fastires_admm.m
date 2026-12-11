function [state,x,info] = seal_fastires_admm(state,V,sourcePenalty,edgePenalty,solveMetric,project,maxSteps,tolerance,adaptPenalty)
%SEAL_FASTIRES_ADMM Solve one fixed-weight problem with two ADMM blocks.
% The coefficient block includes the noise constraint. The other block is
% the joint soft threshold of copies of x and V*x. The state is z+u, the
% argument of this proximal operator, so warm starts and acceleration do
% not change the subproblem or the feasible coefficient update.

n = size(sourcePenalty,1);
point = state.point;
rho = state.penalty;
relaxation = 1.6;
historyLength = 8;
points = zeros(numel(point),historyLength);
differences = points;
historyCount = 0;
fallback = [];
info = struct('converged',false,'iterations',0,'primalRatio',inf,'dualRatio',inf, ...
    'penaltyUpdates',0,'accelerations',0);

for step = 1:maxSteps
    info.iterations = step;
    [z,edge] = shrink(point,sourcePenalty,edgePenalty,rho,n);
    u = point(1:n,:) - z;
    edgeU = point(n+1:end,:) - edge;
    rhs = z-u + V'*(edge-edgeU);
    try
        candidate = project(solveMetric(rhs));
    catch failure
        % Extrapolation is optional. Keep the last valid ADMM state if it
        % leaves the range the safeguarded projection can resolve.
        if isempty(fallback) || ~any(strcmp(failure.identifier,{'seal_FASTIRES:ProjectionNotConverged','seal_FASTIRES:NonfiniteProjection'}))
            rethrow(failure);
        end
        point = fallback;
        fallback = [];
        continue;
    end
    edges = V*candidate;
    next = [relaxation*candidate+(1-relaxation)*z+u; ...
            relaxation*edges+(1-relaxation)*edge+edgeU];
    fixedPointResidual = next - point;
    residualNorm = norm(fixedPointResidual,'fro');
    if ~isempty(fallback)
        if ~(residualNorm <= fallbackResidual)
            point = fallback;
            fallback = [];
            continue;
        end
        info.accelerations = info.accelerations+1;
        fallback = [];
    end

    x = candidate;
    [zNext,edgeNext] = shrink(next,sourcePenalty,edgePenalty,rho,n);
    sourceMultiplier = rho*(next(1:n,:)-zNext);
    edgeMultiplier = rho*(next(n+1:end,:)-edgeNext);
    edgeGradient = V'*edgeMultiplier;
    % H*(midpoint-x) is the projection normal. Reconstruct it from the
    % sparse metric equation rather than multiplying by the leadfield again.
    normal = rho*(rhs-x-V'*edges);
    % Check real consensus and stationarity of the feasible x using the
    % updated multipliers, also when over-relaxation is active.
    info.primalRatio = max(consensusRatio(x,zNext,tolerance),consensusRatio(edges,edgeNext,tolerance));
    scale = max([norm(sourceMultiplier,'fro'),norm(edgeGradient,'fro'),norm(normal,'fro')]);
    dualThreshold = sqrt(numel(x))*1e-8 + tolerance*scale;
    info.dualRatio = norm(sourceMultiplier+edgeGradient+normal,'fro')/dualThreshold;
    info.sourceCopy = zNext;
    info.edgeCopy = edgeNext;
    state.point = next;
    state.penalty = rho;
    info.converged = max(info.primalRatio,info.dualRatio)<=1;
    if info.converged || step==maxSteps
        break;
    end

    point = next;
    if adaptPenalty && mod(step,10)==0
        ratio = max(info.primalRatio,eps)/max(info.dualRatio,eps);
        if ratio>4 || ratio<.25
            % Keep unscaled multipliers fixed when changing rho.
            nextRho = min(1e8,max(1e-8,rho*min(2,max(.5,sqrt(ratio)))));
            if nextRho~=rho
                rho = nextRho;
                point = [zNext+sourceMultiplier/rho;edgeNext+edgeMultiplier/rho];
                state.point = point;
                state.penalty = rho;
                historyCount = 0;
                info.penaltyUpdates = info.penaltyUpdates+1;
                continue;
            end
        end
    end

    % Restart Anderson history after a trial or penalty change. A trial
    % costs one of the same allowed projections and must reduce the actual
    % fixed-point residual before it can update any reported iterate.
    historyCount = historyCount+1;
    points(:,historyCount) = next(:);
    differences(:,historyCount) = fixedPointResidual(:);
    if historyCount==historyLength
        gram = differences'*differences;
        ridge = max(1e-8*trace(gram),realmin);
        blend = (gram+ridge*eye(historyLength))\ones(historyLength,1);
        blend = blend/sum(blend);
        if norm(blend,1)<50
            fallback = next;
            fallbackResidual = residualNorm;
            point = reshape(points*blend,size(point));
        end
        historyCount = 0;
    end
end
end

function [source,edges] = shrink(point,sourcePenalty,edgePenalty,rho,n)
sourceInput = point(1:n,:);
edgeInput = point(n+1:end,:);
source = sign(sourceInput).*max(abs(sourceInput)-sourcePenalty/rho,0);
edges = sign(edgeInput).*max(abs(edgeInput)-edgePenalty/rho,0);
end

function ratio = consensusRatio(x,z,tolerance)
threshold = sqrt(numel(x))*1e-8 + tolerance*max(norm(x,'fro'),norm(z,'fro'));
ratio = norm(x-z,'fro')/max(threshold,realmin);
end
