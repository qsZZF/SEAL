function row = seal_mc_evaluate_estimate(row, estimate, trueSource, activeIndices, seedVertices, cortex, cfg)
%SEAL_MC_EVALUATE_ESTIMATE Score one fixed-orientation source map.
% MeanDLE compares peaks with source seeds. SD uses squared-amplitude
% weights and distance to the whole active support. Both are in mm.
% PR_AUC is the exact average precision. Temporal scores use a common
% least-squares scale factor. Undefined and unrequested scores stay NaN.
if isfield(cfg,'paths') && (~strcmpi(which('seal_evaluate_spatial_metrics'), ...
        fullfile(cfg.paths.sealRoot,'Validation','Metrics','seal_evaluate_spatial_metrics.m')) || ...
        ~strcmpi(which('calculate_emd_sinkhorn'), ...
        fullfile(cfg.paths.sealRoot,'Validation','Metrics','calculate_emd_sinkhorn.m')))
    paths = seal_mc_setup(cfg,'evaluation'); %#ok<NASGU>
end

validateattributes(trueSource,{'numeric'},{'2d','nonempty','real','finite'});
validateattributes(estimate,{'numeric'},{'real','finite','size',size(trueSource)});
n = size(trueSource,1);
validateattributes(cortex.Vertices,{'numeric'},{'real','finite','size',[n 3]});
active = indices(activeIndices,n);
seeds = indices(seedVertices,n);
if ~all(ismember(seeds,active))
    error('seal_mc:InvalidSeed','Every source seed must belong to the active support.');
end
m = getOption(cfg,'metrics',struct());
spatial = ["PR_AUC","ROC_AUC","SD","F1","Precision","Recall","APrime"];
temporal = ["MSE","CorrAll","CorrROI","CorrAvg"];
fields = string(seal_mc_metric_names());
requested = string(getOption(m,'metricsToCompute',fields));
requested(strcmpi(requested,"DLE")) = "MeanDLE";
unknown = ~ismember(lower(requested),lower(fields));
if any(unknown(:))
    error('seal_mc:UnknownMetric','Unknown metric %s.',requested(find(unknown,1)));
end
requested(startsWith(requested,"EMD_",'IgnoreCase',true)) = "EMD";
wanted = @(names) ismember(lower(names),lower(requested));
for name = fields
    row.(name) = NaN;
end

% Scale before squaring. Small physical units must not trigger absolute eps tests.
x = full(double(estimate));
y = full(double(trueSource));
gain = max(abs(x(:)));
amplitude = max(abs(y(:)));
if amplitude == 0
    error('seal_mc:EmptyTruth','Cannot evaluate an empty true source.');
end
y = y/amplitude;
if gain > 0, x = x/gain; end
power = sum(x.^2,2);
peak = max(power);
if gain > 0, power = power/peak; end
scale = getOption(cortex,'CoordinateScaleToMm',[]);
if isempty(scale)
    scale = 1;
    if max(abs(cortex.Vertices(:))) < 10, scale = 1000; end
end
validateattributes(scale,{'numeric'},{'scalar','finite','positive'});
distance = getOption(m,'distanceType','euclidean');
if strcmpi(distance,'geodesic') && any(wanted(["SD","MeanDLE","DLEEvaluatedSourceCount"])) && ...
        isempty(getOption(cortex,'GeodesicDistanceMatrix',[])) && isempty(getOption(cortex,'VertConn',[]))
    error('seal_mc:MissingGeometry','Geodesic scoring requires distances or vertex connectivity.');
end
threshold = getOption(m,'thresholdBinary',.1);
if isnumeric(threshold) && threshold >= 1 && gain > 0
    % The SEAL helper interprets values >=1 as absolute power thresholds.
    threshold = threshold/(gain^2*peak);
end
metrics = spatial(wanted(spatial));
if wanted("AveragePrecision") && ~wanted("PR_AUC"), metrics(end+1) = "PR_AUC"; end
if any(wanted(["MeanDLE","DLEEvaluatedSourceCount"]))
    row.DLEEvaluatedSourceCount = 0;
    if gain > 0
        % The helper partitions by its second argument, not the seed argument.
        loc = seal_evaluate_spatial_metrics(power,seeds,seeds,cortex, ...
            'DistanceType',distance,'MetricsToCompute',{'DLE'});
        row.DLEEvaluatedSourceCount = nnz(isfinite(loc.DLE_Values));
        if ~isfinite(loc.MeanDLE)
            error('seal_mc:UndefinedDLE','No finite seed-to-peak distance.');
        end
        if wanted("MeanDLE"), row.MeanDLE = scale*loc.MeanDLE; end
    end
end

if gain == 0
    % A silent estimate has no peak, correlation, dispersion or transport mass.
    for name = metrics
        switch name
            case "PR_AUC", row.PR_AUC = numel(active)/n;
            case {"ROC_AUC","APrime"}, row.(name) = .5;
            case {"F1","Recall"}, row.(name) = 0;
        end
    end
elseif ~isempty(metrics)
    % The auxiliary sampled ROC is unused. Disable random negative sampling.
    scores = seal_evaluate_spatial_metrics(power,active,seeds,cortex, ...
        'DistanceType',distance,'ThresholdBinary',threshold,'MetricsToCompute',cellstr(metrics), ...
        'RepsROC',1,'OrderROC',0,'NumStepsROC',2);
    for name = metrics
        if ~isfinite(scores.(name)) && ~(name=="ROC_AUC" && numel(active)==n)
            error('seal_mc:UndefinedMetric','Nonfinite %s from SEAL.',name);
        end
        row.(name) = scores.(name);
    end
    row.SD = scale*row.SD;
end
if wanted("AveragePrecision"), row.AveragePrecision = row.PR_AUC; end
if ~wanted("PR_AUC"), row.PR_AUC = NaN; end
if wanted("TopTrueAreaDice")
    row.TopTrueAreaDice = areaDice(power,active,cortex);
end
if any(wanted(temporal))
    if gain > 0, x = x*((x(:)'*y(:))/(x(:)'*x(:))); end
    if wanted("MSE"), row.MSE = mean((x(:)-y(:)).^2)*amplitude^2; end
    if wanted("CorrAll"), row.CorrAll = correlation(x(:)',y(:)'); end
    if wanted("CorrROI")
        row.CorrROI = correlation(reshape(x(active,:),1,[]),reshape(y(active,:),1,[]));
    end
    if wanted("CorrAvg"), row.CorrAvg = mean(correlation(x(active,:),y(active,:)),'omitnan'); end
end
emd = getOption(m,'emd',struct());
if wanted("EMD") && getOption(emd,'enabled',true) && gain > 0
    row = transport(row,power,sum(y.^2,2),active,cortex,scale,emd);
end
end

function idx = indices(idx,n)
if iscell(idx)
    idx = cellfun(@(i) i(:),idx(:),'UniformOutput',false);
    idx = vertcat(idx{:});
end
validateattributes(idx,{'numeric'},{'vector','nonempty','integer','positive','<=',n});
idx = unique(idx(:));
end

function r = correlation(x,y)
x = x-mean(x,2);
y = y-mean(y,2);
r = sum(x.*y,2)./(vecnorm(x,2,2).*vecnorm(y,2,2));
end

function dice = areaDice(power,active,cortex)
dice = 0;
if ~any(power), return; end
area = getOption(cortex,'VertexArea',getOption(cortex,'VertArea',[]));
if isempty(area) && isfield(cortex,'Faces')
    f = cortex.Faces;
    v = cortex.Vertices;
    a = vecnorm(cross(v(f(:,2),:)-v(f(:,1),:),v(f(:,3),:)-v(f(:,1),:),2),2,2)/6;
    area = accumarray(f(:),repmat(a,3,1),[numel(power) 1]);
elseif isempty(area)
    area = ones(size(power));
end
area = double(area(:));
validateattributes(area,{'numeric'},{'numel',numel(power),'finite','positive'});
[~,order] = sort(power,'descend');
target = sum(area(active));
count = find(cumsum(area(order))>=target-numel(active)*eps(target),1);
if isempty(count), count = numel(order); end
selected = order(1:count);
dice = 2*sum(area(intersect(selected,active)))/(sum(area(selected))+target);
end

function row = transport(row,estimated,truth,active,cortex,scale,opts)
limit = getOption(opts,'maxSupportSize',512);
validateattributes(limit,{'numeric'},{'scalar','integer','>=',2});
[~,a] = sort(truth(active),'descend');
[~,b] = sort(estimated,'descend');
support = unique([active(a);b],'stable');
support = support(1:min(limit,numel(support)));
if ~any(estimated(support)), support(end) = b(1); end
row.EMD_support_size = numel(support);
row.EMD_true_mass = sum(truth(support))/sum(truth);
row.EMD_estimated_mass = sum(estimated(support))/sum(estimated);
p = truth(support)/sum(truth(support));
q = estimated(support)/sum(estimated(support));
vertices = double(cortex.Vertices(support,:));
cost = getOption(opts,'costFunction','euclidean');
unit = validatestring(getOption(opts,'distanceUnit','mm'),{'m','mm'});
factor = 1;
if strcmp(unit,'m'), factor = 1000; end
if isa(cost,'function_handle')
    args = {vertices,support,cortex,opts};
    k = nargin(cost);
    if k < 0, k = 4; end
    C = cost(args{1:k});
    validateattributes(C,{'numeric'},{'size',[numel(p) numel(p)],'real','finite','nonnegative'});
    if ~issymmetric(C) || any(diag(C))
        error('seal_mc:InvalidCost','The EMD cost must be symmetric with zero diagonal.');
    end
else
    v = (vertices-vertices(1,:))*(scale/factor);
    s = sum(v.^2,2);
    C = max(s+s'-2*(v*v'),0);
    C(1:numel(p)+1:end) = 0;
    switch lower(string(cost))
        case {"euclidean","distance","dist"}, C = sqrt(C);
        case {"euclidean_squared","squared_euclidean","sqeuclidean"}, factor = factor^2;
        otherwise, error('seal_mc:InvalidCost','Unknown EMD cost %s.',cost);
    end
end
lambda = getOption(opts,'lambda',1);
iterations = getOption(opts,'maxIterations',500);
tol = getOption(opts,'tolerance',1e-5);
validateattributes(lambda,{'numeric'},{'scalar','finite','positive'});
validateattributes(iterations,{'numeric'},{'scalar','integer','positive'});
validateattributes(tol,{'numeric'},{'scalar','finite','positive'});
if isequal(p,q)
    row.EMD = 0;
else
    row.EMD = factor*calculate_emd_sinkhorn(p,q,double(C),lambda,iterations,tol);
    validateattributes(row.EMD,{'numeric'},{'scalar','real','finite','nonnegative'});
end
end

function result = getOption(opts,name,fallback)
if isfield(opts,name), result = opts.(name); else, result = fallback; end
end
