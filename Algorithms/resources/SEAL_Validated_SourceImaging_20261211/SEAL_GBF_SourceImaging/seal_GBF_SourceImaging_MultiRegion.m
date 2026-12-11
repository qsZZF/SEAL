function [Source, Param] = seal_GBF_SourceImaging_MultiRegion(Data, regionModels, varargin)
%SEAL_GBF_SOURCEIMAGING_MULTIREGION Multi-region cortical/subcortical GBF ESI.
%
%   [Source, Param] = seal_GBF_SourceImaging_MultiRegion(Data, regionModels, ...)
%
%   Implements the separated formulation from Supplementary Note 7:
%       x = [A1 A2 ... AD] * [theta1; theta2; ...; thetaD]
%       y = K * x + e
%   where each anatomical region has its own source nodes, GBF basis and
%   beta value, but all regions are concatenated only in the forward model.
%
%   regionModels is a struct array with fields:
%       .K           [nChan x nSource_r]
%       .Basis       [nSource_r x nBasis_r]
%       .Eigenvalues [nBasis_r x 1]
%       .Beta        scalar or [nBasis_r x 1]
%       .Name        optional string, e.g. 'CTX', 'HPC'
%
%   Output Source is the concatenated source estimate in the same order as
%   regionModels. Region-wise estimates are also returned in Param.Region(r).

p = inputParser;
p.CaseSensitive = false;
addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'regionModels', @(x) isstruct(x) && numel(x) >= 1);
addParameter(p, 'NoiseCovariance', [], @(x) isempty(x) || isnumeric(x));
addParameter(p, 'PriorType', 'log', @(x) ischar(x) || isstring(x));
addParameter(p, 'LambdaEps', 1e-6, @(x) isscalar(x) && x > 0);
addParameter(p, 'Ridge', 1e-8, @(x) isscalar(x) && x > 0);
addParameter(p, 'UseWoodbury', true, @(x) islogical(x) || ismember(x,[0,1]));
addParameter(p, 'Verbose', true, @(x) islogical(x) || ismember(x,[0,1]));
parse(p, Data, regionModels, varargin{:});
opt = p.Results;

Y = double(Data);
nChan = size(Y,1);
R = numel(regionModels);

K_all = [];
A_block = [];
mu_all = [];
beta_all = [];
source_offsets = zeros(R,2);
basis_offsets = zeros(R,2);
source_start = 1;
basis_start = 1;

for r = 1:R
    reg = regionModels(r);
    require_field(reg, 'K', r);
    require_field(reg, 'Basis', r);
    require_field(reg, 'Eigenvalues', r);
    Kreg = double(reg.K);
    Areg = double(reg.Basis);
    mureg = double(reg.Eigenvalues(:));
    if size(Kreg,1) ~= nChan
        error('regionModels(%d).K has wrong number of channels.', r);
    end
    if size(Kreg,2) ~= size(Areg,1)
        error('regionModels(%d): size(K,2) must match size(Basis,1).', r);
    end
    if numel(mureg) ~= size(Areg,2)
        error('regionModels(%d): eigenvalue length must match basis columns.', r);
    end
    if isfield(reg, 'Beta') && ~isempty(reg.Beta)
        b = reg.Beta;
    else
        b = 1;
    end
    if isscalar(b)
        b = repmat(double(b), size(Areg,2), 1);
    else
        b = double(b(:));
        if numel(b) ~= size(Areg,2)
            error('regionModels(%d).Beta must be scalar or length nBasis.', r);
        end
    end

    K_all = [K_all, Kreg]; %#ok<AGROW>
    A_block = blkdiag_sparse(A_block, sparse(Areg));
    mu_all = [mu_all; mureg]; %#ok<AGROW>
    beta_all = [beta_all; b]; %#ok<AGROW>

    source_offsets(r,:) = [source_start, source_start + size(Areg,1) - 1];
    basis_offsets(r,:) = [basis_start, basis_start + size(Areg,2) - 1];
    source_start = source_start + size(Areg,1);
    basis_start = basis_start + size(Areg,2);
end

[Source, baseParam] = seal_GBF_SourceImaging(Y, K_all, A_block, mu_all, ...
    'Beta', beta_all, ...
    'NoiseCovariance', opt.NoiseCovariance, ...
    'PriorType', opt.PriorType, ...
    'LambdaEps', opt.LambdaEps, ...
    'Ridge', opt.Ridge, ...
    'UseWoodbury', opt.UseWoodbury, ...
    'Verbose', opt.Verbose);

Param = baseParam;
Param.Method = 'SEAL-GBF-MAP-MultiRegion';
Param.Region = struct([]);
for r = 1:R
    sidx = source_offsets(r,1):source_offsets(r,2);
    bidx = basis_offsets(r,1):basis_offsets(r,2);
    if isfield(regionModels(r), 'Name')
        nm = regionModels(r).Name;
    else
        nm = sprintf('Region%d', r);
    end
    Param.Region(r).Name = nm;
    Param.Region(r).Source = Source(sidx,:);
    Param.Region(r).Theta = Param.Theta(bidx,:);
    Param.Region(r).Eigenvalues = mu_all(bidx);
    Param.Region(r).Beta = beta_all(bidx);
    Param.Region(r).SourceIndex = sidx;
    Param.Region(r).BasisIndex = bidx;
end
Param.RegionModels = regionModels;
Param.SourceOffsets = source_offsets;
Param.BasisOffsets = basis_offsets;
end

%% ------------------------------------------------------------------------
function require_field(s, f, idx)
if ~isfield(s, f) || isempty(s.(f))
    error('regionModels(%d) requires field %s.', idx, f);
end
end

function B = blkdiag_sparse(A, C)
if isempty(A)
    B = sparse(C);
else
    B = blkdiag(sparse(A), sparse(C));
end
end
