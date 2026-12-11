function [Phi, mu, MeshInfo] = seal_GBF_BuildSurfaceBasis(vertices, faces, nModes, varargin)
%SEAL_GBF_BUILDSURFACEBASIS Compute cortical surface GBFs from a triangular mesh.
%
%   [Phi, mu, MeshInfo] = seal_GBF_BuildSurfaceBasis(vertices, faces, nModes, ...)
%
%   Solves the discrete Laplace-Beltrami generalized eigenproblem on a
%   triangular cortical surface using cotangent stiffness and lumped mass:
%       L * phi = mu * M * phi
%
%   Inputs
%   ------
%   vertices : [nVertex x 3] coordinates.
%   faces    : [nFace x 3] 1-based triangle indices.
%   nModes   : number of eigenmodes to return.
%
%   Options
%   -------
%   'SkipFirstConstant' : remove the first constant eigenmode. Default: true.
%   'NormalizeMass'    : mass-normalize eigenvectors. Default: true.
%   'MassType'         : 'lumped' or 'consistent'. Default: 'lumped'.
%   'ClipNegativeCotangents' : clip negative cotangent weights. Default: true.
%   'Ridge'            : numerical ridge. Default: 1e-8.
%   'Verbose'          : print diagnostics. Default: true.

p = inputParser;
p.CaseSensitive = false;
addRequired(p, 'vertices', @(x) isnumeric(x) && size(x,2)==3);
addRequired(p, 'faces', @(x) isnumeric(x) && size(x,2)==3);
addRequired(p, 'nModes', @(x) isscalar(x) && x > 0);
addParameter(p, 'SkipFirstConstant', true, @(x) islogical(x) || ismember(x,[0,1]));
addParameter(p, 'NormalizeMass', true, @(x) islogical(x) || ismember(x,[0,1]));
addParameter(p, 'MassType', 'lumped', ...
    @(x) any(strcmpi(x, {'lumped', 'consistent'})));
addParameter(p, 'ClipNegativeCotangents', true, ...
    @(x) islogical(x) || ismember(x, [0, 1]));
addParameter(p, 'Ridge', 1e-8, @(x) isscalar(x) && x > 0);
addParameter(p, 'Verbose', true, @(x) islogical(x) || ismember(x,[0,1]));
parse(p, vertices, faces, nModes, varargin{:});
opt = p.Results;

V = double(vertices);
F = double(faces);
nV = size(V,1);
if min(F(:)) < 1 || max(F(:)) > nV
    error('faces contain invalid vertex indices.');
end

[L, M] = local_cotangent_laplacian(V, F, opt.Ridge, ...
    opt.MassType, opt.ClipNegativeCotangents);

nAsk = min(nV, nModes + double(opt.SkipFirstConstant));
try
    eigopt = struct('issym', true, 'isreal', true, 'disp', 0);
    [E,D] = eigs(L, M, nAsk, 'smallestabs', eigopt);
catch
    warning('eigs failed; falling back to full eig. This may be slow.');
    [E,D] = eig(full(L), full(M));
end

[d,ord] = sort(real(diag(D)), 'ascend');
E = real(E(:,ord));
if opt.SkipFirstConstant && numel(d) > 1
    E = E(:,2:min(nModes+1,size(E,2)));
    d = d(2:min(nModes+1,numel(d)));
else
    E = E(:,1:min(nModes,size(E,2)));
    d = d(1:min(nModes,numel(d)));
end

% Mass-normalization.
if opt.NormalizeMass
    for k = 1:size(E,2)
        nk = sqrt(max(E(:,k)' * M * E(:,k), eps));
        E(:,k) = E(:,k) / nk;
    end
end

Phi = E;
mu = max(real(d(:)), 0);

MeshInfo = struct();
MeshInfo.Stiffness = L;
MeshInfo.Mass = M;
MeshInfo.Vertices = V;
MeshInfo.Faces = F;
MeshInfo.NumModes = size(Phi,2);
MeshInfo.SkipFirstConstant = logical(opt.SkipFirstConstant);
MeshInfo.MassType = char(lower(string(opt.MassType)));
MeshInfo.ClipNegativeCotangents = logical(opt.ClipNegativeCotangents);

if opt.Verbose
    fprintf('SEAL-GBF surface basis: nVertex=%d, nFace=%d, nModes=%d, mu=[%.3g %.3g]\n', ...
        nV, size(F,1), size(Phi,2), min(mu), max(mu));
end
end

%% ------------------------------------------------------------------------
function [L, M] = local_cotangent_laplacian(V, F, ridge, massType, clipNegative)
nV = size(V,1);
i1 = F(:,1); i2 = F(:,2); i3 = F(:,3);
v1 = V(i1,:); v2 = V(i2,:); v3 = V(i3,:);

% Cotangents opposite each edge.
cot1 = local_cot(v2-v1, v3-v1); % at v1, opposite edge (i2,i3)
cot2 = local_cot(v3-v2, v1-v2); % at v2, opposite edge (i3,i1)
cot3 = local_cot(v1-v3, v2-v3); % at v3, opposite edge (i1,i2)

I = [i2; i3; i3; i1; i1; i2];
J = [i3; i2; i1; i3; i2; i1];
W = 0.5 * [cot1; cot1; cot2; cot2; cot3; cot3];
W(~isfinite(W)) = 0;
if clipNegative
    W = max(W, 0); % robust for non-Delaunay/irregular meshes
end
A = sparse(I,J,W,nV,nV);
A = (A + A')/2;
L = spdiags(sum(A,2),0,nV,nV) - A;
L = (L+L')/2;

area = 0.5 * sqrt(sum(cross(v2-v1, v3-v1, 2).^2, 2));
if strcmpi(massType, 'consistent')
    MI = [i1; i1; i1; i2; i2; i2; i3; i3; i3];
    MJ = [i1; i2; i3; i1; i2; i3; i1; i2; i3];
    MV = [area/6; area/12; area/12; area/12; area/6; area/12; ...
        area/12; area/12; area/6];
    M = sparse(MI, MJ, MV, nV, nV);
    M = (M + M') / 2;
else
    mass = accumarray([i1; i2; i3], [area; area; area]/3, [nV,1], @sum, 0);
    mass = max(mass, ridge * max(mean(mass), 1));
    M = spdiags(mass, 0, nV, nV);
end
end

function c = local_cot(a,b)
cr = sqrt(sum(cross(a,b,2).^2,2));
dt = sum(a.*b,2);
c = dt ./ max(cr, eps);
end
