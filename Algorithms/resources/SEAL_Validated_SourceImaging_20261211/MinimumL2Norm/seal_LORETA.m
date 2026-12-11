function [Source_LORETA, Param_LORETA] = seal_LORETA(Data, L, sourceSpaceInfo, varargin)
%SEAL_LORETA Computes the LORETA estimate.
%   [Source_LORETA, Param_LORETA] = seal_LORETA(Data, L, sourceSpaceInfo, 'ParameterName', ParameterValue, ...)
%
%   LORETA incorporates a spatial smoothness constraint (Laplacian operator)
%   into the source covariance matrix Rs.
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints data.
%       L (double matrix): Nchannels x Nsources original lead field.
%       sourceSpaceInfo (struct): Struct with source space geometry. Required:
%           .VertConn (sparse matrix): Nloc x Nloc vertex connectivity/adjacency.
%
%   Optional Name-Value Pair Inputs:
%       'RegularizationParameter' (double or char/string): Numeric regularization
%           or 'auto' to estimate from data. Default: 0.1.
%       'NoiseCovariance' (double matrix): Default: eye(Nchannels).
%       'NumOrientations' (integer): Default: 1.
%       'DepthWeightingExponent' (double): Exponent for depth weights combined with Laplacian.
%                                          Default: 1 (i.e., weights are (1/norm_L)^1).
%                                          Set to 0 for no additional depth weighting beyond Laplacian.
%       'LaplacianRegFactor' (double): Relative ridge for the squared graph Laplacian:
%                                      factor * trace(B'*B) / Nloc. Default: 0.01.
%       'SourceCovariance' (double matrix or char/string):
%                                           - Nsources x Nsources prior source covariance matrix (R_s).
%                                           - 'none' retains the spatial prior without depth weighting.
%                                           - 'depth_weighted' adds diagonal depth weighting to the spatial prior.
%                                           Default:'depth_weighted'.
%
%   Outputs:
%       Source_LORETA (double matrix): Nsources x Ntimepoints LORETA estimates.
%       Param_LORETA (struct): Parameters and results:
%           .InverseOperator (double matrix): Operator mapping original Data to LORETA Source.
%           .BaseMNE_Parameters (struct): Parameters from seal_covariance_action_mne.
%           .Rs_LORETA (matrix): Supplied numeric covariance, or [] for string priors.
%           .PriorPrecision (sparse matrix): Orientation-expanded spatial precision,
%                                         before depth weighting; present for string priors only.
%           .OptionsPassed (struct): Parsed input options for LORETA.
%
%   See also: SEAL_MNE, SEAL_LAURA.


p = inputParser;
p.CaseSensitive = false;
p.KeepUnmatched = true;

defaultRegParam = 0.1;
defaultNoiseCov = eye(size(L, 1));
defaultNumOrientations = 1;
defaultDepthWeightExp = 1;
defaultLaplacianRegFactor = 1e-2;
defaultSourceCov = 'depth_weighted';

addRequired(p, 'Data', @(x) isnumeric(x) && (ismatrix(x) || isempty(x)));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'RegularizationParameter', defaultRegParam);
addParameter(p, 'NoiseCovariance', defaultNoiseCov, @(x) isnumeric(x) && ismatrix(x));
addParameter(p, 'NumOrientations', defaultNumOrientations, @(x) isnumeric(x) && isscalar(x) && x>=1);
addParameter(p, 'DepthWeightingExponent', defaultDepthWeightExp, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'LaplacianRegFactor', defaultLaplacianRegFactor, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'SourceCovariance', defaultSourceCov);
parse(p, Data, L, sourceSpaceInfo, varargin{:});

Param_LORETA.OptionsPassed = p.Results;
srcInfo = p.Results.sourceSpaceInfo;
nd = p.Results.NumOrientations;
DepthExp = p.Results.DepthWeightingExponent;
lap_reg_factor = p.Results.LaplacianRegFactor;
Rs_input = p.Results.SourceCovariance;
if ~isfield(srcInfo, 'VertConn')
    error('seal_LORETA:MissingVertConn', 'sourceSpaceInfo must contain .VertConn for LORETA.');
end

Nsources_total = size(L,2);
Nsources_locations = Nsources_total / nd;
if size(srcInfo.VertConn,1) ~= Nsources_locations
    error('seal_LORETA:VertConnDimMismatch', 'VertConn dimensions do not match Nsources_locations.');
end

%% 1. Construct spatial precision

VertConn = srcInfo.VertConn;
% graph Laplacian D - A
B_laplacian = spdiags(sum(VertConn, 2), 0, Nsources_locations, Nsources_locations) - VertConn;
BB_lap = B_laplacian' * B_laplacian;
spatialPrecision = BB_lap + lap_reg_factor * trace(BB_lap)/Nsources_locations * speye(Nsources_locations);

%% 2. Define the source covariance action without forming a dense matrix
if isnumeric(Rs_input) && ismatrix(Rs_input)
    if ~isequal(size(Rs_input), [Nsources_total, Nsources_total])
        error('seal_LORETA:SourceCovDimMismatch', 'User-provided SourceCovariance has incorrect dimensions.');
    end
    covarianceAction = @(x) Rs_input * x;
    Param_LORETA.Rs_LORETA = Rs_input;
elseif ischar(Rs_input) || isstring(Rs_input)
    priorPrecision = kron(spatialPrecision, speye(nd));
    switch lower(Rs_input)
        case 'none'
            depthWeights = speye(Nsources_total);
        case 'depth_weighted'
            leadfieldNormSquared = sum(L.^2, 1);
            if nd == 1
                locationNorms = sqrt((leadfieldNormSquared)).^DepthExp;
            else
                locationNorms = sqrt(sum(reshape(leadfieldNormSquared, nd, []),1)).^DepthExp;
            end
            low_bound = max(locationNorms)./100; % Bound depth amplification.
            locationNorms(locationNorms < low_bound) = low_bound;
            spatialWeights = max(locationNorms) ./ locationNorms;
            depthWeights = spdiags(repelem(spatialWeights(:), nd), 0, ...
                Nsources_total, Nsources_total);
        otherwise
            error('seal_LORETA:InvalidSourceCovString', 'Unknown string for SourceCovariance.');
    end
    covarianceAction = @(x) depthWeights * solveSpatialPrecision(spatialPrecision, depthWeights * x, nd);
    Param_LORETA.Rs_LORETA = [];
    Param_LORETA.PriorPrecision = priorPrecision;
else
    error('seal_LORETA:InvalidSourceCovType', 'SourceCovariance must be a matrix or a valid string.');
end

%% 3. Solve in sensor space
[Source_LORETA, Param_mne] = seal_covariance_action_mne(Data, L, ...
    p.Results.NoiseCovariance, p.Results.RegularizationParameter, covarianceAction);
Param_LORETA.BaseMNE_Parameters = Param_mne;
Param_LORETA.InverseOperator = Param_mne.InverseOperator;
end

function y = solveSpatialPrecision(precision, x, nd)
if nd == 1
    y = precision \ x;
    return;
end
% Pack orientations as right-hand sides to factor only the spatial precision.
n = size(precision, 1);
rhs = reshape(reshape(x, nd, []).', n, []);
y = precision \ rhs;
y = reshape(reshape(y, [], nd).', size(x));
end
