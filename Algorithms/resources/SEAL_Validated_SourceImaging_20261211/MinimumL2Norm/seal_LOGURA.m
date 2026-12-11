function [Source_LOGURA, Param_LOGURA] = seal_LOGURA(Data, L, sourceSpaceInfo, varargin)
%SEAL_LOGURA Computes a smooth-kernel covariance action and a sensor-space solve.
%   [Source_LOGURA, Param_LOGURA] = seal_LOGURA(Data, L, sourceSpaceInfo, varargin)
%
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints data.
%       L (double matrix): Nchannels x Nsources original lead field.
%       sourceSpaceInfo (struct): .VertConn (Nloc x Nloc adjacency), .Vertices (Nloc x 3).
%
%   Optional Name-Value Pair Inputs:
%       'RegularizationParameter' (double or char/string): Numeric regularization
%           or 'auto' to estimate from data. Default: 0.1.
%       'NoiseCovariance' (double matrix): Default: eye(Nchannels).
%       'NumOrientations' (integer): Default: 1.
%       'DepthWeightingExponent' (double): Exponent for depth weights combined with Kernel.
%                                          Default: 1 (i.e., weights are (1/norm_L)^1).
%                                          Set to 0 for no additional depth weighting.
%       'Exponent_e_LOGURA' (double): Exponent for the distance kernel. Default: 4.
%       'SourceCovariance' (matrix or char/string): Numeric Nsources x Nsources covariance,
%           or Nloc x Nloc covariance expanded over orientations. 'none' retains the
%           spatial prior without depth weighting; 'depth_weighted' adds depth weighting (default).
%
%   Outputs:
%       Source_LOGURA (double matrix): Nsources x Ntimepoints LOGURA estimates.
%       Param_LOGURA (struct):
%           .InverseOperator (double matrix): Maps original Data to LOGURA Source.
%           .Param_MNE (struct): Parameters from seal_covariance_action_mne.
%           .Rs_LOGURA (matrix): Supplied numeric covariance, expanded if spatial,
%                                or [] for string priors.
%           .PriorCovariance (sparse matrix): Orientation-expanded spatial covariance,
%                                          before depth weighting; present for string priors only.
%           .OptionsPassed (struct)
%


p = inputParser;
p.CaseSensitive = false;
p.KeepUnmatched = true;

defaultRegParam = 0.1;
defaultNoiseCov = eye(size(L,1));
defaultNumOrientations = 1;
defaultDepthWeightExp = 1;
defaultExponent_e_LOGURA = 4; 
defaultSourceCov = 'depth_weighted';

addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'sourceSpaceInfo', @isstruct);

addParameter(p, 'RegularizationParameter', defaultRegParam);
addParameter(p, 'NoiseCovariance', defaultNoiseCov, @(x) (isnumeric(x) && ismatrix(x)) || isempty(x));
addParameter(p, 'NumOrientations', defaultNumOrientations, @(x) isnumeric(x) && isscalar(x) && x>=1);
addParameter(p, 'Exponent_e_LOGURA', defaultExponent_e_LOGURA, @isscalar);
addParameter(p, 'SourceCovariance', defaultSourceCov);
addParameter(p, 'DepthWeightingExponent', defaultDepthWeightExp, @(x) isnumeric(x) && isscalar(x));

parse(p, Data, L, sourceSpaceInfo, varargin{:});

Param_LOGURA.OptionsPassed = p.Results;
Nsources_total = size(L, 2);
nd = p.Results.NumOrientations;
Nsources_locations = Nsources_total / nd;
Rs_input = p.Results.SourceCovariance;
DepthExp = p.Results.DepthWeightingExponent;
srcInfo = p.Results.sourceSpaceInfo;

if size(srcInfo.VertConn,1) ~= Nsources_locations || size(srcInfo.Vertices,1) ~= Nsources_locations
    error('seal_LAURA_Rs:SourceInfoDimMismatch', 'VertConn/VertLoc dimensions do not match Nsources_locations.');
end
%% 1. Construct spatial covariance
VertConn = p.Results.sourceSpaceInfo.VertConn;
VertLoc = p.Results.sourceSpaceInfo.Vertices;
exponent_e = p.Results.Exponent_e_LOGURA;


[row, column] = find(VertConn);
edgeDistance = sqrt(sum((VertLoc(row, :) - VertLoc(column, :)).^2, 2));
minimumDistance = min(edgeDistance(edgeDistance > 0));
edgeWeight = exp(-(edgeDistance / (2 * sqrt(minimumDistance))).^exponent_e);
distanceOperator = sparse(row, column, edgeWeight, Nsources_locations, Nsources_locations) + ...
    speye(Nsources_locations);
spatialCovariance = distanceOperator * distanceOperator';

%% 2. Define the source covariance action
if isnumeric(Rs_input) && ismatrix(Rs_input)
    if (nd == 1 && isequal(size(Rs_input), [Nsources_total, Nsources_total])) || ...
            (nd > 1 && (isequal(size(Rs_input), [Nsources_locations, Nsources_locations]) || isequal(size(Rs_input), [Nsources_total, Nsources_total])))
        Rs_spatial_or_full = Rs_input;
    else
        error('seal_LOGURA:SourceCovDimMismatch', 'User-provided SourceCovariance has incorrect dimensions.');
    end
    
    if nd > 1 && isequal(size(Rs_spatial_or_full), [Nsources_locations, Nsources_locations])
        Rs = kron(Rs_spatial_or_full, speye(nd));
    else
        Rs = Rs_spatial_or_full;
    end
    covarianceAction = @(x) Rs * x;
    Param_LOGURA.Rs_LOGURA = Rs;
elseif ischar(Rs_input) || isstring(Rs_input)
    priorCovariance = kron(spatialCovariance, speye(nd));
    switch lower(Rs_input)
        case 'none'
            depthWeights = speye(Nsources_total);
        case 'depth_weighted'
            leadfieldNormSquared = sum(L.^2,1);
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
            error('seal_LOGURA:InvalidSourceCovString', 'Unknown string for SourceCovariance.');
    end
    covarianceAction = @(x) depthWeights * (priorCovariance * (depthWeights * x));
    Param_LOGURA.Rs_LOGURA = [];
    Param_LOGURA.PriorCovariance = priorCovariance;
else
    error('seal_LOGURA:InvalidSourceCovType', 'SourceCovariance must be a matrix or a valid string.');
end

%% 3. Solve in sensor space
[Source_LOGURA, Param_mne] = seal_covariance_action_mne(Data, L, ...
    p.Results.NoiseCovariance, p.Results.RegularizationParameter, covarianceAction);
Param_LOGURA.Param_MNE = Param_mne;
Param_LOGURA.InverseOperator = Param_mne.InverseOperator;

end
