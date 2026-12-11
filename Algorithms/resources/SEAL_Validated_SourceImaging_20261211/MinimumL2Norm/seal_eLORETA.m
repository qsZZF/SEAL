function [Source_eLORETA, Param_eLORETA] = seal_eLORETA(Data, L, varargin)
%SEAL_ELORETA Computes the exact LORETA (eLORETA) estimate using an iterative approach.
%   [Source_eLORETA, Param_eLORETA] = seal_eLORETA(Data, L, 'ParameterName', ParameterValue, ...)
%
%   Implements the iterative eLORETA algorithm to find the optimal source
%   weighting matrix W, and then computes the eLORETA inverse solution.
%
%   Inputs:
%       Data (double matrix): Nchannels x Ntimepoints matrix of measured EEG/MEG data.
%       L (double matrix): Nchannels x Nsources original lead field matrix (K in paper).
%
%   Optional Name-Value Pair Inputs:
%       'RegularizationParameter' (double): Dimensionless sensor regularization (MNE lambda2).
%                                           Default: 1e-4 (typically small for eLORETA).
%       'NoiseCovariance' (double matrix): Noise covariance (C_noise). If provided and not identity,
%                                          data and lead field are whitened. The regularization
%                                          alpha is then applied to identity in whitened space.
%                                          Default: eye(Nchannels).
%       'NumOrientations' (integer): Number of orientations per source location (e.g., 1 or 3).
%                                    Default: 1.
%       'MaxIterations' (integer): Maximum number of iterations for W convergence. Default: 100.
%       'Tolerance' (double): Relative convergence tolerance for normalized inverse W. Default: 1e-6.
%   Outputs:
%       Source_eLORETA (double matrix): Nsources x Ntimepoints eLORETA source estimates.
%       Param_eLORETA (struct):
%           .InverseOperator (double matrix): The final eLORETA inverse operator (T_eLORETA)
%                                             that maps original Data to Source_eLORETA.
%           .WeightMatrix_W (sparse block-diag matrix): Converged eLORETA weight matrix W.
%                                                      (Diagonal blocks W_j)
%           .NumIterationsPerformed (integer)
%           .WhiteningMatrix (matrix): iW used.
%           .RegularizationAlpha (double): Alpha value used.
%           .OptionsPassed (struct)
%
%   See also: SEAL_MNE.

%% Input Parsing
p = inputParser;
p.CaseSensitive = false;
p.KeepUnmatched = true; % Allow other params to be passed but not used by this core function

defaultRegParamAlpha = 1e-4;
if size(L,1) > 0, defaultNoiseCov = eye(size(L,1)); else, defaultNoiseCov = []; end
defaultNumOrientations = 1;
defaultMaxIter = 100;
defaultTol = 1e-6;

addRequired(p, 'Data', @(x) isnumeric(x) && ismatrix(x));
addRequired(p, 'L', @(x) isnumeric(x) && ismatrix(x));

addParameter(p, 'RegularizationParameter', defaultRegParamAlpha, @(x) isnumeric(x) && isscalar(x) && x>=0);
addParameter(p, 'NoiseCovariance', defaultNoiseCov, @(x) (isnumeric(x) && ismatrix(x)) || isempty(x));
addParameter(p, 'NumOrientations', defaultNumOrientations, @(x) isnumeric(x) && isscalar(x) && ismember(x,[1,3]));
addParameter(p, 'MaxIterations', defaultMaxIter, @(x) isnumeric(x) && isscalar(x) && x>0);
addParameter(p, 'Tolerance', defaultTol, @(x) isnumeric(x) && isscalar(x) && x>0);

try
    parse(p, Data, L, varargin{:});
catch ME
    disp('Error parsing inputs for seal_eLORETA:');
    rethrow(ME);
end

Param_eLORETA.OptionsPassed = p.Results;
Data_orig = p.Results.Data;
L_orig = p.Results.L;
alpha_reg = p.Results.RegularizationParameter;
C_noise = p.Results.NoiseCovariance;
nd = p.Results.NumOrientations;
max_iter = p.Results.MaxIterations;
tolerance = p.Results.Tolerance;

[Nchannels, ~] = size(Data_orig);
[Nchannels_L, Nsources_total] = size(L_orig);

if isempty(C_noise), C_noise = eye(Nchannels); Param_eLORETA.OptionsPassed.NoiseCovariance = C_noise; end
if Nchannels ~= Nchannels_L, error('seal_eLORETA:DimensionMismatch', 'Data and L must have the same number of channels.'); end
if mod(Nsources_total, nd) ~= 0, error('seal_eLORETA:NumOrientationsMismatch', 'Total sources in L not divisible by NumOrientations.'); end
Nsources_locations = Nsources_total / nd;

%% Retain the positive noise eigenspace; do not amplify reference null modes.
iW = speye(Nchannels);
if ~isequal(C_noise, eye(Nchannels))
    [U_c, D_c] = eig((C_noise+C_noise')/2);
    eigenvalues = real(diag(D_c));
    cutoff = Nchannels*eps(max(eigenvalues));
    keep = eigenvalues > cutoff;
    if ~any(keep) || any(eigenvalues < -cutoff)
        error('seal_eLORETA:InvalidNoiseCovariance','Noise covariance must have a positive semidefinite, nonzero subspace.');
    end
    iW = sparse(bsxfun(@rdivide,U_c(:,keep)',sqrt(eigenvalues(keep))));
end
L_w = iW*L_orig;
noiseRank = size(iW,1);
Param_eLORETA.WhiteningMatrix = iW;
Param_eLORETA.RegularizationAlpha = alpha_reg;

%% R = inverse(W), stored as diagonal entries or stacked orientation blocks.
R = repmat(eye(nd),Nsources_locations,1);
[~, sensorCovariance] = covarianceAction(L_w,R,nd);
normalizer = trace(sensorCovariance)/noiseRank;
if normalizer == 0
    Param_eLORETA.WeightMatrix_W = speye(Nsources_total);
    Param_eLORETA.NumIterationsPerformed = 0;
    Param_eLORETA.InverseOperator = sparse(Nsources_total,Nchannels);
    Source_eLORETA = Param_eLORETA.InverseOperator*Data_orig;
    return;
end
R = R/normalizer;
sensorCovariance = sensorCovariance/normalizer;
for iter = 1:max_iter
    [U,D] = eig((sensorCovariance+sensorCovariance')/2);
    spectrum = abs(real(diag(D)));
    inverseSpectrum = zeros(size(spectrum));
    keep = spectrum > 0;
    if alpha_reg == 0
        keep = spectrum > noiseRank*eps(max(spectrum));
    end
    inverseSpectrum(keep) = 1./(spectrum(keep)+alpha_reg);
    M = bsxfun(@times,U,inverseSpectrum')*U';
    previousR = R;
    if nd == 1
        leverage = real(sum(L_w.*(M*L_w),1))';
        R = zeros(size(leverage));
        R(leverage>0) = 1./sqrt(leverage(leverage>0));
    else
        for location = 1:Nsources_locations
            idx = (location-1)*nd+(1:nd);
            block = L_w(:,idx)'*M*L_w(:,idx);
            [V,D] = eig((block+block')/2);
            values = real(diag(D));
            inverseRoot = zeros(nd,1);
            keep = values > max(values)*1e-7;
            inverseRoot(keep) = 1./sqrt(values(keep));
            R(idx,:) = bsxfun(@times,V,inverseRoot')*V';
        end
    end
    [covarianceLeadfield,sensorCovariance] = covarianceAction(L_w,R,nd);
    % Renormalize every update so alpha has the same dimensionless meaning.
    normalizer = trace(sensorCovariance)/noiseRank;
    R = R/normalizer;
    covarianceLeadfield = covarianceLeadfield/normalizer;
    sensorCovariance = sensorCovariance/normalizer;
    delta = norm(R-previousR,'fro')/norm(previousR,'fro');
    if delta < tolerance
        break;
    end
end
if delta >= tolerance
    warning('seal_eLORETA:MaxIterReached','eLORETA W convergence reached max iterations (%d). Delta_W = %g.',max_iter,delta);
end
Param_eLORETA.NumIterationsPerformed = iter;
if nd == 1
    weights = zeros(size(R));
    weights(R>0) = 1./R(R>0);
    Param_eLORETA.WeightMatrix_W = spdiags(weights,0,Nsources_total,Nsources_total);
else
    weights = spalloc(Nsources_total,Nsources_total,Nsources_total*nd);
    for location = 1:Nsources_locations
        idx = (location-1)*nd+(1:nd);
        weights(idx,idx) = pinv(R(idx,:));
    end
    Param_eLORETA.WeightMatrix_W = weights;
end
if alpha_reg == 0
    T_w = sparse(covarianceLeadfield*pinv(sensorCovariance));
else
    T_w = sparse(covarianceLeadfield/(sensorCovariance+alpha_reg*eye(noiseRank)));
end
Param_eLORETA.InverseOperator = T_w*iW;
Source_eLORETA = Param_eLORETA.InverseOperator*Data_orig;
end

function [covarianceLeadfield,sensorCovariance] = covarianceAction(L,R,nd)
if nd == 1
    covarianceLeadfield = bsxfun(@times,R,L');
else
    covarianceLeadfield = zeros(size(L,2),size(L,1));
    for location = 1:size(L,2)/nd
        idx = (location-1)*nd+(1:nd);
        covarianceLeadfield(idx,:) = R(idx,:)*L(:,idx)';
    end
end
sensorCovariance = L*covarianceLeadfield;
end
