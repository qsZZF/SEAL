function [inverseW, lambdaSquared] = seal_mne_sensor_solve(dataW, leadfieldW, covarianceLeadfield, regularization)
%SEAL_MNE_SENSOR_SOLVE Shared sensor solve for explicit and implicit priors.
% covarianceLeadfield = R*leadfieldW'; neither R nor its square root is needed.
nSensors = size(leadfieldW, 1);
gram = leadfieldW * covarianceLeadfield;
gram = (gram + gram') / 2;
sensorIdentity = eye(nSensors);

if ischar(regularization) || isstring(regularization)
    if ~strcmpi(regularization, 'auto')
        error('seal_MNE:InvalidRegParamString', 'Unknown string for RegularizationParameter.');
    end
    if isempty(dataW)
        error('seal_MNE:MissingData', 'Automatic regularization requires data.');
    end
    if ~any(dataW(:))
        % The zero-data optimum is the infinite-regularization limit, even for zero Gram.
        inverseW = zeros(size(covarianceLeadfield));
        lambdaSquared = Inf;
        return;
    end
    nTimes = size(dataW, 2);
    dataCovariance = dataW * dataW' / nTimes;
    gamma = 1;
    previousCost = 0;
    for iteration = 1:100
        sensorCovariance = sensorIdentity + gamma * gram;
        factor = chol(sensorCovariance, 'lower');
        solvedGram = factor' \ (factor \ gram);
        solvedCovariance = factor' \ (factor \ dataCovariance);
        % trace(G*C^-1*S*C^-1) is source posterior energy / gamma^2.
        energy = sum(sum(solvedGram .* solvedCovariance.'));
        gamma = gamma * sqrt(max(real(energy), 0) / trace(solvedGram));
        cost = -nTimes * (2 * sum(log(diag(factor))) + ...
            trace(solvedCovariance) + nSensors * log(2*pi)) / 2;
        relativeChange = (cost - previousCost) / cost;
        previousCost = cost;
        if abs(relativeChange) < 1e-6, break; end
    end
    lambdaSquared = 1 / gamma;
    if gamma == 0
        % Zero posterior power has infinite regularization and a zero operator.
        inverseW = zeros(size(covarianceLeadfield));
        return;
    end
elseif isnumeric(regularization) && isscalar(regularization) && ...
        isfinite(regularization) && regularization >= 0
    lambdaSquared = regularization^2 * trace(gram) / nSensors;
else
    error('seal_MNE:InvalidRegParam', 'RegularizationParameter must be nonnegative or ''auto''.');
end

system = gram + lambdaSquared * sensorIdentity;
% Preserve pseudoinverse semantics for rank-deficient/zero-regularization calls.
if rank(system) < nSensors
    inverseW = covarianceLeadfield * pinv(system);
else
    inverseW = covarianceLeadfield / system;
end
end
