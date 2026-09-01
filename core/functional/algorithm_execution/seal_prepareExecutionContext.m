function [preparedContext, report, transform] = ...
        seal_prepareExecutionContext(context, requestedPolicy)
%SEAL_PREPAREEXECUTIONCONTEXT Apply a reproducible execution policy.
%   [preparedContext, report, transform] = ...
%       seal_prepareExecutionContext(context, requestedPolicy)
%   canonicalizes the sensor data and leadfield, resolves the requested
%   execution policy, and prepares both arrays in the same sensor
%   coordinate system. Sensor-coordinate auxiliary resources
%   (NoiseObservationMatrix and MicrostateMaps) receive the same transform.
%   Three-dimensional data are flattened across trials only while
%   estimating and applying a single whitening transform; the original
%   data shape is restored before the context is returned.
%
%   REPORT contains only compact, persistence-safe provenance. TRANSFORM
%   contains the numerical matrices needed for diagnostics and should not
%   normally be persisted with an experiment summary.

    if nargin < 1 || ~(isstruct(context) && isscalar(context))
        error('SEAL:ExecutionContext:InvalidContext', ...
            'context must be a scalar struct.');
    end
    if nargin < 2
        requestedPolicy = [];
    end

    [policy, policyResolution] = ...
        seal_resolveExecutionPolicy(requestedPolicy);
    preparedContext = localCanonicalizeInputs(context);
    localValidateCoreInputs(preparedContext);

    inputDataSize = size(preparedContext.Data);
    inputLeadfieldSize = size(preparedContext.Leadfield);
    nChannels = size(preparedContext.Data, 1);
    allData = reshape(double(preparedContext.Data), nChannels, []);
    leadfield = double(preparedContext.Leadfield);

    [noiseCovariance, noiseStatus, noiseInputPresent, inputNoiseSize] = ...
        localInspectInputNoise(preparedContext, nChannels);
    [whiteningMatrix, outputNoiseCovariance, noiseUsed, ...
        regularizedNoiseCovariance, whiteningInfo, whiteningApplied] = ...
        localResolveTransform(allData, noiseCovariance, noiseStatus, ...
            policy, nChannels);

    transformedData = whiteningMatrix * allData;
    preparedContext.Data = reshape(transformedData, inputDataSize);
    preparedContext.Leadfield = whiteningMatrix * leadfield;
    [preparedContext, transformedSensorResources] = ...
        localTransformSensorResources( ...
            preparedContext, whiteningMatrix, nChannels);
    preparedContext.NoiseCovariance = outputNoiseCovariance;
    whiteningInfo.transformedSensorResources = ...
        transformedSensorResources;
    preparedContext.WhiteningInfo = whiteningInfo;
    preparedContext.ExecutionPolicy = policy;
    preparedContext.Options = localExecutionOptions( ...
        preparedContext, policy, isempty(outputNoiseCovariance));

    outputDataSize = size(preparedContext.Data);
    outputLeadfieldSize = size(preparedContext.Leadfield);
    outputNoiseSize = size(outputNoiseCovariance);

    report = struct();
    report.SchemaVersion = 'phase4-execution-context-v1';
    report.ExecutionPolicy = policy;
    report.PolicyResolution = policyResolution;
    report.InputSizes = struct( ...
        'Data', inputDataSize, ...
        'Leadfield', inputLeadfieldSize, ...
        'NoiseCovariance', inputNoiseSize);
    report.OutputSizes = struct( ...
        'Data', outputDataSize, ...
        'Leadfield', outputLeadfieldSize, ...
        'NoiseCovariance', outputNoiseSize);
    report.InputDataSize = inputDataSize;
    report.InputLeadfieldSize = inputLeadfieldSize;
    report.OutputDataSize = outputDataSize;
    report.OutputLeadfieldSize = outputLeadfieldSize;
    report.WhiteningInfo = whiteningInfo;
    report.NoiseCovarianceInputPresent = noiseInputPresent;
    report.NoiseCovarianceInputStatus = noiseStatus;
    report.NoiseCovarianceOutputEmpty = isempty(outputNoiseCovariance);
    report.WhiteningApplied = whiteningApplied;
    report.TransformedSensorResources = ...
        transformedSensorResources;

    transform = struct();
    transform.SchemaVersion = 'phase4-execution-transform-v1';
    transform.WhiteningMatrix = whiteningMatrix;
    transform.NoiseCovarianceUsed = noiseUsed;
    transform.RegularizedNoiseCovariance = ...
        regularizedNoiseCovariance;
    transform.OutputNoiseCovariance = outputNoiseCovariance;
    transform.WhiteningApplied = whiteningApplied;
    transform.TransformedSensorResources = ...
        transformedSensorResources;
    transform.InputCoordinateSystem = ...
        whiteningInfo.inputCoordinateSystem;
    transform.OutputCoordinateSystem = ...
        whiteningInfo.outputCoordinateSystem;
end


function [context, transformedNames] = ...
        localTransformSensorResources(context, W, nChannels)
    transformedNames = {};
    sensorResources = { ...
        'NoiseObservationMatrix', ...
        'MicrostateMaps'};
    for resourceIndex = 1:numel(sensorResources)
        resourceName = sensorResources{resourceIndex};
        if ~isfield(context, resourceName) || ...
                isempty(context.(resourceName))
            continue;
        end
        value = context.(resourceName);
        if ~(isnumeric(value) && isreal(value) && ...
                ismatrix(value) && all(isfinite(value(:))) && ...
                size(value, 1) == nChannels)
            error('SEAL:ExecutionContext:InvalidSensorResource', ...
                ['context.%s must be a finite real numeric matrix ' ...
                 'with one row per sensor.'], resourceName);
        end
        context.(resourceName) = W * double(value);
        transformedNames{end + 1} = resourceName; %#ok<AGROW>
    end
end


function context = localCanonicalizeInputs(context)
    context = localCanonicalizeField( ...
        context, 'Data', {'Data', 'X'});
    context = localCanonicalizeField( ...
        context, 'Leadfield', {'Leadfield', 'L'});
    context = localCanonicalizeField( ...
        context, 'NoiseCovariance', ...
        {'NoiseCovariance', 'NoiseCov', 'R'});
end


function context = localCanonicalizeField(context, canonicalName, aliases)
    names = fieldnames(context);
    matchingNames = {};
    for nameIndex = 1:numel(names)
        if any(strcmpi(names{nameIndex}, aliases))
            matchingNames{end + 1} = names{nameIndex}; %#ok<AGROW>
        end
    end
    if isempty(matchingNames)
        return;
    end

    selectedName = '';
    selectedValue = [];
    canonicalIndex = find(strcmp(matchingNames, canonicalName), 1);
    if ~isempty(canonicalIndex) && ...
            ~isempty(context.(matchingNames{canonicalIndex}))
        selectedName = matchingNames{canonicalIndex};
        selectedValue = context.(selectedName);
    end
    for matchIndex = 1:numel(matchingNames)
        name = matchingNames{matchIndex};
        value = context.(name);
        if isempty(value)
            continue;
        end
        if isempty(selectedName)
            selectedName = name;
            selectedValue = value;
        elseif ~isequaln(selectedValue, value)
            error('SEAL:ExecutionContext:AliasConflict', ...
                ['Conflicting values were supplied for "%s" through ' ...
                 'fields "%s" and "%s".'], ...
                canonicalName, selectedName, name);
        end
    end
    if isempty(selectedName)
        canonicalIndex = find(strcmp(matchingNames, canonicalName), 1);
        if isempty(canonicalIndex)
            selectedName = matchingNames{1};
        else
            selectedName = matchingNames{canonicalIndex};
        end
        selectedValue = context.(selectedName);
    end

    context.(canonicalName) = selectedValue;
    for matchIndex = 1:numel(matchingNames)
        name = matchingNames{matchIndex};
        if ~strcmp(name, canonicalName)
            context = rmfield(context, name);
        end
    end
end


function localValidateCoreInputs(context)
    if ~isfield(context, 'Data') || isempty(context.Data)
        error('SEAL:ExecutionContext:MissingData', ...
            'context.Data (or its X alias) is required.');
    end
    if ~isfield(context, 'Leadfield') || isempty(context.Leadfield)
        error('SEAL:ExecutionContext:MissingLeadfield', ...
            'context.Leadfield (or its L alias) is required.');
    end

    data = context.Data;
    if ~(isnumeric(data) && isreal(data) && ...
            ndims(data) <= 3 && all(isfinite(data(:))) && ...
            size(data, 1) > 0 && size(data, 2) > 0)
        error('SEAL:ExecutionContext:InvalidData', ...
            'Data must be a nonempty finite real numeric 2-D or 3-D array.');
    end

    leadfield = context.Leadfield;
    if ~(isnumeric(leadfield) && isreal(leadfield) && ...
            ismatrix(leadfield) && all(isfinite(leadfield(:))) && ...
            size(leadfield, 1) > 0 && size(leadfield, 2) > 0)
        error('SEAL:ExecutionContext:InvalidLeadfield', ...
            'Leadfield must be a nonempty finite real numeric matrix.');
    end
    if size(data, 1) ~= size(leadfield, 1)
        error('SEAL:ExecutionContext:SensorDimensionMismatch', ...
            'Data rows (%d) must equal Leadfield rows (%d).', ...
            size(data, 1), size(leadfield, 1));
    end
end


function [covariance, status, inputPresent, inputSize] = ...
        localInspectInputNoise(context, nChannels)
    covariance = [];
    inputPresent = isfield(context, 'NoiseCovariance') && ...
        ~isempty(context.NoiseCovariance);
    if ~inputPresent
        status = 'missing';
        inputSize = [0, 0];
        return;
    end

    candidate = context.NoiseCovariance;
    inputSize = size(candidate);
    if ~(isnumeric(candidate) && isreal(candidate) && ...
            ismatrix(candidate) && ...
            isequal(size(candidate), [nChannels, nChannels]) && ...
            all(isfinite(candidate(:))))
        status = 'invalid';
        return;
    end

    candidate = (double(candidate) + double(candidate)') / 2;
    eigenvalues = eig(candidate);
    scale = max(abs(eigenvalues));
    if isempty(scale) || ~isfinite(scale) || scale <= 0
        status = 'invalid';
        return;
    end
    negativeTolerance = max(size(candidate)) * eps(scale);
    if any(eigenvalues < -negativeTolerance) || ...
            ~any(eigenvalues > negativeTolerance)
        status = 'invalid';
        return;
    end

    covariance = candidate;
    status = 'valid';
end


function [W, outputCovariance, covarianceUsed, regularizedCovariance, ...
        info, whiteningApplied] = localResolveTransform( ...
            data, inputCovariance, inputStatus, policy, nChannels)
    requestedStrategy = lower(char(policy.NoiseStrategy));
    W = eye(nChannels);
    outputCovariance = eye(nChannels);
    covarianceUsed = [];
    regularizedCovariance = [];
    whiteningApplied = false;
    info = localEmptyWhiteningInfo(policy);

    switch requestedStrategy
        case 'identity'
            info.strategy = 'identity';
            info.source = 'identity';

        case 'pass_through'
            [outputCovariance, passThroughSource] = ...
                localPassThroughCovariance(policy, nChannels);
            info.strategy = 'pass_through';
            info.source = passThroughSource;

        case 'unwhitened'
            [outputCovariance, covarianceUsed, info] = ...
                localPrepareUnwhitenedCovariance( ...
                    data, inputCovariance, inputStatus, ...
                    policy, nChannels, info);

        case {'brainstorm', 'precomputed'}
            [covarianceUsed, covarianceSource, fallbackStrategy, ...
                baselineSamples, fallbackApplied] = ...
                localResolveRequestedCovariance( ...
                    data, inputCovariance, inputStatus, policy, ...
                    requestedStrategy);
            info.baselineSamples = baselineSamples;
            info.fallbackApplied = fallbackApplied;
            if strcmp(fallbackStrategy, 'identity')
                info.strategy = [requestedStrategy ...
                    '_fallback_identity'];
                info.source = covarianceSource;
            elseif strcmp(requestedStrategy, 'brainstorm') && ...
                    isempty(fallbackStrategy)
                [W, regularizedCovariance, rankNoise, ...
                    conditionNumber] = localBrainstormWhitener( ...
                        covarianceUsed, policy.NoiseRegularization);
                info.strategy = 'brainstorm';
                info.source = covarianceSource;
                info.rankNoise = rankNoise;
                info.rankDeficient = rankNoise < nChannels;
                info.condNumber = conditionNumber;
                outputCovariance = eye(nChannels);
                whiteningApplied = true;
            else
                [W, regularizedCovariance, rankNoise, ...
                    conditionNumber] = localGenericWhitener( ...
                        covarianceUsed, ...
                        policy.CovarianceFloorRelative);
                if isempty(fallbackStrategy)
                    info.strategy = requestedStrategy;
                else
                    info.strategy = [requestedStrategy ...
                        '_fallback_' fallbackStrategy];
                end
                info.source = covarianceSource;
                info.rankNoise = rankNoise;
                info.rankDeficient = rankNoise < nChannels;
                info.condNumber = conditionNumber;
                outputCovariance = eye(nChannels);
                whiteningApplied = true;
            end

        case {'baseline', 'data_cov'}
            [covarianceUsed, baselineSamples] = ...
                localEstimateCovariance(data, requestedStrategy, ...
                    policy.BaselineSamples);
            [valid, covarianceUsed] = ...
                localValidateEstimatedCovariance(covarianceUsed);
            info.baselineSamples = baselineSamples;
            if ~valid
                [W, outputCovariance, covarianceUsed, info, ...
                    whiteningApplied] = localInvalidEstimateFallback( ...
                        policy, requestedStrategy, ...
                        nChannels, info);
            else
                [W, regularizedCovariance, rankNoise, ...
                    conditionNumber] = localGenericWhitener( ...
                        covarianceUsed, ...
                        policy.CovarianceFloorRelative);
                info.strategy = requestedStrategy;
                info.baselineSamples = baselineSamples;
                if strcmp(requestedStrategy, 'baseline')
                    info.source = 'baseline_first_samples';
                else
                    info.source = 'data_covariance';
                end
                info.rankNoise = rankNoise;
                info.rankDeficient = rankNoise < nChannels;
                info.condNumber = conditionNumber;
                outputCovariance = eye(nChannels);
                whiteningApplied = true;
            end

        otherwise
            error('SEAL:ExecutionContext:UnknownNoiseStrategy', ...
                'Unsupported NoiseStrategy "%s".', ...
                requestedStrategy);
    end

    if whiteningApplied
        info.outputCoordinateSystem = 'whitened_sensor';
    else
        info.outputCoordinateSystem = 'sensor';
    end
end


function info = localEmptyWhiteningInfo(policy)
    info = struct();
    info.strategy = lower(char(policy.NoiseStrategy));
    info.baselineSamples = 0;
    info.condNumber = NaN;
    info.rankDeficient = false;
    info.source = '';
    info.requestedStrategy = lower(char(policy.NoiseStrategy));
    info.rankNoise = NaN;
    info.noiseReg = double(policy.NoiseRegularization);
    info.covarianceFloorRelative = ...
        double(policy.CovarianceFloorRelative);
    info.fallbackApplied = false;
    info.inputCoordinateSystem = 'sensor';
    info.outputCoordinateSystem = 'sensor';
end


function [covariance, source] = ...
        localPassThroughCovariance(policy, nChannels)
    behavior = lower(char(policy.PassThroughNoiseCovariance));
    switch behavior
        case 'empty'
            covariance = [];
            source = 'pass_through_empty';
        case 'identity'
            covariance = eye(nChannels);
            source = 'pass_through_identity';
        otherwise
            error('SEAL:ExecutionContext:InvalidExecutionPolicy', ...
                ['PassThroughNoiseCovariance must be "empty" ' ...
                 'or "identity".']);
    end
end


function [outputCovariance, covarianceUsed, info] = ...
        localPrepareUnwhitenedCovariance( ...
            data, inputCovariance, inputStatus, policy, ...
            nChannels, info)
    info.strategy = 'unwhitened';
    switch inputStatus
        case 'valid'
            outputCovariance = inputCovariance;
            covarianceUsed = inputCovariance;
            info.source = 'input_noise_covariance_unwhitened';
        case 'missing'
            [outputCovariance, covarianceUsed, info] = ...
                localPrepareMissingUnwhitenedCovariance( ...
                    data, policy, nChannels, info);
        otherwise
            [outputCovariance, covarianceUsed, source, ...
                fallbackApplied] = ...
                localUnwhitenedFallback( ...
                    policy.InvalidNoiseCovariancePolicy, ...
                    nChannels, 'invalid');
            info.source = source;
            info.fallbackApplied = fallbackApplied;
    end
end


function [outputCovariance, covarianceUsed, info] = ...
        localPrepareMissingUnwhitenedCovariance( ...
            data, policy, nChannels, info)
    info.fallbackApplied = true;
    action = lower(char(policy.MissingNoiseCovariancePolicy));
    switch action
        case 'baseline'
            [covarianceUsed, baselineSamples] = ...
                localEstimateCovariance( ...
                    data, 'baseline', policy.BaselineSamples);
            [valid, covarianceUsed] = ...
                localValidateEstimatedCovariance(covarianceUsed);
            info.baselineSamples = baselineSamples;
            if valid
                outputCovariance = covarianceUsed;
                info.source = ...
                    'fallback_baseline_unwhitened_noise_covariance';
            elseif strcmpi( ...
                    policy.InvalidNoiseCovariancePolicy, 'identity')
                outputCovariance = eye(nChannels);
                covarianceUsed = [];
                info.source = ...
                    'fallback_identity_invalid_baseline_covariance';
            else
                localThrowNoiseError('invalid');
            end
        case 'identity'
            outputCovariance = eye(nChannels);
            covarianceUsed = [];
            info.source = ...
                'fallback_identity_missing_noise_covariance';
        case 'error'
            localThrowNoiseError('missing');
        otherwise
            error('SEAL:ExecutionContext:InvalidExecutionPolicy', ...
                'Unsupported noise-covariance fallback "%s".', action);
    end
end


function [outputCovariance, covarianceUsed, source, ...
        fallbackApplied] = localUnwhitenedFallback( ...
            fallbackPolicy, nChannels, reason)
    covarianceUsed = [];
    fallbackApplied = true;
    action = lower(char(fallbackPolicy));
    switch action
        case 'identity'
            outputCovariance = eye(nChannels);
            source = ['fallback_identity_' reason ...
                '_noise_covariance'];
        case 'error'
            outputCovariance = [];
            source = '';
            localThrowNoiseError(reason);
        otherwise
            error('SEAL:ExecutionContext:InvalidExecutionPolicy', ...
                'Unsupported noise-covariance fallback "%s".', action);
    end
end


function [covariance, source, fallbackStrategy, baselineSamples, ...
        fallbackApplied] = localResolveRequestedCovariance( ...
            data, inputCovariance, inputStatus, policy, ...
            requestedStrategy)
    baselineSamples = 0;
    fallbackApplied = false;
    fallbackStrategy = '';
    if strcmp(inputStatus, 'valid')
        covariance = inputCovariance;
        if strcmp(requestedStrategy, 'brainstorm')
            source = 'brainstorm_reg_noise_cov';
        else
            source = 'precomputed_noise_covariance';
        end
        return;
    end

    fallbackApplied = true;
    if strcmp(inputStatus, 'missing')
        action = lower(char(policy.MissingNoiseCovariancePolicy));
    else
        action = lower(char(policy.InvalidNoiseCovariancePolicy));
    end
    switch action
        case 'identity'
            covariance = [];
            fallbackStrategy = 'identity';
            source = ['fallback_identity_' inputStatus ...
                '_noise_covariance'];
        case 'baseline'
            [covariance, baselineSamples] = localEstimateCovariance( ...
                data, 'baseline', policy.BaselineSamples);
            [valid, covariance] = ...
                localValidateEstimatedCovariance(covariance);
            if ~valid
                if strcmpi(policy.InvalidNoiseCovariancePolicy, ...
                        'identity')
                    covariance = [];
                    fallbackStrategy = 'identity';
                    source = ...
                        'fallback_identity_invalid_baseline_covariance';
                    return;
                end
                error('SEAL:ExecutionContext:InvalidNoiseCovariance', ...
                    'A valid baseline covariance could not be estimated.');
            end
            fallbackStrategy = 'baseline';
            source = 'fallback_baseline_first_samples';
        case 'error'
            covariance = [];
            source = '';
            localThrowNoiseError(inputStatus);
        otherwise
            error('SEAL:ExecutionContext:InvalidExecutionPolicy', ...
                'Unsupported noise-covariance fallback "%s".', action);
    end
end


function [covariance, baselineSamples] = ...
        localEstimateCovariance(data, strategy, configuredBaselineSamples)
    baselineSamples = 0;
    switch strategy
        case 'baseline'
            baselineSamples = min( ...
                double(configuredBaselineSamples), size(data, 2));
            if baselineSamples < 2
                covariance = [];
                return;
            end
            centered = data(:, 1:baselineSamples);
        case 'data_cov'
            if size(data, 2) < 2
                covariance = [];
                return;
            end
            centered = data;
        otherwise
            error('SEAL:ExecutionContext:InternalError', ...
                'Unknown covariance estimator "%s".', strategy);
    end
    centered = centered - mean(centered, 2);
    covariance = (centered * centered') / ...
        max(size(centered, 2) - 1, 1);
    covariance = (covariance + covariance') / 2;
end


function [valid, covariance] = ...
        localValidateEstimatedCovariance(covariance)
    valid = false;
    if isempty(covariance) || ~isnumeric(covariance) || ...
            ~isreal(covariance) || ~ismatrix(covariance) || ...
            size(covariance, 1) ~= size(covariance, 2) || ...
            ~all(isfinite(covariance(:)))
        return;
    end
    covariance = (double(covariance) + double(covariance)') / 2;
    singularValues = svd(covariance, 'econ');
    valid = ~isempty(singularValues) && ...
        isfinite(singularValues(1)) && singularValues(1) > 0;
end


function [W, outputCovariance, covarianceUsed, info, ...
        whiteningApplied] = localInvalidEstimateFallback( ...
            policy, requestedStrategy, nChannels, info)
    action = lower(char(policy.InvalidNoiseCovariancePolicy));
    covarianceUsed = [];
    W = eye(nChannels);
    outputCovariance = eye(nChannels);
    whiteningApplied = false;
    info.fallbackApplied = true;
    switch action
        case 'identity'
            info.strategy = [requestedStrategy '_fallback_identity'];
            info.source = 'fallback_identity_invalid_covariance';
        case 'error'
            localThrowNoiseError('invalid');
        otherwise
            error('SEAL:ExecutionContext:InvalidExecutionPolicy', ...
                'Unsupported noise-covariance fallback "%s".', action);
    end
end


function [W, regularizedCovariance, rankNoise, conditionNumber] = ...
        localGenericWhitener(covariance, floorRelative)
    covariance = (double(covariance) + double(covariance)') / 2;
    [U, S] = svd(covariance, 'econ');
    singularValues = diag(S);
    maximumValue = singularValues(1);
    rankTolerance = max(size(covariance)) * eps(maximumValue);
    rankNoise = sum(singularValues > rankTolerance);
    lowerBound = maximumValue * double(floorRelative);
    flooredValues = max(singularValues, lowerBound);
    W = diag(1 ./ sqrt(flooredValues)) * U';
    regularizedCovariance = ...
        U * diag(flooredValues) * U';
    conditionNumber = maximumValue / flooredValues(end);
end


function [W, regularizedCovariance, rankNoise, conditionNumber] = ...
        localBrainstormWhitener(covariance, noiseRegularization)
    covariance = (double(covariance) + double(covariance)') / 2;
    [U, S] = svd(covariance, 'econ');
    eigenvalues = diag(S);
    noiseStandardDeviation = sqrt(eigenvalues);
    tolerance = numel(noiseStandardDeviation) * ...
        eps(single(noiseStandardDeviation(1)));
    rankNoise = sum(noiseStandardDeviation > tolerance);
    keptVectors = U(:, 1:rankNoise);
    keptStandardDeviation = noiseStandardDeviation(1:rankNoise);
    ridgeFactor = mean(eigenvalues) * ...
        double(noiseRegularization);
    regularizedCovariance = keptVectors * ...
        diag(keptStandardDeviation .^ 2) * keptVectors' + ...
        ridgeFactor * eye(size(covariance, 1));
    W = keptVectors * ...
        diag(1 ./ sqrt(keptStandardDeviation .^ 2 + ridgeFactor)) * ...
        keptVectors';
    regularizedEigenvalues = eig( ...
        (regularizedCovariance + regularizedCovariance') / 2);
    positiveEigenvalues = ...
        regularizedEigenvalues(regularizedEigenvalues > 0);
    if isempty(positiveEigenvalues)
        conditionNumber = Inf;
    else
        conditionNumber = max(positiveEigenvalues) / ...
            min(positiveEigenvalues);
    end
end


function options = localExecutionOptions(context, policy, outputNoiseEmpty)
    if isfield(context, 'Options') && ~isempty(context.Options)
        if ~(isstruct(context.Options) && isscalar(context.Options))
            error('SEAL:ExecutionContext:InvalidOptions', ...
                'context.Options must be a scalar struct.');
        end
        options = context.Options;
    else
        options = struct();
    end
    options.TrialMode = char(policy.TrialMode);
    options.PreserveEmptyNoiseCovariance = logical(outputNoiseEmpty);
    options.ExecutionPolicy = policy;
    options.LegacyConcatenateOutput = ...
        logical(policy.LegacyConcatenateOutput);
end


function localThrowNoiseError(reason)
    if strcmp(reason, 'missing')
        error('SEAL:ExecutionContext:MissingNoiseCovariance', ...
            'The execution policy requires a noise covariance matrix.');
    end
    error('SEAL:ExecutionContext:InvalidNoiseCovariance', ...
        ['The supplied noise covariance is incompatible with the ' ...
         'sensor data or is not positive semidefinite.']);
end
