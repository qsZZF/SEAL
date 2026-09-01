function result = seal_runAlgorithm( ...
        algorithmIdentifier, context, parameterOverrides, varargin)
%SEAL_RUNALGORITHM Run one registered algorithm under an explicit contract.
%   RESULT = SEAL_RUNALGORITHM(ID, CONTEXT, OVERRIDES) resolves all inputs
%   through the algorithm catalog and returns raw solver output, solver
%   metadata, resolved parameters, invocation plans, and output-layout
%   metadata. No implicit orientation reduction is applied.
%
%   Name-value options:
%       TrialMode              - independent (default), concatenate, reject
%       DryRun                 - build plans without calling solvers
%       ValidateOutput         - enforce registered output rows (default true)
%       UnknownParameterPolicy - error (default), ignore, warn, or preserve
%
%   For 3-D sensor data, independent makes one solver call per trial.
%   concatenate is an explicit compatibility policy and restores trial
%   boundaries in the returned source array. reject fails before execution.

    if nargin < 2
        error('SEAL:AlgorithmRunner:MissingInputs', ...
            'An algorithm identifier and execution context are required.');
    end
    if nargin < 3 || isempty(parameterOverrides)
        parameterOverrides = struct();
    end

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'TrialMode', '');
    addParameter(parser, 'DryRun', false, @localIsLogicalScalar);
    addParameter(parser, 'ValidateOutput', true, @localIsLogicalScalar);
    addParameter(parser, 'UnknownParameterPolicy', 'error');
    parse(parser, varargin{:});

    try
        spec = seal_getAlgorithmSpec(algorithmIdentifier);
    catch exception
        wrapped = MException( ...
            'SEAL:AlgorithmRunner:UnknownAlgorithm', ...
            'The requested algorithm could not be resolved from the catalog.');
        wrapped = addCause(wrapped, exception);
        throwAsCaller(wrapped);
    end
    [normalizedContext, initialContextReport] = ...
        seal_normalizeAlgorithmContext(context, spec);

    trialMode = localResolveTrialMode( ...
        parser.Results.TrialMode, normalizedContext);
    dryRun = logical(parser.Results.DryRun);
    validateOutput = logical(parser.Results.ValidateOutput);
    inputData = normalizedContext.Data;
    inputDataSize = size(inputData);
    numTimeSamples = size(inputData, 2);
    numTrials = size(inputData, 3);
    isTrialData = ~ismatrix(inputData);

    if isTrialData && strcmp(trialMode, 'reject')
        error('SEAL:AlgorithmRunner:TrialDataRejected', ...
            ['Algorithm "%s" received 3-D data while TrialMode is ' ...
             'reject. No solver was invoked.'], spec.ID);
    end

    if ~isTrialData
        callContexts = {normalizedContext};
        trialIndices = 1;
        numTrials = 1;
    elseif strcmp(trialMode, 'independent')
        callContexts = cell(1, numTrials);
        trialIndices = 1:numTrials;
        for trialIndex = 1:numTrials
            trialContext = normalizedContext;
            trialContext.Data = inputData(:, :, trialIndex);
            trialContext.TrialIndex = trialIndex;
            trialContext.TrialCount = numTrials;
            callContexts{trialIndex} = trialContext;
        end
    elseif strcmp(trialMode, 'concatenate')
        concatenatedContext = normalizedContext;
        concatenatedContext.Data = reshape( ...
            inputData, size(inputData, 1), ...
            numTimeSamples * numTrials);
        concatenatedContext.TrialIndex = 1;
        concatenatedContext.TrialCount = numTrials;
        callContexts = {concatenatedContext};
        trialIndices = 1;
    else
        error('SEAL:AlgorithmRunner:UnsupportedTrialMode', ...
            'Unsupported TrialMode "%s".', trialMode);
    end

    plans = cell(1, numel(callContexts));
    for callIndex = 1:numel(callContexts)
        plans{callIndex} = seal_planAlgorithmInvocation( ...
            spec.ID, callContexts{callIndex}, parameterOverrides, ...
            'UnknownParameterPolicy', ...
                parser.Results.UnknownParameterPolicy, ...
            'TrialIndex', trialIndices(callIndex), ...
            'TrialCount', numTrials);
    end

    result = localBaseResult( ...
        spec, trialMode, numTrials, inputDataSize, ...
        plans, initialContextReport);
    if dryRun
        result.Status = 'planned';
        result.OutputLayout = plans{1}.OutputContract;
        result.OutputMetadata = result.OutputLayout;
        result.TrialOutputLayouts = cellfun( ...
            @(plan) plan.OutputContract, plans, ...
            'UniformOutput', false);
        return;
    end

    executions = cell(1, numel(plans));
    started = tic;
    for callIndex = 1:numel(plans)
        executions{callIndex} = seal_executeAlgorithmPlan( ...
            plans{callIndex}, 'ValidateOutput', validateOutput);
    end
    elapsedSeconds = toc(started);

    if isTrialData && strcmp(trialMode, 'independent')
        rawSources = cellfun( ...
            @(execution) execution.RawSource, executions, ...
            'UniformOutput', false);
        localRequireMatchingTrialOutputs(rawSources, spec.ID);
        rawSource = cat(3, rawSources{:});
        solverInfo = cellfun( ...
            @(execution) execution.SolverInfo, executions, ...
            'UniformOutput', false);
    elseif isTrialData && strcmp(trialMode, 'concatenate')
        concatenatedSource = executions{1}.RawSource;
        if size(concatenatedSource, 2) ~= numTimeSamples * numTrials
            error('SEAL:AlgorithmRunner:ConcatenatedOutputTimeMismatch', ...
                ['Algorithm "%s" returned %d time samples for an ' ...
                 'explicitly concatenated input that requires %d.'], ...
                spec.ID, size(concatenatedSource, 2), ...
                numTimeSamples * numTrials);
        end
        rawSource = reshape( ...
            concatenatedSource, size(concatenatedSource, 1), ...
            numTimeSamples, numTrials);
        solverInfo = executions{1}.SolverInfo;
    else
        rawSource = executions{1}.RawSource;
        solverInfo = executions{1}.SolverInfo;
    end

    if validateOutput
        finalOutputLayout = seal_validateAlgorithmOutput( ...
            spec, plans{1}.ResolvedParameters, ...
            normalizedContext, rawSource);
    else
        finalOutputLayout = seal_resolveAlgorithmOutputLayout( ...
            spec, plans{1}.ResolvedParameters, ...
            normalizedContext, rawSource);
    end

    result.Status = 'completed';
    result.Source = rawSource;
    result.RawSource = rawSource;
    result.SolverInfo = solverInfo;
    result.OutputMetadata = finalOutputLayout;
    result.OutputLayout = finalOutputLayout;
    result.TrialOutputLayouts = cellfun( ...
        @(execution) execution.OutputMetadata, executions, ...
        'UniformOutput', false);
    result.Executions = executions;
    result.ElapsedSeconds = elapsedSeconds;
end


function result = localBaseResult( ...
        spec, trialMode, trialCount, inputDataSize, plans, contextReport)
    result = struct();
    result.SchemaVersion = 'phase2-runner-v1';
    result.AlgorithmID = spec.ID;
    result.SpecVersion = spec.Version;
    result.Status = 'planned';
    result.TrialMode = trialMode;
    result.TrialCount = trialCount;
    result.InputDataSize = inputDataSize;
    result.ResolvedParameters = plans{1}.ResolvedParameters;
    result.ParameterReport = plans{1}.ParameterReport;
    result.ContextReport = contextReport;
    result.Source = [];
    result.RawSource = [];
    result.SolverInfo = [];
    result.OutputMetadata = [];
    result.OutputLayout = [];
    result.TrialOutputLayouts = {};
    result.InvocationPlans = plans;
    result.Executions = {};
    result.RawSourceModified = false;
    result.ElapsedSeconds = 0;
end


function trialMode = localResolveTrialMode(requestedMode, context)
    if isempty(requestedMode)
        trialMode = '';
        if isfield(context, 'Options') && ...
                isstruct(context.Options) && ...
                isscalar(context.Options) && ...
                isfield(context.Options, 'TrialMode')
            trialMode = context.Options.TrialMode;
        end
        if isempty(trialMode)
            trialMode = 'independent';
        end
    else
        trialMode = requestedMode;
    end

    if isstring(trialMode)
        if ~isscalar(trialMode)
            error('SEAL:AlgorithmRunner:InvalidTrialMode', ...
                'TrialMode must be scalar text.');
        end
        trialMode = char(trialMode);
    end
    if ~(ischar(trialMode) && isrow(trialMode))
        error('SEAL:AlgorithmRunner:InvalidTrialMode', ...
            'TrialMode must be scalar text.');
    end
    trialMode = lower(strtrim(trialMode));
    supported = {'independent', 'concatenate', 'reject'};
    if ~any(strcmp(trialMode, supported))
        error('SEAL:AlgorithmRunner:UnsupportedTrialMode', ...
            ['TrialMode must be independent, concatenate, or reject, ' ...
             'not "%s".'], trialMode);
    end
end


function localRequireMatchingTrialOutputs(rawSources, algorithmID)
    referenceSize = size(rawSources{1});
    for index = 2:numel(rawSources)
        if ~isequal(size(rawSources{index}), referenceSize)
            error('SEAL:AlgorithmRunner:InconsistentTrialOutputSize', ...
                ['Algorithm "%s" returned inconsistent output sizes ' ...
                 'across independent trials.'], algorithmID);
        end
    end
end


function result = localIsLogicalScalar(value)
    result = (islogical(value) && isscalar(value)) || ...
        (isnumeric(value) && isscalar(value) && isfinite(value) && ...
        any(value == [0, 1]));
end
