function plan = seal_planAlgorithmInvocation( ...
        algorithmIdentifier, context, parameterOverrides, varargin)
%SEAL_PLANALGORITHMINVOCATION Build one explicit solver invocation.
%   PLAN = SEAL_PLANALGORITHMINVOCATION(ID, CONTEXT, OVERRIDES) resolves the
%   registry specification, normalizes framework inputs, resolves algorithm
%   parameters, applies the registered prepare hook, and records the exact
%   positional and name-value arguments for one solver call. The solver is
%   not executed.
%
%   Name-value options:
%       UnknownParameterPolicy - error (default), ignore, warn, or preserve
%       TrialIndex             - one-based trial index recorded in the plan
%       TrialCount             - total number of trials recorded in the plan
%
%   CONTEXT.Data must describe the data for this invocation. A caller that
%   manages three-dimensional data must pass one trial or an explicitly
%   concatenated two-dimensional matrix.

    if nargin < 1
        error('SEAL:AlgorithmRunner:MissingAlgorithm', ...
            'An algorithm identifier is required.');
    end
    if nargin < 2
        error('SEAL:AlgorithmRunner:MissingContext', ...
            'An algorithm execution context is required.');
    end
    if nargin < 3 || isempty(parameterOverrides)
        parameterOverrides = struct();
    end

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'UnknownParameterPolicy', 'error');
    addParameter(parser, 'TrialIndex', 1, @localIsPositiveInteger);
    addParameter(parser, 'TrialCount', 1, @localIsPositiveInteger);
    parse(parser, varargin{:});

    trialIndex = double(parser.Results.TrialIndex);
    trialCount = double(parser.Results.TrialCount);
    if trialIndex > trialCount
        error('SEAL:AlgorithmRunner:InvalidTrialIndex', ...
            'TrialIndex (%d) cannot exceed TrialCount (%d).', ...
            trialIndex, trialCount);
    end

    try
        spec = seal_getAlgorithmSpec(algorithmIdentifier);
    catch exception
        wrapped = MException( ...
            'SEAL:AlgorithmRunner:UnknownAlgorithm', ...
            'The requested algorithm could not be resolved from the catalog.');
        wrapped = addCause(wrapped, exception);
        throwAsCaller(wrapped);
    end

    [normalizedContext, contextReport] = ...
        seal_normalizeAlgorithmContext(context, spec);
    if ~ismatrix(normalizedContext.Data)
        error('SEAL:AlgorithmRunner:PlanRequiresSingleInvocationData', ...
            ['seal_planAlgorithmInvocation describes one solver call; ' ...
             'Context.Data must therefore be two-dimensional. Use ' ...
             'seal_runAlgorithm to apply a trial policy to 3-D data.']);
    end

    localValidateCapabilities(spec, normalizedContext);
    localRequireSolver(spec);

    [resolvedParameters, parameterReport] = ...
        seal_resolveAlgorithmParameters( ...
            spec, parameterOverrides, ...
            'UnknownParameterPolicy', ...
            parser.Results.UnknownParameterPolicy);
    solverParameters = parameterReport.SolverParameters;

    prepareInfo = struct( ...
        'Applied', false, ...
        'Function', '', ...
        'Details', struct());
    prepareName = localCallableName( ...
        spec.Execution.Prepare, 'Execution.Prepare');
    if ~isempty(prepareName)
        localRequireCallable(prepareName, 'prepare hook');
        try
            [normalizedContext, solverParameters, details] = ...
                feval(prepareName, spec, normalizedContext, ...
                    solverParameters);
        catch exception
            wrapped = MException( ...
                'SEAL:AlgorithmRunner:PreparationFailed', ...
                ['Preparation failed for algorithm "%s" using ' ...
                 'hook "%s".'], spec.ID, prepareName);
            wrapped = addCause(wrapped, exception);
            throwAsCaller(wrapped);
        end
        if ~(isstruct(normalizedContext) && isscalar(normalizedContext))
            error('SEAL:AlgorithmRunner:InvalidPreparedContext', ...
                'Prepare hook "%s" did not return a scalar context.', ...
                prepareName);
        end
        if ~(isstruct(solverParameters) && isscalar(solverParameters))
            error('SEAL:AlgorithmRunner:InvalidPreparedParameters', ...
                ['Prepare hook "%s" did not return a scalar solver ' ...
                 'parameter struct.'], prepareName);
        end
        if isempty(details)
            details = struct();
        end
        prepareInfo.Applied = true;
        prepareInfo.Function = prepareName;
        prepareInfo.Details = details;
    end

    [positionalNames, positionalArguments] = ...
        localPositionalArguments(spec, normalizedContext);
    [nameValueNames, nameValueArguments, nameValueSources] = ...
        localNameValueArguments( ...
            spec, normalizedContext, solverParameters, parameterReport);

    outputContract = seal_resolveAlgorithmOutputLayout( ...
        spec, resolvedParameters, normalizedContext, []);

    executionMode = localTextField( ...
        spec.Execution, 'Mode', 'standard');
    plan = struct();
    plan.SchemaVersion = 'phase2-invocation-v1';
    plan.AlgorithmID = spec.ID;
    plan.SpecVersion = spec.Version;
    plan.Solver = spec.Execution.Solver;
    plan.ExecutionMode = executionMode;
    plan.CustomInvoker = spec.Execution.Invoker;
    plan.Prepare = prepareName;
    plan.OutputAdapter = localCallableName( ...
        spec.Execution.OutputAdapter, 'Execution.OutputAdapter');
    plan.OutputCount = spec.Execution.OutputCount;
    plan.SourceOutputIndex = spec.Execution.SourceOutputIndex;
    plan.MetadataOutputIndex = spec.Execution.MetadataOutputIndex;
    plan.PositionalInputNames = positionalNames;
    plan.PositionalArguments = positionalArguments;
    plan.NameValueNames = nameValueNames;
    plan.NameValueArguments = nameValueArguments;
    plan.NameValueSources = nameValueSources;
    plan.ResolvedParameters = resolvedParameters;
    plan.SolverParameters = solverParameters;
    parameterReport.SolverParameters = solverParameters;
    plan.ParameterReport = parameterReport;
    plan.Context = normalizedContext;
    plan.ContextReport = contextReport;
    plan.ContextSummary = localContextSummary(normalizedContext);
    plan.PrepareInfo = prepareInfo;
    plan.OutputContract = outputContract;
    plan.TrialIndex = trialIndex;
    plan.TrialCount = trialCount;
end


function localValidateCapabilities(spec, context)
    if isfield(spec, 'Capabilities') && ...
            isfield(spec.Capabilities, 'Orientations') && ...
            ~isempty(spec.Capabilities.Orientations) && ...
            ~any(context.NumOrientations == ...
                spec.Capabilities.Orientations)
        error('SEAL:AlgorithmRunner:UnsupportedOrientationCount', ...
            ['Algorithm "%s" does not declare support for ' ...
             'NumOrientations=%d.'], ...
            spec.ID, context.NumOrientations);
    end
end


function localRequireSolver(spec)
    solverName = localCallableName( ...
        spec.Execution.Solver, 'Execution.Solver');
    if isempty(solverName) || exist(solverName, 'file') == 0
        error('SEAL:AlgorithmRunner:SolverUnavailable', ...
            'Solver "%s" for algorithm "%s" is not available on the path.', ...
            solverName, spec.ID);
    end
end


function localRequireCallable(callableName, role)
    if exist(callableName, 'file') == 0 && ...
            exist(callableName, 'builtin') == 0
        error('SEAL:AlgorithmRunner:CallableUnavailable', ...
            'Registered %s "%s" is not available on the path.', ...
            role, callableName);
    end
end


function [names, arguments] = localPositionalArguments(spec, context)
    names = reshape(spec.Execution.PositionalInputs, 1, []);
    arguments = cell(1, numel(names));
    for index = 1:numel(names)
        fieldName = names{index};
        if ~isfield(context, fieldName) || isempty(context.(fieldName))
            error('SEAL:AlgorithmRunner:MissingPositionalInput', ...
                ['Algorithm "%s" requires context field "%s" as ' ...
                 'a positional solver input.'], spec.ID, fieldName);
        end
        arguments{index} = context.(fieldName);
    end
end


function [names, values, sources] = localNameValueArguments( ...
        spec, context, solverParameters, parameterReport)
    names = {};
    values = {};
    sources = {};
    usedSolverFields = {};

    for parameterIndex = 1:numel(spec.Parameters)
        parameter = spec.Parameters(parameterIndex);
        if ~parameter.PassToSolver
            continue;
        end
        solverName = parameter.SolverName;
        if isempty(solverName)
            solverName = parameter.Key;
        end
        if ~isfield(solverParameters, solverName)
            error('SEAL:AlgorithmRunner:MissingPreparedParameter', ...
                ['Prepared solver parameters for algorithm "%s" are ' ...
                 'missing "%s".'], spec.ID, solverName);
        end
        names{end + 1} = solverName; %#ok<AGROW>
        values{end + 1} = solverParameters.(solverName); %#ok<AGROW>
        if any(strcmp(parameterReport.ProvidedKeys, parameter.Key))
            provenance = 'override';
        else
            provenance = 'default';
        end
        sourceDescription = sprintf( ...
            'parameter:%s:%s', parameter.Key, provenance);
        sources{end + 1} = sourceDescription; %#ok<AGROW>
        usedSolverFields{end + 1} = solverName; %#ok<AGROW>
    end

    % A preserve policy may deliberately add registered-unknown solver
    % parameters. Keep them deterministic by appending their struct order.
    solverFields = fieldnames(solverParameters);
    for fieldIndex = 1:numel(solverFields)
        fieldName = solverFields{fieldIndex};
        if any(strcmpi(usedSolverFields, fieldName))
            continue;
        end
        names{end + 1} = fieldName; %#ok<AGROW>
        values{end + 1} = solverParameters.(fieldName); %#ok<AGROW>
        sourceDescription = sprintf( ...
            'parameter:%s:preserved', fieldName);
        sources{end + 1} = sourceDescription; %#ok<AGROW>
    end

    contextNames = reshape(spec.Execution.ContextNameValues, 1, []);
    for contextIndex = 1:numel(contextNames)
        fieldName = contextNames{contextIndex};
        if ~isfield(context, fieldName)
            error('SEAL:AlgorithmRunner:MissingContextNameValue', ...
                ['Algorithm "%s" requires context field "%s" as a ' ...
                 'solver name-value input.'], spec.ID, fieldName);
        end
        if any(strcmpi(names, fieldName))
            error('SEAL:AlgorithmRunner:DuplicateNameValue', ...
                ['Solver name-value "%s" is declared by both an ' ...
                 'algorithm parameter and the execution context.'], ...
                fieldName);
        end
        names{end + 1} = fieldName; %#ok<AGROW>
        values{end + 1} = context.(fieldName); %#ok<AGROW>
        sourceDescription = sprintf('context:%s', fieldName);
        sources{end + 1} = sourceDescription; %#ok<AGROW>
    end

    lowerNames = cellfun( ...
        @lower, names, 'UniformOutput', false);
    if numel(unique(lowerNames)) ~= numel(names)
        error('SEAL:AlgorithmRunner:DuplicateNameValue', ...
            'The invocation contains case-insensitively duplicate names.');
    end
end


function summary = localContextSummary(context)
    summary = struct();
    summary.DataSize = size(context.Data);
    summary.LeadfieldSize = size(context.Leadfield);
    summary.NumOrientations = context.NumOrientations;
    summary.NumLocations = size(context.Leadfield, 2) / ...
        context.NumOrientations;
    if isfield(context, 'NoiseCovariance')
        summary.NoiseCovarianceSize = size(context.NoiseCovariance);
    else
        summary.NoiseCovarianceSize = [];
    end
    summary.Fields = reshape(fieldnames(context), 1, []);
end


function value = localTextField(structure, fieldName, fallback)
    if isfield(structure, fieldName)
        value = structure.(fieldName);
    else
        value = fallback;
    end
    if isstring(value)
        if ~isscalar(value)
            error('SEAL:AlgorithmRunner:InvalidSpecification', ...
                '%s must be scalar text.', fieldName);
        end
        value = char(value);
    end
    if ~(ischar(value) && (isrow(value) || isempty(value)))
        error('SEAL:AlgorithmRunner:InvalidSpecification', ...
            '%s must be scalar text.', fieldName);
    end
    value = lower(strtrim(value));
end


function name = localCallableName(value, fieldName)
    if isempty(value)
        name = '';
    elseif isa(value, 'function_handle')
        name = func2str(value);
    elseif ischar(value) && (isrow(value) || isempty(value))
        name = value;
    elseif isstring(value) && isscalar(value)
        name = char(value);
    else
        error('SEAL:AlgorithmRunner:InvalidSpecification', ...
            '%s must be empty, scalar text, or a function handle.', ...
            fieldName);
    end
end


function result = localIsPositiveInteger(value)
    result = isnumeric(value) && isreal(value) && isscalar(value) && ...
        isfinite(value) && value >= 1 && value == fix(value);
end
