function batch = seal_executeBatchTask(task, context, varargin)
%SEAL_EXECUTEBATCHTASK Execute one folder-batch recipe step.
%   BATCH = SEAL_EXECUTEBATCHTASK(TASK, CONTEXT) accepts a task with
%   AlgorithmName (or Algorithm) and an optional Parameters struct, adapts
%   legacy result metadata, and executes the registered algorithm through
%   the shared execution-policy pipeline.
%
%   Direct calls retain the legacy_batch profile unless the task or caller
%   supplies an ExecutionPolicy. A caller TrialMode takes precedence over
%   a task TrialMode, and either explicitly overrides the policy profile.
%   With LegacyConcatenateOutput=true, restored runner trial boundaries are
%   flattened again only at this persistence boundary.
%
%   Name-value options:
%       ExecutionPolicy           - profile name or policy struct
%       TrialMode                - '', independent, concatenate, or reject
%       LegacyConcatenateOutput  - [] (use policy), true, or false
%       DryRun                   - false (default)
%       ValidateOutput           - true (default)
%       UnknownParameterPolicy   - error (default)

    if ~(isstruct(task) && isscalar(task))
        error('SEAL:BatchTask:InvalidTask', ...
            'task must be a scalar struct.');
    end
    if ~(isstruct(context) && isscalar(context))
        error('SEAL:BatchTask:InvalidContext', ...
            'context must be a scalar struct.');
    end

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'ExecutionPolicy', []);
    addParameter(parser, 'TrialMode', '');
    addParameter(parser, 'LegacyConcatenateOutput', [], ...
        @localIsEmptyOrLogicalScalar);
    addParameter(parser, 'DryRun', false, @localIsLogicalScalar);
    addParameter(parser, 'ValidateOutput', true, ...
        @localIsLogicalScalar);
    addParameter(parser, 'UnknownParameterPolicy', 'error');
    parse(parser, varargin{:});

    algorithmIdentifier = localAlgorithmIdentifier(task);
    legacyParameters = localTaskParameters(task);
    taskTrialMode = localTaskTrialMode(task, legacyParameters);
    [taskPolicy, legacyParameters] = ...
        localTaskExecutionPolicy(task, legacyParameters);
    [context, overrides, adaptation] = ...
        seal_adaptLegacyAlgorithmInputs( ...
            algorithmIdentifier, context, legacyParameters);

    requestedPolicy = parser.Results.ExecutionPolicy;
    if isempty(requestedPolicy)
        requestedPolicy = taskPolicy;
    end
    if isempty(requestedPolicy)
        requestedPolicy = 'legacy_batch';
    end
    resolvedPolicy = seal_resolveExecutionPolicy(requestedPolicy);

    requestedMode = parser.Results.TrialMode;
    if isempty(requestedMode)
        requestedMode = taskTrialMode;
    end
    if ~isempty(requestedMode)
        resolvedPolicy.TrialMode = requestedMode;
        resolvedPolicy = seal_resolveExecutionPolicy(resolvedPolicy);
    end

    execution = seal_executeAlgorithmWithPolicy( ...
        algorithmIdentifier, context, overrides, resolvedPolicy, ...
        'DryRun', parser.Results.DryRun, ...
        'ValidateOutput', parser.Results.ValidateOutput, ...
        'UnknownParameterPolicy', ...
            parser.Results.UnknownParameterPolicy);

    legacyConcatenateOutput = ...
        parser.Results.LegacyConcatenateOutput;
    if isempty(legacyConcatenateOutput)
        legacyConcatenateOutput = ...
            execution.ExecutionPolicy.LegacyConcatenateOutput;
    else
        legacyConcatenateOutput = logical(legacyConcatenateOutput);
    end

    sourceEstimate = execution.SourceEstimate;
    projection = execution.ProjectionInfo;
    if ~logical(parser.Results.DryRun)
        inputDataSize = ...
            execution.ExecutionPolicyReport.InputDataSize;
        inputWasEpoched = numel(inputDataSize) >= 3 && ...
            inputDataSize(3) > 1;
        if legacyConcatenateOutput && ...
                inputWasEpoched && ...
                strcmp(execution.TrialMode, 'concatenate')
            sourceEstimate = reshape( ...
                sourceEstimate, size(sourceEstimate, 1), []);
            projection.PersistenceShape = ...
                'legacy_time_concatenated_2d';
            projection.OutputSize = size(sourceEstimate);
        else
            projection.PersistenceShape = ...
                'runner_trial_shape';
        end
    end

    executionSummary = execution.ExecutionSummary;
    executionSummary.ProjectionInfo = projection;
    executionSummary.AdaptationInfo = adaptation;

    batch = struct();
    batch.SchemaVersion = 'phase3-batch-task-v1';
    batch.AlgorithmID = execution.AlgorithmID;
    batch.SourceEstimate = sourceEstimate;
    batch.RawSource = execution.RawSource;
    batch.SolverInfo = execution.SolverInfo;
    batch.ResolvedParameters = execution.ResolvedParameters;
    batch.OutputMetadata = execution.OutputMetadata;
    batch.ProjectionInfo = projection;
    batch.AdaptationInfo = adaptation;
    batch.ExecutionPolicy = execution.ExecutionPolicy;
    batch.ExecutionPolicyReport = execution.ExecutionPolicyReport;
    batch.WhiteningInfo = execution.WhiteningInfo;
    batch.ExecutionSummary = executionSummary;
    batch.TrialMode = execution.TrialMode;
    batch.TrialCount = execution.TrialCount;
    batch.RunnerResult = execution.RunnerResult;
    batch.RunResult = execution.RunResult;
end


function identifier = localAlgorithmIdentifier(task)
    candidates = {'AlgorithmName', 'Algorithm', 'Algrithm'};
    for index = 1:numel(candidates)
        [value, found] = localField(task, candidates{index});
        if found && localIsTextScalar(value) && ...
                ~isempty(strtrim(char(value)))
            identifier = char(value);
            return;
        end
    end
    error('SEAL:BatchTask:MissingAlgorithm', ...
        'task must define AlgorithmName or Algorithm.');
end


function parameters = localTaskParameters(task)
    [parameters, found] = localField(task, 'Parameters');
    if ~found || isempty(parameters)
        parameters = struct();
    end
    if ~(isstruct(parameters) && isscalar(parameters))
        error('SEAL:BatchTask:InvalidParameters', ...
            'task.Parameters must be a scalar struct.');
    end
end


function trialMode = localTaskTrialMode(task, parameters)
    trialMode = '';
    [value, found] = localField(task, 'TrialMode');
    if found && ~isempty(value)
        trialMode = value;
        return;
    end
    [value, found] = localField(parameters, 'TrialMode');
    if found && ~isempty(value)
        trialMode = value;
    end
end


function [policy, parameters] = ...
        localTaskExecutionPolicy(task, parameters)
    policy = [];
    [value, found] = localField(task, 'ExecutionPolicy');
    if found && ~isempty(value)
        policy = value;
    end

    [parameterValue, parameterFound, parameterName] = ...
        localFieldWithName(parameters, 'ExecutionPolicy');
    if parameterFound
        parameters = rmfield(parameters, parameterName);
        if isempty(policy) && ~isempty(parameterValue)
            policy = parameterValue;
        end
    end
end


function [value, found] = localField(structure, fieldName)
    value = [];
    found = false;
    names = fieldnames(structure);
    match = find(strcmpi(names, fieldName), 1, 'first');
    if ~isempty(match)
        value = structure.(names{match});
        found = true;
    end
end


function [value, found, actualName] = ...
        localFieldWithName(structure, fieldName)
    value = [];
    found = false;
    actualName = '';
    names = fieldnames(structure);
    match = find(strcmpi(names, fieldName), 1, 'first');
    if ~isempty(match)
        actualName = names{match};
        value = structure.(actualName);
        found = true;
    end
end


function result = localIsLogicalScalar(value)
    result = (islogical(value) && isscalar(value)) || ...
        (isnumeric(value) && isreal(value) && ...
         isscalar(value) && isfinite(value) && ...
         any(value == [0, 1]));
end


function result = localIsEmptyOrLogicalScalar(value)
    result = isempty(value) || localIsLogicalScalar(value);
end


function result = localIsTextScalar(value)
    result = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value));
end
