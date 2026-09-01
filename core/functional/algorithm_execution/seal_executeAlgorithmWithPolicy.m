function execution = seal_executeAlgorithmWithPolicy( ...
        algorithmIdentifier, context, parameterOverrides, ...
        requestedPolicy, varargin)
%SEAL_EXECUTEALGORITHMWITHPOLICY Prepare, run, and project one algorithm.
%   EXECUTION = SEAL_EXECUTEALGORITHMWITHPOLICY(
%   ID, CONTEXT, OVERRIDES, POLICY) resolves POLICY, applies its sensor
%   coordinate and trial-handling rules to CONTEXT, executes the registered
%   algorithm, and explicitly projects component-level solver output to
%   source locations.
%
%   Name-value options:
%       DryRun                 - plan without invoking the solver
%       ValidateOutput        - validate registered output rows
%       UnknownParameterPolicy - error, ignore, warn, or preserve
%
%   The returned ExecutionPolicyReport and WhiteningInfo are compact
%   provenance records. Numerical whitening matrices are intentionally not
%   included in EXECUTION or its persistence-safe ExecutionSummary.

    if nargin < 2
        error('SEAL:PolicyExecution:MissingInputs', ...
            ['An algorithm identifier and execution context ' ...
             'are required.']);
    end
    if nargin < 3 || isempty(parameterOverrides)
        parameterOverrides = struct();
    end
    if nargin < 4
        requestedPolicy = [];
    end

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'DryRun', false, @localIsLogicalScalar);
    addParameter(parser, 'ValidateOutput', true, ...
        @localIsLogicalScalar);
    addParameter(parser, 'UnknownParameterPolicy', 'error');
    parse(parser, varargin{:});

    context = localPreserveMneDepthLeadfield( ...
        algorithmIdentifier, context);
    [preparedContext, policyReport] = ...
        seal_prepareExecutionContext(context, requestedPolicy);
    resolvedPolicy = policyReport.ExecutionPolicy;

    runResult = seal_runAlgorithm( ...
        algorithmIdentifier, preparedContext, parameterOverrides, ...
        'TrialMode', resolvedPolicy.TrialMode, ...
        'DryRun', parser.Results.DryRun, ...
        'ValidateOutput', parser.Results.ValidateOutput, ...
        'UnknownParameterPolicy', ...
            parser.Results.UnknownParameterPolicy);

    runResult.ExecutionPolicy = resolvedPolicy;
    runResult.ExecutionPolicyReport = policyReport;
    runResult.WhiteningInfo = policyReport.WhiteningInfo;

    sourceEstimate = [];
    projectionInfo = struct();
    if ~logical(parser.Results.DryRun)
        [sourceEstimate, projectionInfo] = ...
            seal_projectSourceToLocations( ...
                runResult.RawSource, runResult.OutputMetadata);
    end

    executionSummary = seal_summarizeAlgorithmExecution( ...
        runResult, 'ProjectionInfo', projectionInfo);

    execution = struct();
    execution.SchemaVersion = 'phase4-policy-execution-v1';
    execution.AlgorithmID = runResult.AlgorithmID;
    execution.SourceEstimate = sourceEstimate;
    execution.RawSource = runResult.RawSource;
    execution.SolverInfo = runResult.SolverInfo;
    execution.ResolvedParameters = runResult.ResolvedParameters;
    execution.OutputMetadata = runResult.OutputMetadata;
    execution.ProjectionInfo = projectionInfo;
    execution.ExecutionPolicy = resolvedPolicy;
    execution.ExecutionPolicyReport = policyReport;
    execution.WhiteningInfo = policyReport.WhiteningInfo;
    execution.ExecutionSummary = executionSummary;
    execution.TrialMode = runResult.TrialMode;
    execution.TrialCount = runResult.TrialCount;
    execution.RunnerResult = runResult;
    execution.RunResult = runResult;
end


function context = localPreserveMneDepthLeadfield( ...
        algorithmIdentifier, context)
    if ~(isstruct(context) && isscalar(context))
        return;
    end
    canonicalID = seal_normalizeAlgorithmID(algorithmIdentifier);
    if ~strcmp(canonicalID, 'MNE')
        return;
    end

    names = fieldnames(context);
    depthMatch = find(strcmpi( ...
        names, 'DepthLeadfield'), 1, 'first');
    if ~isempty(depthMatch) && ...
            ~isempty(context.(names{depthMatch}))
        return;
    end

    leadfieldMatch = find(strcmpi( ...
        names, 'Leadfield'), 1, 'first');
    if ~isempty(leadfieldMatch) && ...
            isempty(context.(names{leadfieldMatch}))
        leadfieldMatch = [];
    end
    if isempty(leadfieldMatch)
        leadfieldMatch = find(strcmpi(names, 'L'), 1, 'first');
    end
    if ~isempty(leadfieldMatch) && ...
            ~isempty(context.(names{leadfieldMatch}))
        context.DepthLeadfield = ...
            context.(names{leadfieldMatch});
    end
end


function result = localIsLogicalScalar(value)
    result = (islogical(value) && isscalar(value)) || ...
        (isnumeric(value) && isreal(value) && ...
         isscalar(value) && isfinite(value) && ...
         any(value == [0, 1]));
end
