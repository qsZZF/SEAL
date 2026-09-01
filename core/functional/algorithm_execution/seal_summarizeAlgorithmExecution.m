function summary = seal_summarizeAlgorithmExecution(runResult, varargin)
%SEAL_SUMMARIZEALGORITHMEXECUTION Create persistence-safe runner metadata.
%   SUMMARY = SEAL_SUMMARIZEALGORITHMEXECUTION(RUNRESULT) retains execution
%   provenance without copying invocation plans, sensor data, leadfields, or
%   full solver metadata into project and Quick result files.
%
%   Name-value options:
%       ProjectionInfo - output of seal_projectSourceToLocations
%       AdaptationInfo - output of seal_adaptLegacyAlgorithmInputs

    if ~(isstruct(runResult) && isscalar(runResult))
        error('SEAL:ExecutionSummary:InvalidRunResult', ...
            'runResult must be a scalar struct.');
    end
    required = {'SchemaVersion', 'AlgorithmID', 'SpecVersion', ...
        'Status', 'TrialMode', 'TrialCount', 'ResolvedParameters', ...
        'ParameterReport', 'ContextReport', 'OutputMetadata', ...
        'ElapsedSeconds', 'RawSource', 'SolverInfo'};
    missing = setdiff(required, fieldnames(runResult));
    if ~isempty(missing)
        error('SEAL:ExecutionSummary:InvalidRunResult', ...
            'runResult is missing fields: %s.', strjoin(missing, ', '));
    end

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'ProjectionInfo', struct(), ...
        @localIsScalarStruct);
    addParameter(parser, 'AdaptationInfo', struct(), ...
        @localIsScalarStruct);
    parse(parser, varargin{:});

    prepareInfo = struct();
    if isfield(runResult, 'InvocationPlans') && ...
            ~isempty(runResult.InvocationPlans)
        plans = runResult.InvocationPlans;
        if iscell(plans)
            firstPlan = plans{1};
        else
            firstPlan = plans(1);
        end
        if isstruct(firstPlan) && isfield(firstPlan, 'PrepareInfo')
            prepareInfo = firstPlan.PrepareInfo;
        end
    end

    summary = struct();
    summary.SchemaVersion = 'phase3-execution-summary-v1';
    summary.RunnerSchemaVersion = runResult.SchemaVersion;
    summary.AlgorithmID = runResult.AlgorithmID;
    summary.SpecVersion = runResult.SpecVersion;
    summary.Status = runResult.Status;
    summary.TrialMode = runResult.TrialMode;
    summary.TrialCount = runResult.TrialCount;
    summary.ResolvedParameters = runResult.ResolvedParameters;
    summary.ParameterReport = ...
        localWithoutField(runResult.ParameterReport, 'SolverParameters');
    summary.ContextReport = runResult.ContextReport;
    summary.PrepareInfo = prepareInfo;
    summary.OutputMetadata = runResult.OutputMetadata;
    summary.ProjectionInfo = parser.Results.ProjectionInfo;
    summary.AdaptationInfo = parser.Results.AdaptationInfo;
    summary.ElapsedSeconds = runResult.ElapsedSeconds;
    summary.RawSourceSize = size(runResult.RawSource);
    summary.SolverInfoSummary = ...
        localSolverInfoSummary(runResult.SolverInfo);
    summary.FullInvocationPlansPersisted = false;
    summary.FullSolverInfoPersisted = false;

    optionalProvenance = { ...
        'ExecutionPolicy', ...
        'ExecutionPolicyReport', ...
        'WhiteningInfo'};
    for fieldIndex = 1:numel(optionalProvenance)
        fieldName = optionalProvenance{fieldIndex};
        if isfield(runResult, fieldName)
            summary.(fieldName) = runResult.(fieldName);
        end
    end
end


function summary = localSolverInfoSummary(value)
    summary = struct();
    summary.Class = class(value);
    summary.Size = size(value);
    summary.IsCellPerTrial = iscell(value);
    summary.TrialEntryCount = 0;
    summary.Fields = {};
    if iscell(value)
        summary.TrialEntryCount = numel(value);
        nonempty = find(~cellfun(@isempty, value), 1, 'first');
        if ~isempty(nonempty) && isstruct(value{nonempty})
            summary.Fields = reshape( ...
                fieldnames(value{nonempty}), 1, []);
        end
    elseif isstruct(value)
        summary.Fields = reshape(fieldnames(value), 1, []);
    end
end


function structure = localWithoutField(structure, fieldName)
    if isstruct(structure) && isscalar(structure) && ...
            isfield(structure, fieldName)
        structure = rmfield(structure, fieldName);
    end
end


function result = localIsScalarStruct(value)
    result = isstruct(value) && isscalar(value);
end
