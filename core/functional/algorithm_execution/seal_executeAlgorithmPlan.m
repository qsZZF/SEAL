function execution = seal_executeAlgorithmPlan(plan, varargin)
%SEAL_EXECUTEALGORITHMPLAN Execute and validate one prepared invocation.
%   EXECUTION = SEAL_EXECUTEALGORITHMPLAN(PLAN) executes the exact solver
%   call described by seal_planAlgorithmInvocation and retains both the raw
%   source estimate and the solver's metadata output.
%
%   Name-value option:
%       ValidateOutput - validate registered row semantics (default true)

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'ValidateOutput', true, @localIsLogicalScalar);
    parse(parser, varargin{:});
    validateOutput = logical(parser.Results.ValidateOutput);

    localValidatePlan(plan);
    localCheckCancellation(plan, 'before');

    callArguments = plan.PositionalArguments;
    for index = 1:numel(plan.NameValueNames)
        callArguments{end + 1} = plan.NameValueNames{index}; %#ok<AGROW>
        callArguments{end + 1} = ...
            plan.NameValueArguments{index}; %#ok<AGROW>
    end

    outputs = cell(1, plan.OutputCount);
    started = tic;
    try
        if strcmp(plan.ExecutionMode, 'standard')
            [outputs{:}] = feval(plan.Solver, callArguments{:});
        elseif strcmp(plan.ExecutionMode, 'custom')
            customInvoker = localCallableName(plan.CustomInvoker);
            if isempty(customInvoker)
                error('SEAL:AlgorithmRunner:MissingCustomInvoker', ...
                    'A custom execution plan has no CustomInvoker.');
            end
            [outputs{:}] = feval(customInvoker, plan);
        else
            error('SEAL:AlgorithmRunner:UnsupportedExecutionMode', ...
                'Unsupported execution mode "%s".', plan.ExecutionMode);
        end
    catch exception
        if localIsCancellation(exception)
            wrapped = MException( ...
                'SEAL:AlgorithmRunner:Cancelled', ...
                'Algorithm "%s" was cancelled during trial %d of %d.', ...
                plan.AlgorithmID, plan.TrialIndex, plan.TrialCount);
            wrapped = addCause(wrapped, exception);
            throwAsCaller(wrapped);
        end
        if strncmp(exception.identifier, 'SEAL:AlgorithmRunner:', 21)
            rethrow(exception);
        end
        wrapped = MException( ...
            'SEAL:AlgorithmRunner:SolverFailed', ...
            ['Algorithm "%s" failed in solver "%s" for trial ' ...
             '%d of %d.'], ...
            plan.AlgorithmID, plan.Solver, ...
            plan.TrialIndex, plan.TrialCount);
        wrapped = addCause(wrapped, exception);
        throwAsCaller(wrapped);
    end
    elapsedSeconds = toc(started);
    localCheckCancellation(plan, 'after');

    rawSource = outputs{plan.SourceOutputIndex};
    localValidateRawSource(rawSource, plan);

    solverInfo = [];
    if plan.MetadataOutputIndex > 0
        solverInfo = outputs{plan.MetadataOutputIndex};
    end

    adapterInfo = struct('Applied', false, 'Function', '', ...
        'Details', struct());
    if ~isempty(plan.OutputAdapter)
        adapterName = localCallableName(plan.OutputAdapter);
        try
            [rawSource, solverInfo, details] = feval( ...
                adapterName, rawSource, solverInfo, plan);
        catch exception
            wrapped = MException( ...
                'SEAL:AlgorithmRunner:OutputAdapterFailed', ...
                'Output adapter "%s" failed for algorithm "%s".', ...
                adapterName, plan.AlgorithmID);
            wrapped = addCause(wrapped, exception);
            throwAsCaller(wrapped);
        end
        localValidateRawSource(rawSource, plan);
        adapterInfo.Applied = true;
        adapterInfo.Function = adapterName;
        adapterInfo.Details = details;
    end

    if validateOutput
        outputLayout = seal_validateAlgorithmOutput( ...
            localSpec(plan.AlgorithmID), ...
            plan.ResolvedParameters, plan.Context, rawSource);
    else
        outputLayout = seal_resolveAlgorithmOutputLayout( ...
            localSpec(plan.AlgorithmID), ...
            plan.ResolvedParameters, plan.Context, rawSource);
    end

    execution = struct();
    execution.SchemaVersion = 'phase2-execution-v1';
    execution.AlgorithmID = plan.AlgorithmID;
    execution.TrialIndex = plan.TrialIndex;
    execution.TrialCount = plan.TrialCount;
    execution.RawSource = rawSource;
    execution.Source = rawSource;
    execution.SolverInfo = solverInfo;
    execution.OutputMetadata = outputLayout;
    execution.OutputAdapterInfo = adapterInfo;
    execution.RawSourceModified = adapterInfo.Applied;
    execution.ElapsedSeconds = elapsedSeconds;
end


function result = localIsCancellation(exception)
    identifier = exception.identifier;
    result = strcmp(identifier, 'SEAL:Cancelled') || ...
        strcmp(identifier, 'SEAL:AlgorithmRunner:Cancelled') || ...
        endsWith(identifier, ':Cancelled');
end


function localValidatePlan(plan)
    required = {'AlgorithmID', 'Solver', 'ExecutionMode', ...
        'OutputCount', 'SourceOutputIndex', 'MetadataOutputIndex', ...
        'PositionalArguments', 'NameValueNames', 'NameValueArguments', ...
        'ResolvedParameters', 'Context', 'TrialIndex', 'TrialCount'};
    if ~(isstruct(plan) && isscalar(plan))
        error('SEAL:AlgorithmRunner:InvalidPlan', ...
            'The invocation plan must be a scalar struct.');
    end
    missing = setdiff(required, fieldnames(plan));
    if ~isempty(missing)
        error('SEAL:AlgorithmRunner:InvalidPlan', ...
            'The invocation plan is missing fields: %s.', ...
            strjoin(missing, ', '));
    end
    if numel(plan.NameValueNames) ~= ...
            numel(plan.NameValueArguments)
        error('SEAL:AlgorithmRunner:InvalidPlan', ...
            'NameValueNames and NameValueArguments must have equal length.');
    end
end


function localCheckCancellation(plan, phase)
    if ~isfield(plan.Context, 'CancelCheck') || ...
            isempty(plan.Context.CancelCheck)
        return;
    end
    cancelCheck = plan.Context.CancelCheck;
    if ~isa(cancelCheck, 'function_handle')
        error('SEAL:AlgorithmRunner:InvalidCancellationCheck', ...
            'Context.CancelCheck must be a function handle.');
    end
    try
        cancelled = cancelCheck();
    catch exception
        wrapped = MException( ...
            'SEAL:AlgorithmRunner:CancellationCheckFailed', ...
            'The cancellation check failed %s algorithm execution.', ...
            phase);
        wrapped = addCause(wrapped, exception);
        throwAsCaller(wrapped);
    end
    if ~localIsLogicalScalar(cancelled)
        error('SEAL:AlgorithmRunner:InvalidCancellationResult', ...
            ['Context.CancelCheck must return a scalar logical value ' ...
             'or numeric 0/1.']);
    end
    if logical(cancelled)
        error('SEAL:AlgorithmRunner:Cancelled', ...
            'Algorithm "%s" was cancelled %s trial %d of %d.', ...
            plan.AlgorithmID, phase, ...
            plan.TrialIndex, plan.TrialCount);
    end
end


function localValidateRawSource(rawSource, plan)
    if ~(isnumeric(rawSource) && ~isempty(rawSource) && ...
            ndims(rawSource) <= 3)
        error('SEAL:AlgorithmRunner:InvalidSolverOutput', ...
            ['Solver "%s" for algorithm "%s" must return a nonempty ' ...
             'numeric source array with at most three dimensions.'], ...
            plan.Solver, plan.AlgorithmID);
    end
    if any(~isfinite(rawSource(:)))
        error('SEAL:AlgorithmRunner:NonfiniteSolverOutput', ...
            ['Solver "%s" for algorithm "%s" returned nonfinite ' ...
             'source values.'], plan.Solver, plan.AlgorithmID);
    end
end


function spec = localSpec(identifier)
    spec = seal_getAlgorithmSpec(identifier);
end


function name = localCallableName(value)
    if isempty(value)
        name = '';
    elseif isa(value, 'function_handle')
        name = func2str(value);
    elseif ischar(value) && (isrow(value) || isempty(value))
        name = value;
    elseif isstring(value) && isscalar(value)
        name = char(value);
    else
        error('SEAL:AlgorithmRunner:InvalidCallable', ...
            'A registered callable must be scalar text or a function handle.');
    end
end


function result = localIsLogicalScalar(value)
    result = (islogical(value) && isscalar(value)) || ...
        (isnumeric(value) && isscalar(value) && isfinite(value) && ...
        any(value == [0, 1]));
end
