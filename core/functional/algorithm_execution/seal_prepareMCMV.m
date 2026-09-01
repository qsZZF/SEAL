function [context, solverParameters, info] = ...
        seal_prepareMCMV(spec, context, solverParameters)
%SEAL_PREPAREMCMV Convert canonical MCMV flags for solver invocation.
%   The registry represents Verbose as a logical value, whereas seal_MCMV
%   exposes a numeric 0/1 solver option. This hook performs that explicit
%   representation conversion and leaves AutoScaleNoise logical.

    [spec, context, solverParameters] = localValidateInputs( ...
        spec, context, solverParameters);
    info = localInfo(spec);

    if ~isfield(solverParameters, 'Verbose')
        [verbose, found] = localSpecDefault(spec, 'Verbose');
        if ~found
            verbose = false;
        end
        solverParameters.Verbose = verbose;
        info.SolverParametersAdded{end + 1} = 'Verbose';
    end
    verbose = localLogicalScalar(solverParameters.Verbose, 'Verbose');
    solverParameters.Verbose = double(verbose);
    info.SolverParametersTransformed{end + 1} = ...
        'Verbose:logical_to_double';

    if isfield(solverParameters, 'AutoScaleNoise')
        solverParameters.AutoScaleNoise = localLogicalScalar( ...
            solverParameters.AutoScaleNoise, 'AutoScaleNoise');
    end
    info.NumericVerbose = solverParameters.Verbose;
end


function [spec, context, solverParameters] = ...
        localValidateInputs(spec, context, solverParameters)
    if ~(isstruct(spec) && isscalar(spec))
        error('SEAL:AlgorithmPrepare:InvalidSpecification', ...
            'spec must be a scalar struct.');
    end
    if ~(isstruct(context) && isscalar(context))
        error('SEAL:AlgorithmPrepare:InvalidContext', ...
            'context must be a scalar struct.');
    end
    if isempty(solverParameters)
        solverParameters = struct();
    end
    if ~(isstruct(solverParameters) && isscalar(solverParameters))
        error('SEAL:AlgorithmPrepare:InvalidParameters', ...
            'solverParameters must be a scalar struct.');
    end
end


function info = localInfo(spec)
    info = struct();
    info.Hook = mfilename;
    info.AlgorithmID = localSpecID(spec);
    info.ContextFieldsAdded = {};
    info.ContextFieldsDerived = {};
    info.SolverParametersAdded = {};
    info.SolverParametersTransformed = {};
    info.ResourceBindings = struct();
    info.Provenance = struct();
    info.Notes = {};
end


function [value, found] = localSpecDefault(spec, key)
    value = [];
    found = false;
    if ~isfield(spec, 'Parameters') || ~isstruct(spec.Parameters)
        return;
    end
    for index = 1:numel(spec.Parameters)
        parameter = spec.Parameters(index);
        if isfield(parameter, 'Key') && ...
                localIsTextScalar(parameter.Key) && ...
                strcmpi(strtrim(char(parameter.Key)), key) && ...
                isfield(parameter, 'Default')
            value = parameter.Default;
            found = true;
            return;
        end
    end
end


function value = localLogicalScalar(value, name)
    if islogical(value) && isscalar(value)
        return;
    end
    if isnumeric(value) && isscalar(value) && isfinite(value) && ...
            any(value == [0, 1])
        value = logical(value);
        return;
    end
    if localIsTextScalar(value)
        text = lower(strtrim(char(value)));
        if any(strcmp(text, {'true', 'yes', 'on', '1'}))
            value = true;
            return;
        elseif any(strcmp(text, {'false', 'no', 'off', '0'}))
            value = false;
            return;
        end
    end
    error('SEAL:AlgorithmPrepare:InvalidLogicalParameter', ...
        '%s must be a scalar logical value.', name);
end


function identifier = localSpecID(spec)
    if isfield(spec, 'ID') && localIsTextScalar(spec.ID)
        identifier = char(spec.ID);
    else
        identifier = '<unspecified>';
    end
end


function result = localIsTextScalar(value)
    result = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value));
end
