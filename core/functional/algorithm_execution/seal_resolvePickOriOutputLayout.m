function metadata = seal_resolvePickOriOutputLayout( ...
        spec, resolvedParameters, context, rawSource)
%SEAL_RESOLVEPICKORIOUTPUTLAYOUT Resolve MxNE-family row semantics.
%   metadata = seal_resolvePickOriOutputLayout(spec, params, context, raw)
%   returns layout metadata without modifying RAW. For the current MxNE,
%   irMxNE, and TFMxNE solvers, PickOri='none' collapses free-orientation
%   components inside the solver and therefore returns one row per source
%   location. Other PickOri values retain component rows.

    if nargin < 1 || ~(isstruct(spec) && isscalar(spec))
        error('SEAL:AlgorithmOutput:InvalidSpecification', ...
            'spec must be a scalar algorithm specification struct.');
    end
    if nargin < 2 || isempty(resolvedParameters)
        resolvedParameters = struct();
    end
    if nargin < 3
        context = struct();
    end
    if nargin < 4
        rawSource = [];
    end

    numOrientations = localNumOrientations(context);
    [pickOri, found, valueSource] = localParameterValue( ...
        resolvedParameters, 'PickOri');
    if ~found
        [pickOri, found] = localSpecDefault(spec, 'PickOri');
        if found
            valueSource = 'spec_default';
        else
            pickOri = 'none';
            valueSource = 'solver_default';
        end
    end
    pickOri = localTextScalar(pickOri, 'PickOri');

    if numOrientations > 1 && strcmpi(strtrim(pickOri), 'none')
        layout = 'locations';
        reason = 'PickOri=none collapses free-orientation components in the solver.';
    else
        layout = 'components';
        if numOrientations == 1
            reason = 'Fixed orientation has one component per source location.';
        else
            reason = 'PickOri retains free-orientation component rows.';
        end
    end

    metadata = struct();
    metadata.Layout = layout;
    metadata.Resolver = mfilename;
    metadata.ResolutionSource = valueSource;
    metadata.ControlParameter = 'PickOri';
    metadata.ControlValue = pickOri;
    metadata.Reason = reason;
    metadata.AlreadyOrientationReduced = ...
        strcmp(layout, 'locations') && numOrientations > 1;
    metadata.ObservedRows = localObservedRows(rawSource);
end


function numOrientations = localNumOrientations(context)
    if ~(isstruct(context) && isscalar(context))
        error('SEAL:AlgorithmOutput:InvalidContext', ...
            'context must be a scalar struct.');
    end

    [numOrientations, found] = localStructValue( ...
        context, 'NumOrientations');
    containerNames = {'Inputs', 'Framework'};
    for index = 1:numel(containerNames)
        if found
            break;
        end
        [container, hasContainer] = localStructValue( ...
            context, containerNames{index});
        if hasContainer && isstruct(container) && isscalar(container)
            [numOrientations, found] = localStructValue( ...
                container, 'NumOrientations');
        end
    end
    if ~found
        error('SEAL:AlgorithmOutput:MissingNumOrientations', ...
            'context.NumOrientations is required to resolve output layout.');
    end
    if ~(isnumeric(numOrientations) && isreal(numOrientations) && ...
            isscalar(numOrientations) && isfinite(numOrientations) && ...
            numOrientations >= 1 && numOrientations == fix(numOrientations))
        error('SEAL:AlgorithmOutput:InvalidNumOrientations', ...
            'NumOrientations must be a finite positive integer.');
    end
    numOrientations = double(numOrientations);
end


function [value, found, source] = localParameterValue(parameters, key)
    value = [];
    found = false;
    source = '';

    if isstruct(parameters)
        if ~isscalar(parameters)
            error('SEAL:AlgorithmOutput:InvalidParameters', ...
                'resolvedParameters must be a scalar struct.');
        end
        [value, found] = localStructValue(parameters, key);
        if found
            source = 'resolved_parameters';
            return;
        end

        nestedNames = {'SolverParameters', 'ResolvedParameters', 'Parameters'};
        for index = 1:numel(nestedNames)
            [nested, hasNested] = localStructValue( ...
                parameters, nestedNames{index});
            if hasNested && isstruct(nested) && isscalar(nested)
                [value, found] = localStructValue(nested, key);
                if found
                    source = lower(nestedNames{index});
                    return;
                end
            end
        end
        return;
    end

    if isa(parameters, 'containers.Map')
        mapKeys = parameters.keys;
        for index = 1:numel(mapKeys)
            if localIsTextScalar(mapKeys{index}) && ...
                    strcmpi(strtrim(char(mapKeys{index})), key)
                value = parameters(mapKeys{index});
                found = true;
                source = 'resolved_parameters_map';
                return;
            end
        end
        return;
    end

    if iscell(parameters)
        if mod(numel(parameters), 2) ~= 0
            error('SEAL:AlgorithmOutput:InvalidParameters', ...
                'Parameter name-value cells must contain an even number of elements.');
        end
        for index = 1:2:numel(parameters)
            if localIsTextScalar(parameters{index}) && ...
                    strcmpi(strtrim(char(parameters{index})), key)
                value = parameters{index + 1};
                found = true;
                source = 'resolved_parameters_name_value';
                return;
            end
        end
        return;
    end

    error('SEAL:AlgorithmOutput:InvalidParameters', ...
        ['resolvedParameters must be a scalar struct, containers.Map, ' ...
         'or name-value cell array.']);
end


function [value, found] = localSpecDefault(spec, key)
    value = [];
    found = false;
    if ~isfield(spec, 'Parameters') || ~isstruct(spec.Parameters)
        return;
    end

    for index = 1:numel(spec.Parameters)
        parameter = spec.Parameters(index);
        candidates = {};
        if isfield(parameter, 'Key')
            candidates{end + 1} = parameter.Key; %#ok<AGROW>
        end
        if isfield(parameter, 'SolverName')
            candidates{end + 1} = parameter.SolverName; %#ok<AGROW>
        end
        for candidateIndex = 1:numel(candidates)
            if localIsTextScalar(candidates{candidateIndex}) && ...
                    strcmpi(strtrim(char(candidates{candidateIndex})), key)
                value = parameter.Default;
                found = true;
                return;
            end
        end
    end
end


function [value, found] = localStructValue(structure, key)
    value = [];
    found = false;
    names = fieldnames(structure);
    match = find(strcmpi(names, key), 1, 'first');
    if ~isempty(match)
        value = structure.(names{match});
        found = true;
    end
end


function rows = localObservedRows(rawSource)
    if isempty(rawSource)
        rows = [];
    else
        rows = size(rawSource, 1);
    end
end


function value = localTextScalar(value, fieldName)
    if isstring(value)
        if ~isscalar(value)
            error('SEAL:AlgorithmOutput:InvalidControlValue', ...
                '%s must be scalar text.', fieldName);
        end
        value = char(value);
    end
    if ~(ischar(value) && (isrow(value) || isempty(value)))
        error('SEAL:AlgorithmOutput:InvalidControlValue', ...
            '%s must be scalar text.', fieldName);
    end
end


function result = localIsTextScalar(value)
    result = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value));
end
