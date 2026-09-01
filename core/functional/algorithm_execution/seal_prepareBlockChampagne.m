function [context, solverParameters, info] = ...
        seal_prepareBlockChampagne(spec, context, solverParameters)
%SEAL_PREPAREBLOCKCHAMPAGNE Prepare Block Champagne framework resources.
%   The hook binds the noise-observation matrix and rejects the unsupported
%   free-orientation plus LearnNoise combination before solver invocation.

    [spec, context, solverParameters] = localValidateInputs( ...
        spec, context, solverParameters);
    info = localInfo(spec);

    if ~isfield(context, 'Leadfield') || isempty(context.Leadfield)
        error('SEAL:AlgorithmPrepare:MissingLeadfield', ...
            'BlockChampagne preparation requires context.Leadfield.');
    end
    if ~isfield(context, 'NumOrientations') || ...
            isempty(context.NumOrientations)
        error('SEAL:AlgorithmPrepare:MissingNumOrientations', ...
            ['BlockChampagne preparation requires ' ...
             'context.NumOrientations.']);
    end

    [learnNoise, found] = localParameter( ...
        solverParameters, 'LearnNoise');
    if ~found
        [learnNoise, found] = localSpecDefault(spec, 'LearnNoise');
        if found
            solverParameters.LearnNoise = learnNoise;
            info.SolverParametersAdded{end + 1} = 'LearnNoise';
        else
            learnNoise = true;
        end
    end
    learnNoise = localLogicalScalar(learnNoise, 'LearnNoise');
    solverParameters.LearnNoise = learnNoise;

    if context.NumOrientations > 1 && learnNoise
        error( ...
            ['SEAL:AlgorithmPrepare:' ...
             'BlockChampagneFreeOrientationLearnNoiseConflict'], ...
            ['BlockChampagne does not support NumOrientations > 1 ' ...
             'together with LearnNoise=true. Set LearnNoise=false or ' ...
             'use fixed orientation.']);
    end

    nSensors = size(context.Leadfield, 1);
    if ~isfield(context, 'NoiseObservationMatrix') || ...
            isempty(context.NoiseObservationMatrix)
        context.NoiseObservationMatrix = eye(nSensors);
        info.ContextFieldsAdded{end + 1} = ...
            'NoiseObservationMatrix';
        info.Provenance.NoiseObservationMatrix = ...
            'default:identity';
    end
    observation = context.NoiseObservationMatrix;
    if ~(isnumeric(observation) && ismatrix(observation) && ...
            all(isfinite(observation(:))) && ...
            size(observation, 1) == nSensors)
        error('SEAL:AlgorithmPrepare:InvalidNoiseObservationMatrix', ...
            ['NoiseObservationMatrix must be a finite matrix with one ' ...
             'row per sensor.']);
    end
    info.ResourceBindings.NoiseObservationMatrix = ...
        'context.NoiseObservationMatrix';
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


function [value, found] = localParameter(parameters, key)
    value = [];
    found = false;
    names = fieldnames(parameters);
    match = find(strcmpi(names, key), 1, 'first');
    if ~isempty(match)
        value = parameters.(names{match});
        found = true;
    end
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
