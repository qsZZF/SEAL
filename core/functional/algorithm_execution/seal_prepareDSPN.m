function [context, solverParameters, info] = ...
        seal_prepareDSPN(spec, context, solverParameters)
%SEAL_PREPAREDSPN Expand dSPN initial covariance to component rows.
%   InitialSourceCovScale (registry spelling) or a scalar
%   InitialSourceCov (solver spelling) is deterministically expanded to a
%   column vector with one entry per leadfield component.

    [spec, context, solverParameters] = localValidateInputs( ...
        spec, context, solverParameters);
    info = localInfo(spec);

    if ~isfield(context, 'Leadfield') || isempty(context.Leadfield)
        error('SEAL:AlgorithmPrepare:MissingLeadfield', ...
            'dSPN preparation requires context.Leadfield.');
    end
    nComponents = size(context.Leadfield, 2);

    hasScale = isfield(solverParameters, 'InitialSourceCovScale');
    hasSolverValue = isfield(solverParameters, 'InitialSourceCov');
    if hasScale && hasSolverValue && ...
            ~isequaln(solverParameters.InitialSourceCovScale, ...
            solverParameters.InitialSourceCov)
        error('SEAL:AlgorithmPrepare:ParameterConflict', ...
            ['InitialSourceCovScale and InitialSourceCov contain ' ...
             'conflicting values.']);
    end

    if hasScale
        initialValue = solverParameters.InitialSourceCovScale;
        solverParameters = rmfield( ...
            solverParameters, 'InitialSourceCovScale');
        info.SolverParametersTransformed{end + 1} = ...
            'InitialSourceCovScale->InitialSourceCov';
    elseif hasSolverValue
        initialValue = solverParameters.InitialSourceCov;
    else
        [initialValue, found] = localSpecDefault( ...
            spec, 'InitialSourceCovScale');
        if ~found
            initialValue = 1e-3;
        end
        info.SolverParametersAdded{end + 1} = 'InitialSourceCov';
    end

    if ~(isnumeric(initialValue) && isreal(initialValue) && ...
            isvector(initialValue) && all(isfinite(initialValue(:))) && ...
            all(initialValue(:) >= 0))
        error('SEAL:AlgorithmPrepare:InvalidInitialSourceCov', ...
            ['InitialSourceCovScale/InitialSourceCov must be a finite ' ...
             'nonnegative scalar or vector.']);
    end
    if isscalar(initialValue)
        solverParameters.InitialSourceCov = ...
            repmat(double(initialValue), nComponents, 1);
        info.SolverParametersTransformed{end + 1} = ...
            'InitialSourceCov:scalar_to_component_vector';
    elseif numel(initialValue) == nComponents
        solverParameters.InitialSourceCov = initialValue(:);
        if ~iscolumn(initialValue)
            info.SolverParametersTransformed{end + 1} = ...
                'InitialSourceCov:column_normalization';
        end
    else
        error('SEAL:AlgorithmPrepare:InvalidInitialSourceCovLength', ...
            ['InitialSourceCov must be scalar or contain exactly %d ' ...
             'leadfield-component values; received %d.'], ...
            nComponents, numel(initialValue));
    end
    info.InitialSourceCovLength = nComponents;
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
