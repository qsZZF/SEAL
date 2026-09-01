function [context, solverParameters, info] = ...
        seal_prepareUSTAR(spec, context, solverParameters)
%SEAL_PREPAREUSTAR Bind uSTAR microstate resources and solver-name aliases.
%   MicrostateMaps remains a context resource. The legacy registry key
%   uSTARRunAlgorithm is converted to the solver key RunAlgorithm when a
%   caller supplies canonical rather than already mapped parameters.

    [spec, context, solverParameters] = localValidateInputs( ...
        spec, context, solverParameters);
    info = localInfo(spec);

    if isfield(solverParameters, 'uSTARRunAlgorithm')
        if isfield(solverParameters, 'RunAlgorithm') && ...
                ~isequaln(solverParameters.RunAlgorithm, ...
                solverParameters.uSTARRunAlgorithm)
            error('SEAL:AlgorithmPrepare:ParameterConflict', ...
                ['uSTARRunAlgorithm and RunAlgorithm contain ' ...
                 'conflicting values.']);
        end
        solverParameters.RunAlgorithm = ...
            solverParameters.uSTARRunAlgorithm;
        solverParameters = rmfield( ...
            solverParameters, 'uSTARRunAlgorithm');
        info.SolverParametersTransformed{end + 1} = ...
            'uSTARRunAlgorithm->RunAlgorithm';
    end

    if ~isfield(context, 'Leadfield') || isempty(context.Leadfield)
        error('SEAL:AlgorithmPrepare:MissingLeadfield', ...
            'uSTAR preparation requires context.Leadfield.');
    end
    if ~isfield(context, 'MicrostateMaps')
        context.MicrostateMaps = [];
        info.ContextFieldsAdded{end + 1} = 'MicrostateMaps';
        info.Provenance.MicrostateMaps = 'default:empty';
    end
    maps = context.MicrostateMaps;
    if ~isempty(maps)
        if ~(isnumeric(maps) && ismatrix(maps) && ...
                all(isfinite(maps(:))) && ...
                size(maps, 1) == size(context.Leadfield, 1))
            error('SEAL:AlgorithmPrepare:InvalidMicrostateMaps', ...
                ['MicrostateMaps must be a finite matrix with one row ' ...
                 'per sensor.']);
        end
        info.Mode = 'uSTAR';
    else
        info.Mode = 'STAR';
    end
    info.ResourceBindings.MicrostateMaps = 'context.MicrostateMaps';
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
