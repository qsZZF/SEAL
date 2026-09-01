function [context, solverParameters, info] = ...
        seal_prepareMNE(spec, context, solverParameters)
%SEAL_PREPAREMNE Prepare explicit MNE depth-weighting context.
%   The hook maps the registry key sourceCovariance to the solver spelling,
%   makes the leadfield fallback used by brainstorm_depth explicit, and
%   validates the optional depth leadfield. It performs no whitening or
%   source reconstruction.

    [spec, context, solverParameters] = localValidateInputs( ...
        spec, context, solverParameters);
    info = localInfo(spec);

    if isfield(solverParameters, 'sourceCovariance')
        if isfield(solverParameters, 'SourceCovariance') && ...
                ~isequaln(solverParameters.SourceCovariance, ...
                solverParameters.sourceCovariance)
            error('SEAL:AlgorithmPrepare:ParameterConflict', ...
                ['sourceCovariance and SourceCovariance contain ' ...
                 'conflicting values.']);
        end
        solverParameters.SourceCovariance = ...
            solverParameters.sourceCovariance;
        solverParameters = rmfield(solverParameters, 'sourceCovariance');
        info.SolverParametersTransformed{end + 1} = ...
            'sourceCovariance->SourceCovariance';
    end

    if ~isfield(solverParameters, 'SourceCovariance')
        [defaultValue, found] = localSpecDefault( ...
            spec, 'sourceCovariance');
        if found
            solverParameters.SourceCovariance = defaultValue;
            info.SolverParametersAdded{end + 1} = 'SourceCovariance';
        end
    end
    if ~isfield(context, 'Leadfield') || isempty(context.Leadfield)
        error('SEAL:AlgorithmPrepare:MissingLeadfield', ...
            'MNE preparation requires context.Leadfield.');
    end
    if ~isfield(context, 'NumOrientations') || ...
            isempty(context.NumOrientations)
        error('SEAL:AlgorithmPrepare:MissingNumOrientations', ...
            'MNE preparation requires context.NumOrientations.');
    end

    if ~isfield(context, 'DepthWeightExp') || ...
            isempty(context.DepthWeightExp)
        context.DepthWeightExp = 0.5;
        info.ContextFieldsAdded{end + 1} = 'DepthWeightExp';
    end
    if ~isfield(context, 'DepthWeightLimit') || ...
            isempty(context.DepthWeightLimit)
        context.DepthWeightLimit = 10;
        info.ContextFieldsAdded{end + 1} = 'DepthWeightLimit';
    end

    useBrainstormDepth = false;
    if isfield(solverParameters, 'SourceCovariance')
        value = solverParameters.SourceCovariance;
        useBrainstormDepth = localIsTextScalar(value) && ...
            strcmpi(strtrim(char(value)), 'brainstorm_depth');
    end
    if useBrainstormDepth && ...
            (~isfield(context, 'DepthLeadfield') || ...
             isempty(context.DepthLeadfield))
        context.DepthLeadfield = context.Leadfield;
        info.ContextFieldsDerived{end + 1} = 'DepthLeadfield';
        info.Provenance.DepthLeadfield = 'derived:Leadfield';
    elseif ~isfield(context, 'DepthLeadfield')
        context.DepthLeadfield = [];
        info.ContextFieldsAdded{end + 1} = 'DepthLeadfield';
    end

    if ~isempty(context.DepthLeadfield)
        depthLeadfield = context.DepthLeadfield;
        leadfield = context.Leadfield;
        nOrientations = context.NumOrientations;
        if ~(isnumeric(depthLeadfield) && ismatrix(depthLeadfield) && ...
                all(isfinite(depthLeadfield(:))) && ...
                size(depthLeadfield, 1) == size(leadfield, 1))
            error('SEAL:AlgorithmPrepare:InvalidDepthLeadfield', ...
                ['DepthLeadfield must be a finite numeric matrix with ' ...
                 'one row per leadfield sensor.']);
        end
        nComponents = size(leadfield, 2);
        if mod(nComponents, nOrientations) ~= 0
            error('SEAL:AlgorithmPrepare:LeadfieldOrientationMismatch', ...
                ['Leadfield columns must be divisible by ' ...
                 'NumOrientations before MNE preparation.']);
        end
        nLocations = nComponents / nOrientations;
        allowedColumns = unique([ ...
            nLocations, nComponents, 3 * nLocations]);
        if ~any(size(depthLeadfield, 2) == allowedColumns)
            error('SEAL:AlgorithmPrepare:InvalidDepthLeadfield', ...
                ['DepthLeadfield has %d columns; expected one of %s for ' ...
                 '%d locations.'], size(depthLeadfield, 2), ...
                mat2str(allowedColumns), nLocations);
        end
    end

    info.UsesBrainstormDepth = useBrainstormDepth;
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
