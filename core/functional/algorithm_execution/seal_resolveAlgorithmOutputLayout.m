function metadata = seal_resolveAlgorithmOutputLayout( ...
        spec, resolvedParameters, context, rawSource)
%SEAL_RESOLVEALGORITHMOUTPUTLAYOUT Resolve and describe source row semantics.
%   metadata = seal_resolveAlgorithmOutputLayout(spec, params, context, raw)
%   resolves static or dynamic Output.Layout metadata, derives the expected
%   component/location row count from context.Leadfield and
%   context.NumOrientations, and records (but does not enforce) agreement
%   with RAW. No source values are changed and no orientation aggregation is
%   performed.
%
%   Use seal_validateAlgorithmOutput to enforce the returned row contract.

    if nargin < 1 || ~(isstruct(spec) && isscalar(spec))
        error('SEAL:AlgorithmOutput:InvalidSpecification', ...
            'spec must be a scalar algorithm specification struct.');
    end
    if nargin < 2 || isempty(resolvedParameters)
        resolvedParameters = struct();
    end
    if nargin < 3 || ~(isstruct(context) && isscalar(context))
        error('SEAL:AlgorithmOutput:InvalidContext', ...
            'context must be a scalar struct.');
    end
    if nargin < 4
        rawSource = [];
    end
    if ~isfield(spec, 'Output') || ...
            ~(isstruct(spec.Output) && isscalar(spec.Output))
        error('SEAL:AlgorithmOutput:MissingOutputContract', ...
            'spec.Output must be a scalar struct.');
    end

    [numOrientations, numComponents, numLocations] = ...
        localSourceGeometry(context);
    declaredLayout = localOutputText(spec.Output, 'Layout', '');
    resolver = localOutputValue(spec.Output, 'LayoutResolver', []);

    if ~isempty(resolver)
        resolverName = localCallableName(resolver, 'LayoutResolver');
        resolved = feval(resolverName, ...
            spec, resolvedParameters, context, rawSource);
        resolutionSource = 'layout_resolver';
    else
        if isempty(declaredLayout) || strcmpi(declaredLayout, 'dynamic')
            error('SEAL:AlgorithmOutput:MissingLayoutResolver', ...
                ['Algorithm "%s" declares a dynamic or empty layout but ' ...
                 'does not provide Output.LayoutResolver.'], localSpecID(spec));
        end
        resolved = struct( ...
            'Layout',declaredLayout, ...
            'Resolver','', ...
            'ResolutionSource','static_spec', ...
            'ControlParameter','', ...
            'ControlValue',[], ...
            'Reason','Static layout declared by spec.Output.Layout.', ...
            'AlreadyOrientationReduced',false, ...
            'ObservedRows',localObservedRows(rawSource));
        resolverName = '';
        resolutionSource = 'static_spec';
    end

    if localIsTextScalar(resolved)
        resolved = struct('Layout',char(resolved));
    end
    if ~(isstruct(resolved) && isscalar(resolved) && ...
            isfield(resolved, 'Layout'))
        error('SEAL:AlgorithmOutput:InvalidResolverResult', ...
            'Output layout resolver must return scalar metadata with Layout.');
    end

    layout = localCanonicalLayout(resolved.Layout);
    if strcmp(layout, 'components')
        expectedRows = numComponents;
    else
        expectedRows = numLocations;
    end

    policy = localOutputText( ...
        spec.Output, 'OrientationReduction', 'none');
    needsReduction = strcmp(layout, 'components') && ...
        numOrientations > 1 && ~strcmpi(policy, 'none');
    alreadyReduced = strcmp(layout, 'locations') && numOrientations > 1;

    metadata = resolved;
    metadata.AlgorithmID = localSpecID(spec);
    metadata.DeclaredLayout = declaredLayout;
    metadata.Layout = layout;
    metadata.LayoutResolver = resolverName;
    metadata.ResolutionSource = localMetadataText( ...
        resolved, 'ResolutionSource', resolutionSource);
    metadata.OrientationReductionPolicy = policy;
    metadata.ValueType = localOutputText(spec.Output, 'ValueType', '');
    metadata.DeclaredValidator = localCallableName( ...
        localOutputValue(spec.Output, 'Validator', []), 'Validator');
    metadata.NumOrientations = numOrientations;
    metadata.NumComponents = numComponents;
    metadata.NumLocations = numLocations;
    metadata.ExpectedRows = expectedRows;
    metadata.AlreadyOrientationReduced = alreadyReduced;
    metadata.NeedsOrientationReduction = needsReduction;
    metadata.MustNotReduceAgain = alreadyReduced;
    metadata.RawSourceModified = false;
    metadata.Validated = false;

    if isempty(rawSource)
        metadata.HasRawSource = false;
        metadata.ObservedRows = [];
        metadata.ObservedSize = [];
        metadata.NumTimeSamples = [];
        metadata.NumTrials = [];
        metadata.RowCountMatches = [];
    else
        metadata.HasRawSource = true;
        metadata.ObservedRows = size(rawSource, 1);
        metadata.ObservedSize = size(rawSource);
        metadata.NumTimeSamples = size(rawSource, 2);
        metadata.NumTrials = size(rawSource, 3);
        metadata.RowCountMatches = ...
            metadata.ObservedRows == metadata.ExpectedRows;
    end
end


function [numOrientations, numComponents, numLocations] = ...
        localSourceGeometry(context)
    [numOrientations, foundOrientations] = localContextValue( ...
        context, 'NumOrientations');
    if ~foundOrientations
        error('SEAL:AlgorithmOutput:MissingNumOrientations', ...
            'context.NumOrientations is required.');
    end
    if ~(isnumeric(numOrientations) && isreal(numOrientations) && ...
            isscalar(numOrientations) && isfinite(numOrientations) && ...
            numOrientations >= 1 && numOrientations == fix(numOrientations))
        error('SEAL:AlgorithmOutput:InvalidNumOrientations', ...
            'NumOrientations must be a finite positive integer.');
    end
    numOrientations = double(numOrientations);

    [leadfield, foundLeadfield] = localContextValue(context, 'Leadfield');
    if ~foundLeadfield
        [leadfield, foundLeadfield] = localContextValue(context, 'L');
    end
    if ~foundLeadfield
        error('SEAL:AlgorithmOutput:MissingLeadfield', ...
            'context.Leadfield is required to validate source row semantics.');
    end
    if ~(isnumeric(leadfield) && ismatrix(leadfield) && ~isempty(leadfield))
        error('SEAL:AlgorithmOutput:InvalidLeadfield', ...
            'Leadfield must be a nonempty numeric matrix.');
    end

    numComponents = size(leadfield, 2);
    if mod(numComponents, numOrientations) ~= 0
        error('SEAL:AlgorithmOutput:LeadfieldOrientationMismatch', ...
            ['Leadfield columns (%d) must be divisible by ' ...
             'NumOrientations (%d).'], numComponents, numOrientations);
    end
    numLocations = numComponents / numOrientations;
end


function [value, found] = localContextValue(context, key)
    [value, found] = localStructValue(context, key);
    if found
        return;
    end

    containerNames = {'Inputs', 'Framework'};
    for index = 1:numel(containerNames)
        [container, hasContainer] = localStructValue( ...
            context, containerNames{index});
        if hasContainer && isstruct(container) && isscalar(container)
            [value, found] = localStructValue(container, key);
            if found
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


function value = localOutputValue(output, fieldName, fallback)
    if isfield(output, fieldName)
        value = output.(fieldName);
    else
        value = fallback;
    end
end


function value = localOutputText(output, fieldName, fallback)
    value = localOutputValue(output, fieldName, fallback);
    if isstring(value)
        if ~isscalar(value)
            error('SEAL:AlgorithmOutput:InvalidOutputContract', ...
                'spec.Output.%s must be scalar text.', fieldName);
        end
        value = char(value);
    end
    if ~(ischar(value) && (isrow(value) || isempty(value)))
        error('SEAL:AlgorithmOutput:InvalidOutputContract', ...
            'spec.Output.%s must be scalar text.', fieldName);
    end
end


function layout = localCanonicalLayout(value)
    if ~localIsTextScalar(value)
        error('SEAL:AlgorithmOutput:InvalidLayout', ...
            'Resolved Layout must be scalar text.');
    end
    value = lower(strtrim(char(value)));
    switch value
        case {'component', 'components'}
            layout = 'components';
        case {'location', 'locations'}
            layout = 'locations';
        otherwise
            error('SEAL:AlgorithmOutput:InvalidLayout', ...
                'Resolved Layout must be components or locations, not "%s".', ...
                value);
    end
end


function name = localCallableName(value, fieldName)
    if isempty(value)
        name = '';
        return;
    end
    if isa(value, 'function_handle')
        name = func2str(value);
        return;
    end
    if localIsTextScalar(value)
        name = char(value);
        return;
    end
    error('SEAL:AlgorithmOutput:InvalidOutputContract', ...
        'spec.Output.%s must be empty, scalar text, or a function handle.', ...
        fieldName);
end


function identifier = localSpecID(spec)
    if isfield(spec, 'ID') && localIsTextScalar(spec.ID)
        identifier = char(spec.ID);
    else
        identifier = '<unspecified>';
    end
end


function value = localMetadataText(metadata, fieldName, fallback)
    if isfield(metadata, fieldName) && ...
            localIsTextScalar(metadata.(fieldName))
        value = char(metadata.(fieldName));
    else
        value = fallback;
    end
end


function rows = localObservedRows(rawSource)
    if isempty(rawSource)
        rows = [];
    else
        rows = size(rawSource, 1);
    end
end


function result = localIsTextScalar(value)
    result = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value));
end
