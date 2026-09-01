function [context, report] = seal_normalizeAlgorithmContext( ...
        context, spec, varargin)
%SEAL_NORMALIZEALGORITHMCONTEXT Canonicalize and validate solver context.
%   [context, report] = seal_normalizeAlgorithmContext(context, spec)
%   resolves documented legacy aliases to canonical context fields, applies
%   framework defaults, derives geometry-dependent fields, and validates
%   dimensions before an algorithm prepare hook or solver is called.
%
%   Name-value options:
%       ApplyDefaults          Apply framework defaults (true).
%       Validate               Validate values and dimensions (true).
%       ValidateRequiredInputs Check spec requirements (true).
%
%   The function is pure: only the returned copy of CONTEXT is changed.

    if nargin < 1 || ~(isstruct(context) && isscalar(context))
        error('SEAL:AlgorithmContext:InvalidContext', ...
            'context must be a scalar struct.');
    end
    if nargin < 2 || ~(isstruct(spec) && isscalar(spec))
        error('SEAL:AlgorithmContext:InvalidSpecification', ...
            'spec must be a scalar algorithm specification struct.');
    end

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'ApplyDefaults', true, @localLogicalOption);
    addParameter(parser, 'Validate', true, @localLogicalOption);
    addParameter(parser, 'ValidateRequiredInputs', true, ...
        @localLogicalOption);
    parse(parser, varargin{:});
    applyDefaults = logical(parser.Results.ApplyDefaults);
    validateValues = logical(parser.Results.Validate);
    validateRequired = logical(parser.Results.ValidateRequiredInputs);
    preserveEmptyNoise = localContextOption( ...
        context, 'PreserveEmptyNoiseCovariance', false);

    report = struct();
    report.AlgorithmID = localSpecID(spec);
    report.AliasesUsed = struct( ...
        'CanonicalField', {}, 'AliasField', {});
    report.DefaultsApplied = {};
    report.DerivedFields = {};
    report.RemovedAliases = {};
    report.PreservedEmptyFields = {};
    report.FieldSources = struct();

    aliasDefinitions = {
        'Data', {'Data', 'X', 'Signal', 'SensorData'}
        'Leadfield', {'Leadfield', 'LeadField', 'L', 'Gain', 'Forward'}
        'SourceSpaceInfo', ...
            {'SourceSpaceInfo', 'Cortex', 'CortexModel'}
        'VertConn', {'VertConn'}
        'NoiseCovariance', {'NoiseCovariance', 'NoiseCov', 'R'}
        'NoiseObservationMatrix', ...
            {'NoiseObservationMatrix', 'Eye_N'}
        'NumOrientations', ...
            {'NumOrientations', 'nO', 'OrientationCount'}
        'SamplingRate', {'SamplingRate', 'Srate', 'srate', 'fs'}
        'DepthWeightExp', {'DepthWeightExp'}
        'DepthWeightLimit', {'DepthWeightLimit'}
        'DepthLeadfield', {'DepthLeadfield'}
        'MicrostateMaps', {'MicrostateMaps'}
        'CancelCheck', {'CancelCheck'}
        };

    for definitionIndex = 1:size(aliasDefinitions, 1)
        canonicalField = aliasDefinitions{definitionIndex, 1};
        aliases = aliasDefinitions{definitionIndex, 2};
        [context, aliasRecords, removedAliases, source] = ...
            localCanonicalizeField(context, canonicalField, aliases);
        if ~isempty(aliasRecords)
            report.AliasesUsed = [ ...
                report.AliasesUsed, aliasRecords];
        end
        report.RemovedAliases = [ ...
            report.RemovedAliases, removedAliases];
        if ~isempty(source)
            report.FieldSources.(canonicalField) = source;
        end
    end

    [context, report] = localSynchronizeSourceSpace(context, report);
    localValidateDataAndLeadfield(context);
    nChannels = localNumChannels(context);

    if applyDefaults
        if ~isempty(nChannels)
            if ~(preserveEmptyNoise && ...
                    isfield(context, 'NoiseCovariance'))
                [context, report] = localApplyDefault( ...
                    context, report, 'NoiseCovariance', ...
                    eye(nChannels), 'default:identity');
            elseif isempty(context.NoiseCovariance)
                report.PreservedEmptyFields{end + 1} = ...
                    'NoiseCovariance';
                report.FieldSources.NoiseCovariance = ...
                    'input:explicit_empty';
            end
            [context, report] = localApplyDefault( ...
                context, report, 'NoiseObservationMatrix', ...
                eye(nChannels), 'default:identity');
        end
        [context, report] = localApplyDefault( ...
            context, report, 'CancelCheck', @() false, ...
            'default:no_cancellation');
        [context, report] = localApplyDefault( ...
            context, report, 'DepthWeightExp', 0.5, ...
            'default:framework');
        [context, report] = localApplyDefault( ...
            context, report, 'DepthWeightLimit', 10, ...
            'default:framework');
        [context, report] = localApplyDefault( ...
            context, report, 'DepthLeadfield', [], ...
            'default:empty');
        [context, report] = localApplyDefault( ...
            context, report, 'MicrostateMaps', [], ...
            'default:empty');
    end

    [context, report] = localDeriveNumOrientations( ...
        context, report, spec);

    if validateValues
        localValidateContext(context, spec, preserveEmptyNoise);
    end
    if validateRequired
        localValidateRequiredInputs( ...
            context, spec, preserveEmptyNoise);
    end

    report.DefaultsApplied = reshape( ...
        unique(report.DefaultsApplied, 'stable'), 1, []);
    report.DerivedFields = reshape( ...
        unique(report.DerivedFields, 'stable'), 1, []);
    report.RemovedAliases = reshape( ...
        unique(report.RemovedAliases, 'stable'), 1, []);
    report.PreservedEmptyFields = reshape( ...
        unique(report.PreservedEmptyFields, 'stable'), 1, []);
    report.NormalizedFields = reshape(fieldnames(context), 1, []);
end


function [context, records, removed, source] = ...
        localCanonicalizeField(context, canonicalField, aliases)
    records = struct('CanonicalField', {}, 'AliasField', {});
    removed = {};
    source = '';

    names = fieldnames(context);
    isCandidate = false(size(names));
    for aliasIndex = 1:numel(aliases)
        isCandidate = isCandidate | strcmpi(names, aliases{aliasIndex});
    end
    candidateNames = names(isCandidate);
    if isempty(candidateNames)
        return;
    end

    nonemptyNames = {};
    nonemptyValues = {};
    for candidateIndex = 1:numel(candidateNames)
        name = candidateNames{candidateIndex};
        value = context.(name);
        if ~isempty(value)
            nonemptyNames{end + 1} = name; %#ok<AGROW>
            nonemptyValues{end + 1} = value; %#ok<AGROW>
        end
    end

    if numel(nonemptyValues) > 1
        reference = nonemptyValues{1};
        for valueIndex = 2:numel(nonemptyValues)
            if ~localValuesEqual(reference, nonemptyValues{valueIndex})
                error('SEAL:AlgorithmContext:AliasConflict', ...
                    ['Conflicting nonempty values were supplied for ' ...
                     'canonical field "%s" through "%s" and "%s".'], ...
                    canonicalField, nonemptyNames{1}, ...
                    nonemptyNames{valueIndex});
            end
        end
    end

    exactCanonical = find(strcmp(candidateNames, canonicalField), ...
        1, 'first');
    if ~isempty(exactCanonical) && ...
            ~isempty(context.(candidateNames{exactCanonical}))
        selectedName = candidateNames{exactCanonical};
    elseif ~isempty(nonemptyNames)
        selectedName = nonemptyNames{1};
    elseif ~isempty(exactCanonical)
        selectedName = candidateNames{exactCanonical};
    else
        selectedName = candidateNames{1};
    end
    context.(canonicalField) = context.(selectedName);

    if strcmp(selectedName, canonicalField)
        source = ['input:' canonicalField];
    else
        source = ['alias:' selectedName];
    end

    for candidateIndex = 1:numel(candidateNames)
        name = candidateNames{candidateIndex};
        if strcmp(name, canonicalField)
            continue;
        end
        if ~isempty(context.(name))
            record = struct( ...
                'CanonicalField', canonicalField, ...
                'AliasField', name);
            records(end + 1) = record; %#ok<AGROW>
        end
        context = rmfield(context, name);
        removed{end + 1} = name; %#ok<AGROW>
    end
end


function [context, report] = localSynchronizeSourceSpace(context, report)
    if ~isfield(context, 'SourceSpaceInfo') || ...
            isempty(context.SourceSpaceInfo)
        return;
    end
    sourceSpace = context.SourceSpaceInfo;
    if ~(isstruct(sourceSpace) && isscalar(sourceSpace))
        error('SEAL:AlgorithmContext:InvalidSourceSpaceInfo', ...
            'SourceSpaceInfo must be a scalar struct.');
    end

    [sourceVertConn, hasSourceVertConn] = ...
        localStructField(sourceSpace, 'VertConn');
    hasSourceVertConn = hasSourceVertConn && ~isempty(sourceVertConn);
    hasDirectVertConn = isfield(context, 'VertConn') && ...
        ~isempty(context.VertConn);

    if hasDirectVertConn && hasSourceVertConn && ...
            ~localValuesEqual(context.VertConn, sourceVertConn)
        error('SEAL:AlgorithmContext:AliasConflict', ...
            ['context.VertConn conflicts with ' ...
             'context.SourceSpaceInfo.VertConn.']);
    elseif ~hasDirectVertConn && hasSourceVertConn
        context.VertConn = sourceVertConn;
        report.DerivedFields{end + 1} = 'VertConn';
        report.FieldSources.VertConn = ...
            'derived:SourceSpaceInfo.VertConn';
    elseif hasDirectVertConn && ~hasSourceVertConn
        sourceSpace.VertConn = context.VertConn;
        context.SourceSpaceInfo = sourceSpace;
        report.DerivedFields{end + 1} = ...
            'SourceSpaceInfo.VertConn';
    end
end


function [context, report] = localApplyDefault( ...
        context, report, fieldName, value, source)
    if isfield(context, fieldName) && ~isempty(context.(fieldName))
        return;
    end
    context.(fieldName) = value;
    report.DefaultsApplied{end + 1} = fieldName;
    report.FieldSources.(fieldName) = source;
end


function [context, report] = localDeriveNumOrientations( ...
        context, report, spec)
    if isfield(context, 'NumOrientations') && ...
            ~isempty(context.NumOrientations)
        return;
    end
    if ~isfield(context, 'Leadfield') || isempty(context.Leadfield)
        return;
    end

    nLocations = localGeometryLocationCount(context);
    if isempty(nLocations)
        return;
    end
    nComponents = size(context.Leadfield, 2);
    ratio = nComponents / nLocations;
    if ~(isfinite(ratio) && ratio >= 1 && ratio == fix(ratio))
        error('SEAL:AlgorithmContext:CannotInferNumOrientations', ...
            ['Leadfield columns (%d) are incompatible with the source-' ...
             'space location count (%d).'], nComponents, nLocations);
    end

    supported = localSupportedOrientations(spec);
    if ~isempty(supported) && ~any(ratio == supported)
        error('SEAL:AlgorithmContext:UnsupportedNumOrientations', ...
            ['Inferred NumOrientations=%d is not supported by ' ...
             'algorithm "%s".'], ratio, localSpecID(spec));
    end
    context.NumOrientations = double(ratio);
    report.DerivedFields{end + 1} = 'NumOrientations';
    report.FieldSources.NumOrientations = ...
        'derived:Leadfield/source_geometry';
end


function nLocations = localGeometryLocationCount(context)
    counts = [];
    labels = {};

    if isfield(context, 'SourceSpaceInfo') && ...
            isstruct(context.SourceSpaceInfo) && ...
            isscalar(context.SourceSpaceInfo)
        [vertices, hasVertices] = localStructField( ...
            context.SourceSpaceInfo, 'Vertices');
        if hasVertices && ~isempty(vertices)
            counts(end + 1) = size(vertices, 1);
            labels{end + 1} = 'SourceSpaceInfo.Vertices';
        end
    end
    if isfield(context, 'VertConn') && ~isempty(context.VertConn)
        counts(end + 1) = size(context.VertConn, 1);
        labels{end + 1} = 'VertConn';
    end

    if isempty(counts)
        nLocations = [];
        return;
    end
    if any(counts ~= counts(1))
        error('SEAL:AlgorithmContext:SourceSpaceGeometryMismatch', ...
            'Source-space location counts disagree between %s.', ...
            strjoin(labels, ' and '));
    end
    nLocations = counts(1);
end


function localValidateDataAndLeadfield(context)
    if isfield(context, 'Data') && ~isempty(context.Data)
        data = context.Data;
        if ~(isnumeric(data) && ndims(data) <= 3 && ...
                all(isfinite(data(:))))
            error('SEAL:AlgorithmContext:InvalidData', ...
                'Data must be a finite numeric 2-D or 3-D array.');
        end
    end
    if isfield(context, 'Leadfield') && ~isempty(context.Leadfield)
        leadfield = context.Leadfield;
        if ~(isnumeric(leadfield) && ismatrix(leadfield) && ...
                all(isfinite(leadfield(:))))
            error('SEAL:AlgorithmContext:InvalidLeadfield', ...
                'Leadfield must be a finite numeric 2-D matrix.');
        end
    end
    if isfield(context, 'Data') && ~isempty(context.Data) && ...
            isfield(context, 'Leadfield') && ~isempty(context.Leadfield) && ...
            size(context.Data, 1) ~= size(context.Leadfield, 1)
        error('SEAL:AlgorithmContext:SensorDimensionMismatch', ...
            'Data rows (%d) must equal Leadfield rows (%d).', ...
            size(context.Data, 1), size(context.Leadfield, 1));
    end
end


function localValidateContext(context, spec, preserveEmptyNoise)
    localValidateDataAndLeadfield(context);
    nChannels = localNumChannels(context);

    if isfield(context, 'SourceSpaceInfo') && ...
            ~isempty(context.SourceSpaceInfo) && ...
            ~(isstruct(context.SourceSpaceInfo) && ...
              isscalar(context.SourceSpaceInfo))
        error('SEAL:AlgorithmContext:InvalidSourceSpaceInfo', ...
            'SourceSpaceInfo must be a scalar struct.');
    end

    if isfield(context, 'NoiseCovariance') && ...
            ~isempty(context.NoiseCovariance)
        covariance = context.NoiseCovariance;
        if ~(isnumeric(covariance) && ismatrix(covariance) && ...
                all(isfinite(covariance(:))) && ...
                ~isempty(nChannels) && ...
                isequal(size(covariance), [nChannels, nChannels]))
            error('SEAL:AlgorithmContext:InvalidNoiseCovariance', ...
                'NoiseCovariance must be a finite Nsensor-by-Nsensor matrix.');
        end
    elseif isfield(context, 'NoiseCovariance') && ...
            isempty(context.NoiseCovariance) && ~preserveEmptyNoise
        error('SEAL:AlgorithmContext:InvalidNoiseCovariance', ...
            ['An empty NoiseCovariance requires ' ...
             'Options.PreserveEmptyNoiseCovariance=true.']);
    end

    if isfield(context, 'NoiseObservationMatrix') && ...
            ~isempty(context.NoiseObservationMatrix)
        observation = context.NoiseObservationMatrix;
        if ~(isnumeric(observation) && ismatrix(observation) && ...
                all(isfinite(observation(:))) && ...
                ~isempty(nChannels) && size(observation, 1) == nChannels)
            error('SEAL:AlgorithmContext:InvalidNoiseObservationMatrix', ...
                ['NoiseObservationMatrix must be a finite matrix with ' ...
                 'one row per sensor.']);
        end
    end

    nLocations = [];
    if isfield(context, 'NumOrientations') && ...
            ~isempty(context.NumOrientations)
        nOrientations = context.NumOrientations;
        if ~(isnumeric(nOrientations) && isreal(nOrientations) && ...
                isscalar(nOrientations) && isfinite(nOrientations) && ...
                nOrientations >= 1 && ...
                nOrientations == fix(nOrientations))
            error('SEAL:AlgorithmContext:InvalidNumOrientations', ...
                'NumOrientations must be a finite positive integer.');
        end
        supported = localSupportedOrientations(spec);
        if ~isempty(supported) && ~any(nOrientations == supported)
            error('SEAL:AlgorithmContext:UnsupportedNumOrientations', ...
                'NumOrientations=%d is not supported by algorithm "%s".', ...
                nOrientations, localSpecID(spec));
        end
        if isfield(context, 'Leadfield') && ~isempty(context.Leadfield)
            nComponents = size(context.Leadfield, 2);
            if mod(nComponents, nOrientations) ~= 0
                error('SEAL:AlgorithmContext:LeadfieldOrientationMismatch', ...
                    ['Leadfield columns (%d) must be divisible by ' ...
                     'NumOrientations (%d).'], ...
                    nComponents, nOrientations);
            end
            nLocations = nComponents / nOrientations;
        end
    end

    if isfield(context, 'VertConn') && ~isempty(context.VertConn)
        vertConn = context.VertConn;
        if ~((isnumeric(vertConn) || islogical(vertConn)) && ...
                ismatrix(vertConn) && ...
                size(vertConn, 1) == size(vertConn, 2) && ...
                all(isfinite(double(vertConn(:)))))
            error('SEAL:AlgorithmContext:InvalidVertConn', ...
                'VertConn must be a finite numeric or logical square matrix.');
        end
        if ~isempty(nLocations) && size(vertConn, 1) ~= nLocations
            error('SEAL:AlgorithmContext:VertConnDimensionMismatch', ...
                ['VertConn must be %d-by-%d for the current leadfield ' ...
                 'and NumOrientations.'], nLocations, nLocations);
        end
    end

    if isfield(context, 'SourceSpaceInfo') && ...
            isstruct(context.SourceSpaceInfo) && ...
            isscalar(context.SourceSpaceInfo)
        [vertices, hasVertices] = localStructField( ...
            context.SourceSpaceInfo, 'Vertices');
        if hasVertices && ~isempty(vertices)
            if ~(isnumeric(vertices) && ismatrix(vertices) && ...
                    all(isfinite(vertices(:))))
                error('SEAL:AlgorithmContext:InvalidVertices', ...
                    'SourceSpaceInfo.Vertices must be a finite numeric matrix.');
            end
            if ~isempty(nLocations) && size(vertices, 1) ~= nLocations
                error('SEAL:AlgorithmContext:VertexDimensionMismatch', ...
                    ['SourceSpaceInfo.Vertices must contain %d rows for ' ...
                     'the current leadfield and NumOrientations.'], ...
                    nLocations);
            end
        end
    end

    if isfield(context, 'SamplingRate') && ~isempty(context.SamplingRate)
        value = context.SamplingRate;
        if ~(isnumeric(value) && isreal(value) && isscalar(value) && ...
                isfinite(value) && value > 0)
            error('SEAL:AlgorithmContext:InvalidSamplingRate', ...
                'SamplingRate must be a finite positive scalar.');
        end
    end

    if isfield(context, 'DepthWeightExp') && ...
            ~isempty(context.DepthWeightExp)
        value = context.DepthWeightExp;
        if ~(isnumeric(value) && isreal(value) && isscalar(value) && ...
                isfinite(value) && value >= 0)
            error('SEAL:AlgorithmContext:InvalidDepthWeightExp', ...
                'DepthWeightExp must be a finite nonnegative scalar.');
        end
    end
    if isfield(context, 'DepthWeightLimit') && ...
            ~isempty(context.DepthWeightLimit)
        value = context.DepthWeightLimit;
        if ~(isnumeric(value) && isreal(value) && isscalar(value) && ...
                isfinite(value) && value > 0)
            error('SEAL:AlgorithmContext:InvalidDepthWeightLimit', ...
                'DepthWeightLimit must be a finite positive scalar.');
        end
    end
    if isfield(context, 'DepthLeadfield') && ...
            ~isempty(context.DepthLeadfield)
        value = context.DepthLeadfield;
        if ~(isnumeric(value) && ismatrix(value) && ...
                all(isfinite(value(:))) && ...
                ~isempty(nChannels) && size(value, 1) == nChannels)
            error('SEAL:AlgorithmContext:InvalidDepthLeadfield', ...
                ['DepthLeadfield must be a finite matrix with one row ' ...
                 'per sensor.']);
        end
    end
    if isfield(context, 'MicrostateMaps') && ...
            ~isempty(context.MicrostateMaps)
        value = context.MicrostateMaps;
        if ~(isnumeric(value) && ismatrix(value) && ...
                all(isfinite(value(:))) && ...
                ~isempty(nChannels) && size(value, 1) == nChannels)
            error('SEAL:AlgorithmContext:InvalidMicrostateMaps', ...
                ['MicrostateMaps must be a finite matrix with one row ' ...
                 'per sensor.']);
        end
    end
    if isfield(context, 'CancelCheck') && ...
            ~isempty(context.CancelCheck) && ...
            ~isa(context.CancelCheck, 'function_handle')
        error('SEAL:AlgorithmContext:InvalidCancelCheck', ...
            'CancelCheck must be a function handle.');
    end
end


function localValidateRequiredInputs( ...
        context, spec, preserveEmptyNoise)
    if ~isfield(spec, 'Requirements') || ...
            ~(isstruct(spec.Requirements) && isscalar(spec.Requirements))
        return;
    end

    requirements = {};
    if isfield(spec.Requirements, 'RequiredInputs')
        requirements = [requirements, localTextCell( ...
            spec.Requirements.RequiredInputs, ...
            'spec.Requirements.RequiredInputs')];
    end
    if isfield(spec.Requirements, 'ContextFields')
        requirements = [requirements, localTextCell( ...
            spec.Requirements.ContextFields, ...
            'spec.Requirements.ContextFields')];
    end
    requirements = unique(requirements, 'stable');

    missing = {};
    for index = 1:numel(requirements)
        fieldName = requirements{index};
        explicitlyPreservedEmptyNoise = ...
            preserveEmptyNoise && ...
            strcmp(fieldName, 'NoiseCovariance') && ...
            isfield(context, fieldName);
        if (~isfield(context, fieldName) || ...
                isempty(context.(fieldName))) && ...
                ~explicitlyPreservedEmptyNoise
            missing{end + 1} = fieldName; %#ok<AGROW>
        end
    end
    if ~isempty(missing)
        error('SEAL:AlgorithmContext:MissingRequiredInput', ...
            'Algorithm "%s" is missing required context input(s): %s.', ...
            localSpecID(spec), strjoin(missing, ', '));
    end
end


function value = localContextOption(context, fieldName, fallback)
    value = fallback;
    if ~isfield(context, 'Options') || ...
            ~(isstruct(context.Options) && ...
              isscalar(context.Options)) || ...
            ~isfield(context.Options, fieldName)
        return;
    end
    candidate = context.Options.(fieldName);
    if ~localLogicalOption(candidate)
        error('SEAL:AlgorithmContext:InvalidOption', ...
            'Options.%s must be a scalar logical value.', fieldName);
    end
    value = logical(candidate);
end


function nChannels = localNumChannels(context)
    if isfield(context, 'Data') && ~isempty(context.Data)
        nChannels = size(context.Data, 1);
    elseif isfield(context, 'Leadfield') && ~isempty(context.Leadfield)
        nChannels = size(context.Leadfield, 1);
    else
        nChannels = [];
    end
end


function supported = localSupportedOrientations(spec)
    supported = [];
    if isfield(spec, 'Capabilities') && ...
            isstruct(spec.Capabilities) && ...
            isscalar(spec.Capabilities) && ...
            isfield(spec.Capabilities, 'Orientations')
        value = spec.Capabilities.Orientations;
        if isnumeric(value) && isreal(value) && ...
                all(isfinite(value(:))) && ...
                all(value(:) >= 1) && ...
                all(value(:) == fix(value(:)))
            supported = reshape(double(value), 1, []);
        end
    end
end


function values = localTextCell(values, fieldName)
    while iscell(values) && numel(values) == 1 && iscell(values{1})
        values = values{1};
    end
    if isempty(values)
        values = {};
        return;
    end
    if localIsTextScalar(values)
        values = {char(values)};
        return;
    end
    if ~iscell(values)
        error('SEAL:AlgorithmContext:InvalidSpecification', ...
            '%s must be text or a cell array of text.', fieldName);
    end
    for index = 1:numel(values)
        if ~localIsTextScalar(values{index})
            error('SEAL:AlgorithmContext:InvalidSpecification', ...
                '%s must contain only text values.', fieldName);
        end
        values{index} = char(values{index});
    end
    values = reshape(values, 1, []);
end


function [value, found] = localStructField(structure, fieldName)
    value = [];
    found = false;
    names = fieldnames(structure);
    match = find(strcmpi(names, fieldName), 1, 'first');
    if ~isempty(match)
        value = structure.(names{match});
        found = true;
    end
end


function result = localValuesEqual(left, right)
    if isstruct(left) && isstruct(right) && ...
            isequal(size(left), size(right))
        try
            left = orderfields(left);
            right = orderfields(right);
        catch
            result = false;
            return;
        end
    end
    result = isequaln(left, right);
end


function identifier = localSpecID(spec)
    if isfield(spec, 'ID') && localIsTextScalar(spec.ID) && ...
            ~isempty(spec.ID)
        identifier = char(spec.ID);
    else
        identifier = '<unspecified>';
    end
end


function result = localLogicalOption(value)
    result = (islogical(value) && isscalar(value)) || ...
        (isnumeric(value) && isreal(value) && isscalar(value) && ...
         isfinite(value) && any(value == [0, 1]));
end


function result = localIsTextScalar(value)
    result = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value));
end
