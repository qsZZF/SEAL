function [context, overrides, report] = ...
        seal_adaptLegacyAlgorithmInputs( ...
            algorithmIdentifier, context, legacyParameters)
%SEAL_ADAPTLEGACYALGORITHMINPUTS Split legacy entry-point inputs.
%   [CONTEXT, OVERRIDES, REPORT] = SEAL_ADAPTLEGACYALGORITHMINPUTS(
%   ID, CONTEXT, LEGACYPARAMETERS) moves framework-owned resources out of
%   legacy GUI/Quick/Batch parameter structs, removes persistence metadata,
%   and leaves only registered algorithm overrides for seal_runAlgorithm.
%
%   Existing nonempty CONTEXT values take precedence over duplicate legacy
%   fields because preprocessing and project resources are authoritative at
%   an entry-point boundary.

    if nargin < 2 || ~(isstruct(context) && isscalar(context))
        error('SEAL:EntryAdapter:InvalidContext', ...
            'context must be a scalar struct.');
    end
    if nargin < 3 || isempty(legacyParameters)
        legacyParameters = struct();
    end
    if ~(isstruct(legacyParameters) && isscalar(legacyParameters))
        error('SEAL:EntryAdapter:InvalidParameters', ...
            'legacyParameters must be a scalar struct.');
    end

    spec = seal_getAlgorithmSpec(algorithmIdentifier);
    overrides = legacyParameters;
    report = struct();
    report.SchemaVersion = 'phase3-entry-adaptation-v1';
    report.AlgorithmID = spec.ID;
    report.MovedContextFields = struct( ...
        'ParameterField', {}, 'ContextField', {}, 'Action', {});
    report.RemovedMetadataFields = {};
    report.SanitizedFields = {};
    report.IgnoredFrameworkOverrides = {};

    if strcmp(spec.ID, 'BESTIES')
        [~, noiseTokenName, hasNoiseToken] = ...
            localField(overrides, 'NoiseObservationMatrix');
        if hasNoiseToken
            overrides = rmfield(overrides, noiseTokenName);
            report.SanitizedFields{end + 1} = ...
                ['NoiseObservationMatrix:' ...
                 'discarded_unused_legacy_token'];
        end
    end

    resourceDefinitions = {
        'Data', {'Data', 'X', 'Signal', 'SensorData'}
        'Leadfield', {'Leadfield', 'LeadField', 'L', 'Gain', 'Forward'}
        'SourceSpaceInfo', {'SourceSpaceInfo', 'Cortex', 'CortexModel'}
        'VertConn', {'VertConn'}
        'NoiseCovariance', {'NoiseCovariance', 'NoiseCov', 'R'}
        'NoiseObservationMatrix', {'NoiseObservationMatrix', 'Eye_N'}
        'NumOrientations', {'NumOrientations', 'nO', 'OrientationCount'}
        'SamplingRate', {'SamplingRate', 'Srate', 'srate', 'fs'}
        'DepthWeightExp', {'DepthWeightExp'}
        'DepthWeightLimit', {'DepthWeightLimit'}
        'DepthLeadfield', {'DepthLeadfield'}
        'MicrostateMaps', {'MicrostateMaps'}
        'CancelCheck', {'CancelCheck'}
        };

    for definitionIndex = 1:size(resourceDefinitions, 1)
        canonicalName = resourceDefinitions{definitionIndex, 1};
        aliases = resourceDefinitions{definitionIndex, 2};
        [context, overrides, records, ignored] = ...
            localMoveResource( ...
                context, overrides, canonicalName, aliases);
        report.MovedContextFields = [ ...
            report.MovedContextFields, records];
        report.IgnoredFrameworkOverrides = [ ...
            report.IgnoredFrameworkOverrides, ignored];
    end

    [context, overrides, optionReport] = ...
        localMoveEntryOptions(context, overrides);
    report.RemovedMetadataFields = [ ...
        report.RemovedMetadataFields, ...
        optionReport.RemovedMetadataFields];
    report.MovedContextFields = [ ...
        report.MovedContextFields, optionReport.MovedContextFields];

    metadataNames = { ...
        'Algorithm', 'AlgorithmName', 'Algrithm', ...
        'AlgorithmKey', 'AlgorithmInfo', ...
        'name', 'desc', 'metadata', ...
        'ResultFolderPath', 'ResultFolder', 'ResultPath', ...
        'parentDataName', 'isSimu', 'SimuSourcePath', ...
        'IsTrialSplit', 'TrialIndex', 'TrialCount', ...
        'TrialRange', 'TrialBoundaries', 'TrialTimePoints', ...
        'BatchID', 'RecipeIndex', ...
        'Time', 'TimeVector', 'TimeStart', 'TimeEnd', ...
        'NoiseWhitening', 'WhiteningInfo', ...
        'ResolvedParameters', 'RequestedParameters', ...
        'OutputMetadata', ...
        'ProjectionInfo', 'AdaptationInfo', ...
        'RunnerInfo', 'ExecutionSummary', ...
        'ExecutionPolicy', 'ExecutionPolicyReport', ...
        'Package', 'CreatedDate', 'FieldMap', ...
        'SourceSize', 'DataSize', 'OriginalDataSize', ...
        'ResultDataSize', 'PersistenceShape', 'LeadfieldSize', ...
        'CortexVertexCount'};
    [overrides, removedMetadata] = ...
        localRemoveFields(overrides, metadataNames);
    report.RemovedMetadataFields = [ ...
        report.RemovedMetadataFields, removedMetadata];

    if strcmp(spec.ID, 'BlockChampagne')
        [atlasValue, atlasName, hasAtlas] = ...
            localField(overrides, 'AtlasConstraints');
        if hasAtlas && isnumeric(atlasValue) && ...
                isscalar(atlasValue) && atlasValue == 0
            overrides = rmfield(overrides, atlasName);
            report.SanitizedFields{end + 1} = ...
                'AtlasConstraints:legacy_zero_to_canonical_default';
        end
    end

    report.RemovedMetadataFields = reshape(unique( ...
        report.RemovedMetadataFields, 'stable'), 1, []);
    report.SanitizedFields = reshape(unique( ...
        report.SanitizedFields, 'stable'), 1, []);
    report.IgnoredFrameworkOverrides = reshape(unique( ...
        report.IgnoredFrameworkOverrides, 'stable'), 1, []);
    report.OverrideFields = reshape(fieldnames(overrides), 1, []);
    report.ContextFields = reshape(fieldnames(context), 1, []);
end


function [context, parameters, records, ignored] = ...
        localMoveResource(context, parameters, canonicalName, aliases)
    records = struct( ...
        'ParameterField', {}, 'ContextField', {}, 'Action', {});
    ignored = {};
    parameterNames = fieldnames(parameters);

    for aliasIndex = 1:numel(aliases)
        match = find(strcmpi(parameterNames, aliases{aliasIndex}), ...
            1, 'first');
        if isempty(match)
            continue;
        end
        parameterName = parameterNames{match};
        value = parameters.(parameterName);
        parameters = rmfield(parameters, parameterName);
        parameterNames = fieldnames(parameters);

        if strcmp(canonicalName, 'NoiseObservationMatrix') && ...
                localIsTextScalar(value) && ...
                strcmpi(strtrim(char(value)), 'eye')
            nChannels = localChannelCount(context);
            if ~isempty(nChannels)
                value = eye(nChannels);
            end
        end

        hasContext = isfield(context, canonicalName);
        contextValueIsAuthoritative = hasContext && ...
            ~isempty(context.(canonicalName));
        if contextValueIsAuthoritative
            action = 'context_precedence';
            if ~isequaln(context.(canonicalName), value)
                ignored{end + 1} = parameterName; %#ok<AGROW>
            end
        else
            context.(canonicalName) = value;
            action = 'moved_to_context';
        end

        record = struct( ...
            'ParameterField', parameterName, ...
            'ContextField', canonicalName, ...
            'Action', action);
        records(end + 1) = record; %#ok<AGROW>
    end
end


function [context, parameters, report] = ...
        localMoveEntryOptions(context, parameters)
    report = struct( ...
        'RemovedMetadataFields', {{}}, ...
        'MovedContextFields', struct( ...
            'ParameterField', {}, 'ContextField', {}, 'Action', {}));

    optionDefinitions = {
        'TrialMode', 'TrialMode'
        'PreserveEmptyNoiseCovariance', ...
            'PreserveEmptyNoiseCovariance'
        };
    for index = 1:size(optionDefinitions, 1)
        parameterKey = optionDefinitions{index, 1};
        optionKey = optionDefinitions{index, 2};
        [value, actualName, found] = ...
            localField(parameters, parameterKey);
        if ~found
            continue;
        end
        parameters = rmfield(parameters, actualName);
        if ~isfield(context, 'Options') || ...
                ~(isstruct(context.Options) && ...
                  isscalar(context.Options))
            context.Options = struct();
        end
        if ~isfield(context.Options, optionKey) || ...
                isempty(context.Options.(optionKey))
            context.Options.(optionKey) = value;
            action = 'moved_to_context_options';
        else
            action = 'context_precedence';
        end
        report.RemovedMetadataFields{end + 1} = actualName;
        report.MovedContextFields(end + 1) = struct( ... %#ok<AGROW>
            'ParameterField', actualName, ...
            'ContextField', ['Options.' optionKey], ...
            'Action', action);
    end
end


function [structure, removed] = localRemoveFields( ...
        structure, requestedNames)
    removed = {};
    for index = 1:numel(requestedNames)
        [~, actualName, found] = ...
            localField(structure, requestedNames{index});
        if found
            structure = rmfield(structure, actualName);
            removed{end + 1} = actualName; %#ok<AGROW>
        end
    end
end


function [value, actualName, found] = localField(structure, requestedName)
    value = [];
    actualName = '';
    found = false;
    names = fieldnames(structure);
    match = find(strcmpi(names, requestedName), 1, 'first');
    if ~isempty(match)
        actualName = names{match};
        value = structure.(actualName);
        found = true;
    end
end


function nChannels = localChannelCount(context)
    if isfield(context, 'Data') && ~isempty(context.Data)
        nChannels = size(context.Data, 1);
    elseif isfield(context, 'Leadfield') && ...
            ~isempty(context.Leadfield)
        nChannels = size(context.Leadfield, 1);
    else
        nChannels = [];
    end
end


function result = localIsTextScalar(value)
    result = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value));
end
