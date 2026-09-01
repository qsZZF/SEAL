function [policy, report] = seal_resolveExecutionPolicy(requestedPolicy)
%SEAL_RESOLVEEXECUTIONPOLICY Resolve a validated execution policy.
%   [policy, report] = seal_resolveExecutionPolicy(requestedPolicy)
%   accepts an empty value, a profile name, or a scalar struct containing
%   a profile and individual policy overrides. Supported profiles are:
%       canonical, legacy_batch, and legacy_quick.
%
%   CompatibilityProfile is accepted as an alias of Profile. Policy field
%   names are case-insensitive, but unknown fields are rejected. The noise
%   strategy aliases brainstorm_reg, none, and raw resolve to brainstorm,
%   identity, and unwhitened, respectively.

    policySchema = 'phase4-execution-policy-v1';
    reportSchema = 'phase4-execution-policy-report-v1';

    if nargin < 1 || localIsEmptyRequest(requestedPolicy)
        request = struct();
        providedFields = {};
    elseif localIsTextScalar(requestedPolicy)
        request = struct('Profile', requestedPolicy);
        providedFields = {'Profile'};
    elseif isstruct(requestedPolicy) && isscalar(requestedPolicy)
        request = requestedPolicy;
        [providedFields, inputFields, mappedFields] = ...
            localValidateInputFields(request);
        localValidateDuplicateFields(mappedFields, inputFields);
    else
        error('SEAL:ExecutionPolicy:InvalidRequest', ...
            ['requestedPolicy must be empty, a scalar profile name, ' ...
             'or a scalar struct.']);
    end

    if ~exist('inputFields', 'var')
        inputFields = fieldnames(request);
    end

    [schemaValue, hasSchema] = localReadField( ...
        request, inputFields, 'SchemaVersion');
    if hasSchema
        schemaValue = localNormalizeText( ...
            schemaValue, 'SchemaVersion');
        if ~strcmp(schemaValue, policySchema)
            error('SEAL:ExecutionPolicy:UnsupportedSchemaVersion', ...
                'SchemaVersion must be "%s", not "%s".', ...
                policySchema, schemaValue);
        end
    end

    profile = localResolveRequestedProfile(request, inputFields);
    policy = localProfileDefaults(profile, policySchema);

    overrideFields = {
        'TrialMode'
        'NoiseStrategy'
        'NoiseRegularization'
        'BaselineSamples'
        'CovarianceFloorRelative'
        'MissingNoiseCovariancePolicy'
        'InvalidNoiseCovariancePolicy'
        'PassThroughNoiseCovariance'
        'LegacyConcatenateOutput'
        };
    for fieldIndex = 1:numel(overrideFields)
        fieldName = overrideFields{fieldIndex};
        [value, found] = localReadField(request, inputFields, fieldName);
        if found
            policy.(fieldName) = value;
        end
    end

    policy = localValidateAndNormalizePolicy(policy);

    defaultableFields = [{'Profile'}; overrideFields];
    defaultsApplied = defaultableFields( ...
        ~ismember(defaultableFields, providedFields));

    report = struct();
    report.SchemaVersion = reportSchema;
    report.Profile = policy.Profile;
    report.ProvidedFields = reshape(providedFields, 1, []);
    report.DefaultsApplied = reshape(defaultsApplied, 1, []);
end


function result = localIsEmptyRequest(value)
    result = isempty(value);
    if ~result && localIsTextScalar(value)
        result = isempty(strtrim(char(value)));
    end
end


function [providedFields, inputFields, mappedFields] = ...
        localValidateInputFields(request)
    inputFields = fieldnames(request);
    canonicalFields = {
        'SchemaVersion'
        'Profile'
        'TrialMode'
        'NoiseStrategy'
        'NoiseRegularization'
        'BaselineSamples'
        'CovarianceFloorRelative'
        'MissingNoiseCovariancePolicy'
        'InvalidNoiseCovariancePolicy'
        'PassThroughNoiseCovariance'
        'LegacyConcatenateOutput'
        'CompatibilityProfile'
        };
    mappedFields = cell(size(inputFields));

    for fieldIndex = 1:numel(inputFields)
        match = find(strcmpi(inputFields{fieldIndex}, canonicalFields), ...
            1, 'first');
        if isempty(match)
            error('SEAL:ExecutionPolicy:UnknownField', ...
                'Unknown execution-policy field "%s".', ...
                inputFields{fieldIndex});
        end
        mappedFields{fieldIndex} = canonicalFields{match};
        if strcmp(mappedFields{fieldIndex}, 'CompatibilityProfile')
            mappedFields{fieldIndex} = 'Profile';
        end
    end
    providedFields = unique(mappedFields, 'stable');
end


function localValidateDuplicateFields(mappedFields, inputFields)
    profileCount = sum(strcmpi(inputFields, 'Profile'));
    compatibilityCount = sum(strcmpi( ...
        inputFields, 'CompatibilityProfile'));
    if profileCount > 1 || compatibilityCount > 1
        error('SEAL:ExecutionPolicy:DuplicateField', ...
            'Execution-policy fields may only be supplied once.');
    end

    fieldsToCheck = unique(mappedFields, 'stable');
    fieldsToCheck(strcmp(fieldsToCheck, 'Profile')) = [];
    for fieldIndex = 1:numel(fieldsToCheck)
        if sum(strcmp(mappedFields, fieldsToCheck{fieldIndex})) > 1
            error('SEAL:ExecutionPolicy:DuplicateField', ...
                'Execution-policy field "%s" was supplied more than once.', ...
                fieldsToCheck{fieldIndex});
        end
    end
end


function profile = localResolveRequestedProfile(request, inputFields)
    [profileValue, hasProfile] = localReadField( ...
        request, inputFields, 'Profile');
    [compatibilityValue, hasCompatibility] = localReadField( ...
        request, inputFields, 'CompatibilityProfile');

    if hasProfile
        profile = localNormalizeProfile(profileValue);
    elseif hasCompatibility
        profile = localNormalizeProfile(compatibilityValue);
    else
        profile = 'canonical';
    end

    if hasProfile && hasCompatibility
        compatibilityProfile = localNormalizeProfile( ...
            compatibilityValue);
        if ~strcmp(profile, compatibilityProfile)
            error('SEAL:ExecutionPolicy:ProfileAliasConflict', ...
                ['Profile and CompatibilityProfile must identify the ' ...
                 'same execution profile when both are supplied.']);
        end
    end
end


function profile = localNormalizeProfile(value)
    profile = lower(localNormalizeText(value, 'Profile'));
    supported = {'canonical', 'legacy_batch', 'legacy_quick'};
    if ~any(strcmp(profile, supported))
        error('SEAL:ExecutionPolicy:UnsupportedProfile', ...
            ['Profile must be canonical, legacy_batch, or legacy_quick, ' ...
             'not "%s".'], profile);
    end
end


function policy = localProfileDefaults(profile, policySchema)
    policy = struct();
    policy.SchemaVersion = policySchema;
    policy.Profile = profile;
    policy.NoiseRegularization = 0.1;
    policy.BaselineSamples = 90;
    policy.CovarianceFloorRelative = 1e-6;

    switch profile
        case 'canonical'
            policy.TrialMode = 'independent';
            policy.NoiseStrategy = 'brainstorm';
            policy.MissingNoiseCovariancePolicy = 'baseline';
            policy.InvalidNoiseCovariancePolicy = 'error';
            policy.PassThroughNoiseCovariance = 'empty';
            policy.LegacyConcatenateOutput = false;
        case 'legacy_batch'
            policy.TrialMode = 'concatenate';
            policy.NoiseStrategy = 'unwhitened';
            policy.MissingNoiseCovariancePolicy = 'identity';
            policy.InvalidNoiseCovariancePolicy = 'identity';
            policy.PassThroughNoiseCovariance = 'empty';
            policy.LegacyConcatenateOutput = true;
        case 'legacy_quick'
            policy.TrialMode = 'independent';
            policy.NoiseStrategy = 'brainstorm';
            policy.MissingNoiseCovariancePolicy = 'baseline';
            policy.InvalidNoiseCovariancePolicy = 'identity';
            policy.PassThroughNoiseCovariance = 'identity';
            policy.LegacyConcatenateOutput = false;
        otherwise
            error('SEAL:ExecutionPolicy:UnsupportedProfile', ...
                'Unsupported execution profile "%s".', profile);
    end

    policy = orderfields(policy, {
        'SchemaVersion'
        'Profile'
        'TrialMode'
        'NoiseStrategy'
        'NoiseRegularization'
        'BaselineSamples'
        'CovarianceFloorRelative'
        'MissingNoiseCovariancePolicy'
        'InvalidNoiseCovariancePolicy'
        'PassThroughNoiseCovariance'
        'LegacyConcatenateOutput'
        });
end


function policy = localValidateAndNormalizePolicy(policy)
    policy.TrialMode = localNormalizeChoice( ...
        policy.TrialMode, 'TrialMode', ...
        {'independent', 'concatenate', 'reject'});

    policy.NoiseStrategy = lower(localNormalizeText( ...
        policy.NoiseStrategy, 'NoiseStrategy'));
    switch policy.NoiseStrategy
        case 'brainstorm_reg'
            policy.NoiseStrategy = 'brainstorm';
        case 'none'
            policy.NoiseStrategy = 'identity';
        case 'raw'
            policy.NoiseStrategy = 'unwhitened';
    end
    supportedNoiseStrategies = {
        'brainstorm'
        'precomputed'
        'baseline'
        'data_cov'
        'identity'
        'pass_through'
        'unwhitened'
        };
    if ~any(strcmp(policy.NoiseStrategy, supportedNoiseStrategies))
        error('SEAL:ExecutionPolicy:UnsupportedNoiseStrategy', ...
            ['NoiseStrategy must be brainstorm, precomputed, baseline, ' ...
             'data_cov, identity, pass_through, or unwhitened, not "%s".'], ...
            policy.NoiseStrategy);
    end

    policy.NoiseRegularization = localBoundedScalar( ...
        policy.NoiseRegularization, 'NoiseRegularization', ...
        0, 1, true, true);
    policy.BaselineSamples = localPositiveInteger( ...
        policy.BaselineSamples, 'BaselineSamples');
    policy.CovarianceFloorRelative = localBoundedScalar( ...
        policy.CovarianceFloorRelative, ...
        'CovarianceFloorRelative', 0, 1, false, true);

    policy.MissingNoiseCovariancePolicy = localNormalizeChoice( ...
        policy.MissingNoiseCovariancePolicy, ...
        'MissingNoiseCovariancePolicy', ...
        {'baseline', 'identity', 'error'});
    policy.InvalidNoiseCovariancePolicy = localNormalizeChoice( ...
        policy.InvalidNoiseCovariancePolicy, ...
        'InvalidNoiseCovariancePolicy', {'identity', 'error'});
    policy.PassThroughNoiseCovariance = localNormalizeChoice( ...
        policy.PassThroughNoiseCovariance, ...
        'PassThroughNoiseCovariance', {'empty', 'identity'});
    policy.LegacyConcatenateOutput = localLogicalScalar( ...
        policy.LegacyConcatenateOutput, ...
        'LegacyConcatenateOutput');
end


function value = localNormalizeChoice(value, fieldName, supported)
    value = lower(localNormalizeText(value, fieldName));
    if ~any(strcmp(value, supported))
        error('SEAL:ExecutionPolicy:UnsupportedValue', ...
            '%s must be one of: %s. Received "%s".', ...
            fieldName, strjoin(supported, ', '), value);
    end
end


function value = localNormalizeText(value, fieldName)
    if isstring(value)
        if ~isscalar(value)
            error('SEAL:ExecutionPolicy:InvalidTextValue', ...
                '%s must be scalar text.', fieldName);
        end
        value = char(value);
    end
    if ~(ischar(value) && isrow(value))
        error('SEAL:ExecutionPolicy:InvalidTextValue', ...
            '%s must be scalar text.', fieldName);
    end
    value = strtrim(value);
    if isempty(value)
        error('SEAL:ExecutionPolicy:InvalidTextValue', ...
            '%s must not be empty.', fieldName);
    end
end


function value = localBoundedScalar( ...
        value, fieldName, lowerBound, upperBound, ...
        includeLower, includeUpper)
    isValid = isnumeric(value) && isreal(value) && isscalar(value) && ...
        isfinite(value);
    if includeLower
        isValid = isValid && value >= lowerBound;
    else
        isValid = isValid && value > lowerBound;
    end
    if includeUpper
        isValid = isValid && value <= upperBound;
    else
        isValid = isValid && value < upperBound;
    end
    if ~isValid
        error('SEAL:ExecutionPolicy:InvalidNumericValue', ...
            '%s must be a finite scalar in its documented range.', ...
            fieldName);
    end
    value = double(value);
end


function value = localPositiveInteger(value, fieldName)
    isValid = isnumeric(value) && isreal(value) && isscalar(value) && ...
        isfinite(value) && value >= 1 && value == fix(value);
    if ~isValid
        error('SEAL:ExecutionPolicy:InvalidNumericValue', ...
            '%s must be a finite positive integer.', fieldName);
    end
    value = double(value);
end


function value = localLogicalScalar(value, fieldName)
    isValidLogical = islogical(value) && isscalar(value);
    isValidNumeric = isnumeric(value) && isreal(value) && ...
        isscalar(value) && isfinite(value) && any(value == [0, 1]);
    if ~(isValidLogical || isValidNumeric)
        error('SEAL:ExecutionPolicy:InvalidLogicalValue', ...
            '%s must be a scalar logical value.', fieldName);
    end
    value = logical(value);
end


function [value, found] = localReadField(request, inputFields, fieldName)
    match = find(strcmpi(inputFields, fieldName), 1, 'first');
    found = ~isempty(match);
    if found
        value = request.(inputFields{match});
    else
        value = [];
    end
end


function result = localIsTextScalar(value)
    result = (ischar(value) && (isrow(value) || isempty(value))) || ...
        (isstring(value) && isscalar(value));
end
