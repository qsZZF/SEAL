function [source, info] = ...
        seal_projectSourceToLocations(rawSource, outputMetadata)
%SEAL_PROJECTSOURCETOLOCATIONS Explicitly produce location-level output.
%   [SOURCE, INFO] = SEAL_PROJECTSOURCETOLOCATIONS(RAW, METADATA) preserves
%   already location-level output and applies one root-sum-of-squares
%   orientation reduction only when METADATA declares component rows with
%   NumOrientations > 1.
%
%   This is an entry-point presentation/persistence transform. It is not
%   part of the solver runner, and RAW is never modified in place.

    if ~(isnumeric(rawSource) && ~isempty(rawSource) && ...
            ndims(rawSource) <= 3 && ...
            all(isfinite(rawSource(:))))
        error('SEAL:SourceProjection:InvalidRawSource', ...
            ['rawSource must be a nonempty finite numeric array with ' ...
             'at most three dimensions.']);
    end
    if ~(isstruct(outputMetadata) && isscalar(outputMetadata))
        error('SEAL:SourceProjection:InvalidMetadata', ...
            'outputMetadata must be a scalar struct.');
    end

    required = {'Layout', 'NumOrientations', ...
        'NumComponents', 'NumLocations', 'ExpectedRows'};
    missing = setdiff(required, fieldnames(outputMetadata));
    if ~isempty(missing)
        error('SEAL:SourceProjection:InvalidMetadata', ...
            'outputMetadata is missing fields: %s.', ...
            strjoin(missing, ', '));
    end

    layout = localLayout(outputMetadata.Layout);
    nOrientations = outputMetadata.NumOrientations;
    nComponents = outputMetadata.NumComponents;
    nLocations = outputMetadata.NumLocations;
    localValidateGeometry( ...
        nOrientations, nComponents, nLocations);
    if size(rawSource, 1) ~= outputMetadata.ExpectedRows
        error('SEAL:SourceProjection:RowCountMismatch', ...
            ['Raw source has %d rows, while the resolved output ' ...
             'contract requires %d.'], ...
            size(rawSource, 1), outputMetadata.ExpectedRows);
    end

    inputSize = size(rawSource);
    applied = false;
    method = 'identity';
    if strcmp(layout, 'locations')
        if size(rawSource, 1) ~= nLocations
            error('SEAL:SourceProjection:LocationRowMismatch', ...
                'Location-level output must contain %d rows.', nLocations);
        end
        source = rawSource;
        reason = 'Solver output is already location-level.';
    elseif nOrientations == 1
        if size(rawSource, 1) ~= nComponents
            error('SEAL:SourceProjection:ComponentRowMismatch', ...
                'Component-level output must contain %d rows.', nComponents);
        end
        source = rawSource;
        reason = 'Fixed orientation has one component per location.';
    else
        if size(rawSource, 1) ~= nComponents
            error('SEAL:SourceProjection:ComponentRowMismatch', ...
                'Component-level output must contain %d rows.', nComponents);
        end
        nTimes = size(rawSource, 2);
        nTrials = size(rawSource, 3);
        grouped = reshape( ...
            rawSource, nOrientations, nLocations, nTimes, nTrials);
        magnitudes = sqrt(sum(abs(grouped) .^ 2, 1));
        source = reshape(magnitudes, nLocations, nTimes, nTrials);
        if ismatrix(rawSource)
            source = reshape(source, nLocations, nTimes);
        end
        applied = true;
        method = 'orientation_rss';
        reason = ['Component rows were explicitly reduced once using ' ...
            'root-sum-of-squares across orientations.'];
    end

    info = struct();
    info.SchemaVersion = 'phase3-source-projection-v1';
    info.InputLayout = layout;
    info.OutputLayout = 'locations';
    info.Applied = applied;
    info.Method = method;
    info.Reason = reason;
    info.NumOrientations = nOrientations;
    info.NumComponents = nComponents;
    info.NumLocations = nLocations;
    info.InputSize = inputSize;
    info.OutputSize = size(source);
    info.RawSourceModified = false;
    info.MustNotReduceAgain = true;
end


function layout = localLayout(value)
    if isstring(value)
        if ~isscalar(value)
            error('SEAL:SourceProjection:InvalidLayout', ...
                'Layout must be scalar text.');
        end
        value = char(value);
    end
    if ~(ischar(value) && isrow(value))
        error('SEAL:SourceProjection:InvalidLayout', ...
            'Layout must be scalar text.');
    end
    switch lower(strtrim(value))
        case {'component', 'components'}
            layout = 'components';
        case {'location', 'locations'}
            layout = 'locations';
        otherwise
            error('SEAL:SourceProjection:InvalidLayout', ...
                'Layout must be components or locations.');
    end
end


function localValidateGeometry( ...
        nOrientations, nComponents, nLocations)
    values = [nOrientations, nComponents, nLocations];
    if ~(isnumeric(values) && isreal(values) && ...
            numel(values) == 3 && all(isfinite(values)) && ...
            all(values >= 1) && all(values == fix(values)))
        error('SEAL:SourceProjection:InvalidGeometry', ...
            'Orientation, component, and location counts must be positive integers.');
    end
    if nComponents ~= nOrientations * nLocations
        error('SEAL:SourceProjection:InvalidGeometry', ...
            ['NumComponents must equal NumOrientations multiplied by ' ...
             'NumLocations.']);
    end
end
