function Evaluation = seal_prepare_spatiotemporal_evaluation(estimatedSource, simulationInfo, varargin)
%SEAL_PREPARE_SPATIOTEMPORAL_EVALUATION Build a window-aware ESI evaluation case.
%   Evaluation = seal_prepare_spatiotemporal_evaluation(estimatedSource,
%   simulationInfo) aggregates an Nsource-by-Ntime estimate with an L2
%   magnitude, aligns it with s_real, and derives the ground-truth sources
%   that materially contribute within the selected time samples.
%
%   Name-value options:
%       TimeMask                    logical mask over estimate samples
%       TimeWindow                  [start end] in seconds
%       TruthTimeRelativeThreshold  active-time power threshold (1e-6)
%       SourceContributionThreshold minimum truth-energy share (0.01)
%
%   The returned DominantSourceTimeMasks assign each ground-truth-active
%   sample to the source region with the largest instantaneous truth power.
%   They are intended for source-specific AP in temporally separated cases.

    parser = inputParser;
    addRequired(parser, 'estimatedSource', ...
        @(x) isnumeric(x) && ismatrix(x) && ~isempty(x));
    addRequired(parser, 'simulationInfo', @isstruct);
    addParameter(parser, 'TimeMask', [], ...
        @(x) isempty(x) || islogical(x) || isnumeric(x));
    addParameter(parser, 'TimeWindow', [], ...
        @(x) isempty(x) || (isnumeric(x) && isreal(x) && ...
        numel(x) == 2 && all(isfinite(x(:))) && x(1) <= x(2)));
    addParameter(parser, 'TruthTimeRelativeThreshold', 1e-6, ...
        @(x) isnumeric(x) && isreal(x) && isscalar(x) && ...
        isfinite(x) && x >= 0 && x < 1);
    addParameter(parser, 'SourceContributionThreshold', 0.01, ...
        @(x) isnumeric(x) && isreal(x) && isscalar(x) && ...
        isfinite(x) && x >= 0 && x < 1);
    parse(parser, estimatedSource, simulationInfo, varargin{:});

    estimatedSource = double(parser.Results.estimatedSource);
    if isvector(estimatedSource)
        estimatedSource = estimatedSource(:);
    end
    [numSources, numTime] = size(estimatedSource);
    timeVector = resolve_time_vector(simulationInfo, numTime);

    sourceRegions = normalize_source_regions(simulationInfo, numSources);
    seedRegions = normalize_seed_regions(simulationInfo, numSources);
    numTruthSources = numel(sourceRegions);

    hasTrueTimeSeries = isfield(simulationInfo, 's_real') && ...
        ~isempty(simulationInfo.s_real);
    trueSource = [];
    if hasTrueTimeSeries
        trueSource = double(simulationInfo.s_real);
        if isvector(trueSource)
            trueSource = trueSource(:);
        end
        if size(trueSource, 1) ~= numSources
            error('seal_prepare_spatiotemporal_evaluation:SourceCountMismatch', ...
                ['s_real has %d rows while the estimate has %d source ' ...
                 'rows.'], size(trueSource, 1), numSources);
        end
        if size(trueSource, 2) ~= numTime
            if numTime == 1
                % A static estimate is evaluated against the full true map.
                timeVector = 0;
            else
                error('seal_prepare_spatiotemporal_evaluation:TimeCountMismatch', ...
                    ['s_real has %d samples while the estimate has %d ' ...
                     'samples.'], size(trueSource, 2), numTime);
            end
        end
    end

    sourcePowerByTime = zeros(numTruthSources, ...
        max(numTime, size_or_zero(trueSource, 2)));
    if hasTrueTimeSeries
        for sourceIndex = 1:numTruthSources
            region = sourceRegions{sourceIndex};
            sourcePowerByTime(sourceIndex, 1:size(trueSource, 2)) = ...
                sum(abs(trueSource(region, :)).^2, 1);
        end
    end

    if hasTrueTimeSeries && size(trueSource, 2) == numTime
        totalTruthPower = sum(abs(trueSource).^2, 1);
        truthActiveTimeMask = false(1, numTime);
        for sourceIndex = 1:numTruthSources
            truthActiveTimeMask = truthActiveTimeMask | ...
                relative_support_mask( ...
                    sourcePowerByTime(sourceIndex, :), ...
                    parser.Results.TruthTimeRelativeThreshold);
        end
        if numTruthSources == 0
            truthActiveTimeMask = relative_support_mask( ...
                totalTruthPower, ...
                parser.Results.TruthTimeRelativeThreshold);
        end
    else
        totalTruthPower = [];
        truthActiveTimeMask = true(1, numTime);
    end

    timeMask = resolve_requested_mask(parser.Results.TimeMask, ...
        parser.Results.TimeWindow, timeVector, numTime);
    if ~any(timeMask)
        error('seal_prepare_spatiotemporal_evaluation:EmptyTimeSelection', ...
            'The selected evaluation window contains no samples.');
    end

    estimatedTimeSeries = estimatedSource(:, timeMask);
    estimatedMap = sqrt(sum(abs(estimatedTimeSeries).^2, 2));

    if hasTrueTimeSeries
        trueMask = timeMask;
        if size(trueSource, 2) ~= numTime
            trueMask = true(1, size(trueSource, 2));
        end
        trueTimeSeries = trueSource(:, trueMask);
        trueDistribution = sqrt(sum(abs(trueTimeSeries).^2, 2));
    else
        trueTimeSeries = [];
        trueDistribution = zeros(numSources, 1);
        allTruthIndices = concatenate_regions(sourceRegions);
        trueDistribution(allTruthIndices) = 1;
    end

    if isempty(sourceRegions)
        activeSourceMask = false(0, 1);
        sourceContributions = zeros(0, 1);
    elseif hasTrueTimeSeries
        contributionMask = timeMask;
        if size(trueSource, 2) ~= numTime
            contributionMask = true(1, size(trueSource, 2));
        end
        sourceWindowPower = sum(sourcePowerByTime(:, contributionMask), 2);
        totalWindowPower = sum(sourceWindowPower);
        if totalWindowPower > eps
            sourceContributions = sourceWindowPower / totalWindowPower;
            activeSourceMask = sourceContributions >= ...
                parser.Results.SourceContributionThreshold;
            [~, strongestSource] = max(sourceWindowPower);
            activeSourceMask(strongestSource) = true;
        else
            sourceContributions = zeros(numTruthSources, 1);
            activeSourceMask = true(numTruthSources, 1);
        end
    else
        sourceContributions = ones(numTruthSources, 1) / ...
            max(numTruthSources, 1);
        activeSourceMask = true(numTruthSources, 1);
    end

    activeSourceRegions = sourceRegions(activeSourceMask);
    trueIndices = concatenate_regions(activeSourceRegions);
    if isempty(trueIndices)
        trueIndices = concatenate_regions(sourceRegions);
    end

    if numel(seedRegions) == numTruthSources
        activeSeedRegions = seedRegions(activeSourceMask);
    else
        activeSeedRegions = seedRegions;
    end
    activeSeedVertices = concatenate_regions(activeSeedRegions);
    if isempty(activeSeedVertices)
        activeSeedVertices = trueIndices(1);
    end

    dominantSourceTimeMasks = false(numTruthSources, numTime);
    if hasTrueTimeSeries && size(trueSource, 2) == numTime && ...
            numTruthSources > 0
        [~, dominantSource] = max(sourcePowerByTime, [], 1);
        for sourceIndex = 1:numTruthSources
            dominantSourceTimeMasks(sourceIndex, :) = ...
                truthActiveTimeMask & dominantSource == sourceIndex;
        end
    end

    suggestedTimeWindow = [timeVector(1), timeVector(end)];
    if any(truthActiveTimeMask)
        firstActive = find(truthActiveTimeMask, 1, 'first');
        lastActive = find(truthActiveTimeMask, 1, 'last');
        suggestedTimeWindow = [timeVector(firstActive), timeVector(lastActive)];
    end

    Evaluation = struct();
    Evaluation.SchemaVersion = 'seal-spatiotemporal-evaluation-v1';
    Evaluation.SpatialAggregation = 'l2_magnitude_over_selected_time';
    Evaluation.TruthLabelMethod = ...
        'active_indices_of_sources_meeting_window_energy_share';
    Evaluation.EstimatedMap = estimatedMap;
    Evaluation.EstimatedTimeSeries = estimatedTimeSeries;
    Evaluation.TrueDistribution = trueDistribution;
    Evaluation.TrueTimeSeries = trueTimeSeries;
    Evaluation.TrueIndices = trueIndices;
    Evaluation.SourceRegions = sourceRegions;
    Evaluation.ActiveSourceRegions = activeSourceRegions;
    Evaluation.SeedRegions = seedRegions;
    Evaluation.ActiveSeedVertices = activeSeedVertices;
    Evaluation.ActiveSourceMask = activeSourceMask;
    Evaluation.SourceContributions = sourceContributions;
    Evaluation.SourcePowerByTime = sourcePowerByTime;
    Evaluation.DominantSourceTimeMasks = dominantSourceTimeMasks;
    Evaluation.TimeVector = timeVector;
    Evaluation.TimeMask = timeMask;
    Evaluation.TruthActiveTimeMask = truthActiveTimeMask;
    Evaluation.TotalTruthPowerByTime = totalTruthPower;
    Evaluation.SuggestedTimeWindow = suggestedTimeWindow;
    Evaluation.SelectedTimeWindow = [timeVector(find(timeMask, 1, 'first')), ...
        timeVector(find(timeMask, 1, 'last'))];
    Evaluation.NumSelectedSamples = sum(timeMask);
    Evaluation.NumSources = numSources;
    Evaluation.NumTruthSources = numTruthSources;
    Evaluation.APRandomBaseline = numel(trueIndices) / numSources;
    Evaluation.TruthTimeRelativeThreshold = ...
        parser.Results.TruthTimeRelativeThreshold;
    Evaluation.SourceContributionThreshold = ...
        parser.Results.SourceContributionThreshold;
    Evaluation.HasTrueTimeSeries = hasTrueTimeSeries;
end

function timeVector = resolve_time_vector(simulationInfo, numTime)
    if isfield(simulationInfo, 'time_vector') && ...
            numel(simulationInfo.time_vector) == numTime
        timeVector = double(simulationInfo.time_vector(:))';
    elseif isfield(simulationInfo, 'time_range') && ...
            isfield(simulationInfo, 'srate') && ...
            ~isempty(simulationInfo.time_range) && ...
            ~isempty(simulationInfo.srate)
        timeVector = double(simulationInfo.time_range(1)) + ...
            (0:numTime-1) ./ double(simulationInfo.srate);
    else
        timeVector = 0:numTime-1;
    end
end

function timeMask = resolve_requested_mask(maskInput, windowInput, timeVector, numTime)
    if ~isempty(maskInput)
        timeMask = logical(maskInput(:))';
        if numel(timeMask) ~= numTime
            error('seal_prepare_spatiotemporal_evaluation:InvalidTimeMask', ...
                'TimeMask must contain exactly %d elements.', numTime);
        end
    elseif ~isempty(windowInput)
        windowInput = double(windowInput(:));
        timeMask = timeVector >= windowInput(1) & ...
            timeVector <= windowInput(2);
    else
        timeMask = true(1, numTime);
    end
end

function supportMask = relative_support_mask(powerValues, relativeThreshold)
    maximumPower = max(powerValues);
    if isempty(maximumPower) || maximumPower <= eps
        supportMask = false(size(powerValues));
    else
        supportMask = powerValues > relativeThreshold * maximumPower;
    end
end

function regions = normalize_source_regions(simulationInfo, numSources)
    if ~isfield(simulationInfo, 'activeIndices') || ...
            isempty(simulationInfo.activeIndices)
        error('seal_prepare_spatiotemporal_evaluation:MissingActiveIndices', ...
            'simulationInfo.activeIndices is required.');
    end
    rawRegions = simulationInfo.activeIndices;
    if iscell(rawRegions)
        regions = cellfun(@(x) normalize_indices(x, numSources), ...
            rawRegions(:), 'UniformOutput', false);
    else
        regions = {normalize_indices(rawRegions, numSources)};
    end
end

function regions = normalize_seed_regions(simulationInfo, numSources)
    regions = {};
    if ~isfield(simulationInfo, 'SourceData') || ...
            isempty(simulationInfo.SourceData)
        return;
    end
    sourceData = simulationInfo.SourceData;
    for sourceIndex = 1:numel(sourceData)
        if isfield(sourceData(sourceIndex), 'SeedVertices') && ...
                ~isempty(sourceData(sourceIndex).SeedVertices)
            regions{end + 1, 1} = normalize_indices( ...
                sourceData(sourceIndex).SeedVertices, numSources); %#ok<AGROW>
        else
            regions{end + 1, 1} = zeros(0, 1); %#ok<AGROW>
        end
    end
end

function indices = normalize_indices(indices, numSources)
    indices = unique(double(indices(:)), 'stable');
    if any(~isfinite(indices)) || any(indices < 1) || ...
            any(indices > numSources) || any(indices ~= fix(indices))
        error('seal_prepare_spatiotemporal_evaluation:InvalidSourceIndex', ...
            'Ground-truth source indices must be valid integer row indices.');
    end
end

function indices = concatenate_regions(regions)
    if isempty(regions)
        indices = zeros(0, 1);
        return;
    end
    nonempty = regions(~cellfun(@isempty, regions));
    if isempty(nonempty)
        indices = zeros(0, 1);
    else
        indices = unique(vertcat(nonempty{:}), 'stable');
    end
end

function result = size_or_zero(value, dimension)
    if isempty(value)
        result = 0;
    else
        result = size(value, dimension);
    end
end
