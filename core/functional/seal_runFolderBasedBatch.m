function report = seal_runFolderBasedBatch( ...
        app, parentFolder, taskRecipe, varargin)
%SEAL_RUNFOLDERBASEDBATCH Apply registered source-imaging tasks to folders.
%   REPORT = SEAL_RUNFOLDERBASEDBATCH(APP, PARENTFOLDER, TASKRECIPE) treats
%   each non-hidden subfolder as one experimental unit. Data, cortex,
%   leadfield, and optional noise-covariance files are imported into the
%   project, and every recipe step is executed through
%   seal_executeBatchTask.
%
%   The folder entry point uses the canonical execution policy by default:
%   trials are processed independently and sensor data and leadfields are
%   prepared in a common noise-whitened coordinate system. Supply
%   ExecutionPolicy='legacy_batch' to restore the historical unwhitened,
%   concatenate behavior. An explicitly supplied folder-level policy takes
%   precedence over recipe-level policies; otherwise, a policy stored in an
%   individual recipe task takes precedence over the canonical default.
%
%   Name-value options:
%       ShowUI - show waitbar and completion alerts (default true). Set
%                false for unattended or automated execution.
%       ExecutionPolicy - profile name or policy struct (default
%                         'canonical').

    parser = inputParser;
    parser.FunctionName = mfilename;
    parser.CaseSensitive = false;
    parser.PartialMatching = false;
    addParameter(parser, 'ShowUI', true, @localIsLogicalScalar);
    addParameter(parser, 'ExecutionPolicy', 'canonical');
    parse(parser, varargin{:});
    showUI = logical(parser.Results.ShowUI);
    executionPolicy = parser.Results.ExecutionPolicy;
    executionPolicyExplicit = ~any(strcmpi( ...
        parser.UsingDefaults, 'ExecutionPolicy'));
    report = localEmptyReport(parentFolder, taskRecipe);
    allItems = dir(parentFolder);
    subDirectories = allItems( ...
        [allItems.isdir] & ~startsWith({allItems.name}, '.'));
    report.FolderCount = numel(subDirectories);

    if isempty(subDirectories)
        report.Status = 'failed';
        report.FinishedDate = datetime('now');
        if showUI
            uialert(app.UIFigure, ...
                'No valid experiment subfolders were found.', ...
                'Batch Processing', 'Icon', 'error');
        end
        return;
    end
    if ~(isstruct(taskRecipe) && ~isempty(taskRecipe))
        report.Status = 'failed';
        report.FinishedDate = datetime('now');
        if showUI
            uialert(app.UIFigure, ...
                'The batch recipe is empty or invalid.', ...
                'Batch Processing', 'Icon', 'error');
        end
        return;
    end

    projectNode = app.projectNode;
    progress = [];
    if showUI
        progress = waitbar( ...
            0, 'Initializing folder-based batch processing...');
    end
    progressCleanup = onCleanup(@() localCloseProgress(progress));

    for folderIndex = 1:numel(subDirectories)
        folderName = subDirectories(folderIndex).name;
        folderPath = fullfile( ...
            subDirectories(folderIndex).folder, folderName);
        if isgraphics(progress)
            waitbar(folderIndex / numel(subDirectories), progress, ...
                sprintf('Processing (%d/%d): %s', ...
                folderIndex, numel(subDirectories), folderName));
        end

        dataFiles = dir(fullfile(folderPath, '*data*.mat'));
        cortexFiles = dir(fullfile(folderPath, '*cortex*.mat'));
        leadfieldFiles = dir(fullfile(folderPath, '*leadfield*.mat'));
        noiseFiles = dir(fullfile(folderPath, '*noise_cov*.mat'));

        if isempty(dataFiles) || isempty(cortexFiles) || ...
                isempty(leadfieldFiles)
            report.FoldersSkipped = report.FoldersSkipped + 1;
            report.Records(end + 1) = localRecord( ...
                folderName, '', 0, '', 'skipped', '', ...
                'SEAL:Batch:MissingInputFiles', ...
                ['Data, cortex, and leadfield files are all ' ...
                 'required.']);
            warning('SEAL:Batch:MissingInputFiles', ...
                ['Skipping folder "%s": data, cortex, and ' ...
                 'leadfield files are required.'], folderName);
            continue;
        end

        cortexPath = fullfile( ...
            cortexFiles(1).folder, cortexFiles(1).name);
        leadfieldPath = fullfile( ...
            leadfieldFiles(1).folder, leadfieldFiles(1).name);
        try
            protocol = projectNode.createNewProtocol(folderName);
        catch exception
            report.SetupFailed = report.SetupFailed + 1;
            report.Records(end + 1) = localExceptionRecord( ...
                folderName, '', 0, '', 'setup_failed', ...
                '', exception);
            warning('SEAL:Batch:ProtocolFailed', ...
                'Could not create the protocol for folder "%s": %s', ...
                folderName, exception.message);
            continue;
        end

        for dataIndex = 1:numel(dataFiles)
            dataPath = fullfile( ...
                dataFiles(dataIndex).folder, dataFiles(dataIndex).name);
            try
                report = localProcessData( ...
                    app, protocol, folderName, dataPath, ...
                    cortexPath, leadfieldPath, noiseFiles, ...
                    taskRecipe, executionPolicy, ...
                    executionPolicyExplicit, report);
            catch exception
                report.SetupFailed = report.SetupFailed + 1;
                report.Records(end + 1) = localExceptionRecord( ...
                    folderName, dataFiles(dataIndex).name, ...
                    0, '', 'setup_failed', '', exception);
                warning('SEAL:Batch:DataSetupFailed', ...
                    ['Data "%s" in folder "%s" could not be ' ...
                     'prepared and was skipped: %s'], ...
                    dataFiles(dataIndex).name, folderName, ...
                    exception.message);
            end
        end
    end

    clear progressCleanup;
    report.FinishedDate = datetime('now');
    report = localFinalizeStatus(report);
    if showUI
        localShowCompletion(app, report);
    end
end


function report = localProcessData( ...
        app, protocol, folderName, dataPath, cortexPath, ...
        leadfieldPath, noiseFiles, taskRecipe, ...
        executionPolicy, executionPolicyExplicit, report)
    dataNode = [];
    cortexNode = [];
    leadfieldNode = [];
    try
        dataNode = protocol.openDataFromData(dataPath);
        cortexNode = protocol.openCortexFromData(cortexPath);
        leadfieldNode = protocol.openLeadfieldFromData(leadfieldPath);
        localFlushFileTree(app);
    catch exception
        localUnloadNodes({dataNode, cortexNode, leadfieldNode});
        rethrow(exception);
    end
    nodeCleanup = onCleanup(@() localUnloadNodes( ...
        {dataNode, cortexNode, leadfieldNode}));

    sensorData = dataNode.data;
    leadfield = leadfieldNode.data;
    sourceSpaceInfo = cortexNode.data;
    session = dataNode.parent;
    samplingRate = localSamplingRate(dataNode);
    noiseCovariance = localLoadNoiseCovariance( ...
        noiseFiles, size(sensorData, 1));

    context = struct();
    context.Data = sensorData;
    context.Leadfield = leadfield;
    context.SourceSpaceInfo = sourceSpaceInfo;
    context.NoiseCovariance = noiseCovariance;
    context.NoiseObservationMatrix = eye(size(sensorData, 1));
    context.SamplingRate = samplingRate;
    context.CancelCheck = @() false;

    [~, dataFileName, dataExtension] = fileparts(dataPath);
    dataLabel = [dataFileName dataExtension];
    for recipeIndex = 1:numel(taskRecipe)
        report.TaskAttempts = report.TaskAttempts + 1;
        requestedAlgorithm = localTaskLabel(taskRecipe(recipeIndex));
        resultPath = '';
        try
            currentTask = taskRecipe(recipeIndex);
            if executionPolicyExplicit
                resolvedFolderPolicy = ...
                    seal_resolveExecutionPolicy(executionPolicy);
                batch = seal_executeBatchTask( ...
                    currentTask, context, ...
                    'ExecutionPolicy', resolvedFolderPolicy, ...
                    'TrialMode', resolvedFolderPolicy.TrialMode);
            elseif ~localTaskHasExecutionPolicy(currentTask)
                batch = seal_executeBatchTask( ...
                    currentTask, context, ...
                    'ExecutionPolicy', executionPolicy);
            else
                batch = seal_executeBatchTask(currentTask, context);
            end
            saveDirectory = fullfile(session.path, 'Results');
            if ~isfolder(saveDirectory)
                mkdir(saveDirectory);
            end
            resultPath = localUniqueResultPath( ...
                saveDirectory, batch.AlgorithmID, recipeIndex);
            localAtomicSaveSource(resultPath, batch.SourceEstimate);

            try
                resultInfo = localResultInfo( ...
                    batch, resultPath, ...
                    dataNode, samplingRate, size(sensorData));
                session.openResultFromData(resultPath, resultInfo);
            catch exception
                localDeleteIfFile(resultPath);
                rethrow(exception);
            end

            localFlushFileTree(app);
            report.TaskSucceeded = report.TaskSucceeded + 1;
            report.Records(end + 1) = localRecord( ...
                folderName, dataLabel, recipeIndex, ...
                batch.AlgorithmID, 'completed', resultPath, ...
                '', '');
        catch exception
            report.TaskFailed = report.TaskFailed + 1;
            report.Records(end + 1) = localExceptionRecord( ...
                folderName, dataLabel, recipeIndex, ...
                requestedAlgorithm, 'failed', resultPath, ...
                exception);
            warning('SEAL:Batch:TaskFailed', ...
                ['Task %d (%s) failed in folder "%s" for ' ...
                 'data "%s": %s'], ...
                recipeIndex, requestedAlgorithm, folderName, ...
                dataLabel, exception.message);
        end
    end

    clear nodeCleanup;
end


function covariance = localLoadNoiseCovariance(noiseFiles, nChannels)
    covariance = [];
    if isempty(noiseFiles)
        return;
    end

    noisePath = fullfile(noiseFiles(1).folder, noiseFiles(1).name);
    try
        loaded = load(noisePath, '-mat');
    catch exception
        warning('SEAL:Batch:NoiseFileReadFailed', ...
            ['Noise covariance file "%s" could not be read (%s); ' ...
             'the execution policy will apply its configured ' ...
             'missing-noise fallback.'], ...
            noisePath, exception.message);
        return;
    end
    names = fieldnames(loaded);
    if isempty(names)
        warning('SEAL:Batch:EmptyNoiseFile', ...
            ['Noise covariance file "%s" is empty; the execution ' ...
             'policy will apply its configured missing-noise ' ...
             'fallback.'], noisePath);
        return;
    end

    candidate = loaded.(names{1});
    covariance = candidate;
    if ~(isnumeric(candidate) && ismatrix(candidate) && ...
            isequal(size(candidate), [nChannels, nChannels]) && ...
            all(isfinite(candidate(:))))
        warning('SEAL:Batch:InvalidNoiseCovariance', ...
            ['Noise covariance in "%s" is incompatible with %d ' ...
             'channels; the execution policy will apply its ' ...
             'configured invalid-noise rule.'], ...
            noisePath, nChannels);
        return;
    end
end


function samplingRate = localSamplingRate(dataNode)
    samplingRate = [];
    try
        samplingRate = dataNode.srate;
    catch
    end
end


function info = localResultInfo( ...
        batch, resultPath, dataNode, samplingRate, inputDataSize)
    info = batch.ResolvedParameters;
    [~, resultName] = fileparts(resultPath);
    info.name = resultName;
    info.Algorithm = ['seal_' batch.AlgorithmID];
    info.AlgorithmKey = batch.AlgorithmID;
    info.parentDataName = dataNode.name;
    info.ResultFolderPath = fileparts(resultPath);
    info.NumOrientations = batch.OutputMetadata.NumOrientations;
    info.srate = samplingRate;
    info.TrialMode = batch.TrialMode;
    info.TrialCount = batch.TrialCount;
    info.OriginalDataSize = inputDataSize;
    info.ResultDataSize = size(batch.SourceEstimate);
    info.PersistenceShape = localPersistenceShape(batch);
    if numel(inputDataSize) >= 3
        info.TrialTimePoints = inputDataSize(2);
        trialStarts = (0:(inputDataSize(3) - 1))' * ...
            inputDataSize(2) + 1;
        info.TrialBoundaries = [ ...
            trialStarts, trialStarts + inputDataSize(2) - 1];
    end
    info.ResolvedParameters = batch.ResolvedParameters;
    info.OutputMetadata = batch.OutputMetadata;
    info.ExecutionPolicy = batch.ExecutionPolicy;
    info.ExecutionPolicyReport = batch.ExecutionPolicyReport;
    info.NoiseWhitening = batch.WhiteningInfo;
    info.RunnerInfo = batch.ExecutionSummary;
end


function persistenceShape = localPersistenceShape(batch)
    persistenceShape = 'runner_trial_shape';
    if isfield(batch.ProjectionInfo, 'PersistenceShape') && ...
            ~isempty(batch.ProjectionInfo.PersistenceShape)
        persistenceShape = batch.ProjectionInfo.PersistenceShape;
    end
end


function resultPath = localUniqueResultPath( ...
        saveDirectory, algorithmID, recipeIndex)
    [~, uniqueToken] = fileparts(tempname(saveDirectory));
    fileName = sprintf('%03d_%s_%s.mat', ...
        recipeIndex, localSafeName(algorithmID), uniqueToken);
    resultPath = fullfile(saveDirectory, fileName);
end


function localAtomicSaveSource(resultPath, sourceEstimate)
    saveDirectory = fileparts(resultPath);
    temporaryPath = [tempname(saveDirectory) '.mat'];
    temporaryCleanup = onCleanup( ...
        @() localDeleteIfFile(temporaryPath));
    save(temporaryPath, 'sourceEstimate', '-mat');
    [moved, message] = movefile(temporaryPath, resultPath);
    if ~moved
        error('SEAL:Batch:ResultMoveFailed', ...
            'Could not finalize result file "%s": %s', ...
            resultPath, message);
    end
    clear temporaryCleanup;
end


function localUnloadNodes(nodes)
    for index = numel(nodes):-1:1
        node = nodes{index};
        if isempty(node)
            continue;
        end
        try
            if isvalid(node)
                node.unload();
            end
        catch exception
            warning('SEAL:Batch:NodeUnloadFailed', ...
                'A batch node could not be unloaded: %s', ...
                exception.message);
        end
    end
end


function localFlushFileTree(app)
    try
        app.flushFileTree();
    catch exception
        warning('SEAL:Batch:FileTreeRefreshFailed', ...
            'The project tree could not be refreshed: %s', ...
            exception.message);
    end
end


function label = localTaskLabel(task)
    label = 'unknown';
    candidates = {'AlgorithmName', 'Algorithm', 'Algrithm'};
    for index = 1:numel(candidates)
        if isfield(task, candidates{index}) && ...
                ~isempty(task.(candidates{index}))
            label = char(string(task.(candidates{index})));
            return;
        end
    end
end


function result = localTaskHasExecutionPolicy(task)
    result = false;
    [value, found] = localCaseInsensitiveField( ...
        task, 'ExecutionPolicy');
    if found && ~isempty(value)
        result = true;
        return;
    end

    [parameters, found] = localCaseInsensitiveField( ...
        task, 'Parameters');
    if ~(found && isstruct(parameters) && isscalar(parameters))
        return;
    end
    [value, found] = localCaseInsensitiveField( ...
        parameters, 'ExecutionPolicy');
    result = found && ~isempty(value);
end


function [value, found] = ...
        localCaseInsensitiveField(structure, requestedName)
    value = [];
    found = false;
    names = fieldnames(structure);
    match = find(strcmpi(names, requestedName), 1, 'first');
    if ~isempty(match)
        value = structure.(names{match});
        found = true;
    end
end


function name = localSafeName(value)
    name = regexprep(char(value), '[^\w\-]', '_');
    if isempty(name)
        name = 'algorithm';
    end
end


function report = localEmptyReport(parentFolder, taskRecipe)
    report = struct();
    report.SchemaVersion = 'phase3-folder-batch-report-v1';
    report.ParentFolder = char(string(parentFolder));
    report.RecipeTaskCount = numel(taskRecipe);
    report.StartedDate = datetime('now');
    report.FinishedDate = NaT;
    report.Status = 'running';
    report.FolderCount = 0;
    report.FoldersSkipped = 0;
    report.SetupFailed = 0;
    report.TaskAttempts = 0;
    report.TaskSucceeded = 0;
    report.TaskFailed = 0;
    report.Records = struct( ...
        'Folder', {}, 'DataFile', {}, 'RecipeIndex', {}, ...
        'AlgorithmID', {}, 'Status', {}, 'ResultPath', {}, ...
        'ErrorIdentifier', {}, 'Message', {});
end


function report = localFinalizeStatus(report)
    totalFailures = report.TaskFailed + report.SetupFailed;
    if report.TaskSucceeded == 0
        report.Status = 'failed';
    elseif totalFailures > 0 || report.FoldersSkipped > 0
        report.Status = 'completed_with_warnings';
    else
        report.Status = 'completed';
    end
end


function record = localExceptionRecord( ...
        folder, dataFile, recipeIndex, algorithmID, status, ...
        resultPath, exception)
    record = localRecord( ...
        folder, dataFile, recipeIndex, algorithmID, status, ...
        resultPath, exception.identifier, exception.message);
end


function record = localRecord( ...
        folder, dataFile, recipeIndex, algorithmID, status, ...
        resultPath, errorIdentifier, message)
    record = struct( ...
        'Folder', folder, ...
        'DataFile', dataFile, ...
        'RecipeIndex', recipeIndex, ...
        'AlgorithmID', algorithmID, ...
        'Status', status, ...
        'ResultPath', resultPath, ...
        'ErrorIdentifier', errorIdentifier, ...
        'Message', message);
end


function localShowCompletion(app, report)
    totalFailures = report.TaskFailed + report.SetupFailed;
    message = sprintf( ...
        ['Batch processing finished.\nSucceeded tasks: %d\n' ...
         'Failed tasks/setup operations: %d\nSkipped folders: %d'], ...
        report.TaskSucceeded, totalFailures, report.FoldersSkipped);
    switch report.Status
        case 'completed'
            titleText = 'Batch Processing Complete';
            iconType = 'success';
        case 'completed_with_warnings'
            titleText = 'Batch Processing Completed with Warnings';
            iconType = 'warning';
        otherwise
            titleText = 'Batch Processing Failed';
            iconType = 'error';
    end
    uialert(app.UIFigure, message, titleText, 'Icon', iconType);
end


function localDeleteIfFile(path)
    if ~isempty(path) && isfile(path)
        delete(path);
    end
end


function localCloseProgress(progress)
    if ~isempty(progress) && isgraphics(progress)
        close(progress);
    end
end


function result = localIsLogicalScalar(value)
    result = (islogical(value) && isscalar(value)) || ...
        (isnumeric(value) && isreal(value) && isscalar(value) && ...
         isfinite(value) && any(value == [0, 1]));
end
