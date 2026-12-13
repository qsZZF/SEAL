function cfg = seal_mc_default_config(profile)
%SEAL_MC_DEFAULT_CONFIG Small BEM benchmark, sphere, or the original full grid.
if nargin == 0, profile = 'quick'; end
profile = validatestring(profile,{'quick','bem','sphere','full','bem8','sphere16'});
root = fileparts(mfilename('fullpath'));
cfg.profile = profile;
cfg.storageMode = 'parameters'; % 'snapshot' retains the previous frozen-model layout
cfg.numThreads = 1;
cfg.randomSeed = 20260622;
cfg.numIterations = 2;
cfg.outputDir = fullfile(root,'results');
cfg.saveEveryScenario = false;

% Support the repository layout as well as the original sibling checkout.
seal = fileparts(root);
if ~isfolder(fullfile(seal,'DataGeneration')), seal=fullfile(seal,'SEAL'); end
cfg.paths.sealRoot = seal;
cfg.paths.algorithmRoot = fullfile(seal,'Algorithms','resources','SEAL_Validated_SourceImaging_20261211');
folder = 'bem_reference_20261207';
if startsWith(profile,'sphere'), folder = 'external_reference_20261205'; end
cfg.paths.referenceDataDir = fullfile(seal,'Algorithms','benchmarks',folder);
cfg.paths.gainFile = fullfile(cfg.paths.referenceDataDir,'model.mat');
cfg.paths.cortexFile = cfg.paths.gainFile;

cfg.simulation = struct('samplingRate',200,'timeWindow',[-.2 .8], ...
    'averageReference',true,'centerSensorTime',false,'sensorSnrMode','global_rms', ...
    'sensorSnrClipQuantile',.95,'minSeedDistanceMm',20,'decayMm',12);
cfg.simulation.waveformRandomization = struct('enabled',true,'amplitudeRange',[.8 1.2], ...
    'latencyJitterS',.02,'widthJitterFraction',.2,'durationJitterFraction',.2, ...
    'frequencyJitterHz',1,'restingFrequencyJitterHz',.8,'restingBandwidthJitterFraction',.15);
cfg.scenarios = struct('nPatch',[1 2],'snrDb',[0 10],'patchAreaMm2',[100 1200], ...
    'waveformType',{{'erp'}},'noiseType',{{'white'}});
cfg.algorithms = {'MNE','sLORETA','eLORETA','LCMV','Champagne'};
cfg.algorithmOptions = struct('RegularizationParameter',.1,'NumOrientations',1, ...
    'UseNoiseWhitening',false,'NoiseWhiteningReg',1e-6,'MaxIterations',100, ...
    'Tolerance',1e-4,'ByAlgorithm',struct());
cfg.metrics.distanceType = 'euclidean';
cfg.metrics.thresholdBinary = .1;
cfg.metrics.metricsToCompute = {'PR_AUC','ROC_AUC','DLE','SD','APrime','F1', ...
    'Precision','Recall','TopTrueAreaDice','AveragePrecision','MSE','CorrAll','CorrROI','CorrAvg','EMD'};
cfg.metrics.emd = struct('enabled',false,'maxSupportSize',512,'lambda',1, ...
    'maxIterations',500,'tolerance',1e-5,'costFunction','euclidean','distanceUnit','mm');

if ismember(profile,{'bem8','sphere16'})
    % These two protocols have fixed positions, custom waveforms and noise seeds.
    isBem = strcmp(profile,'bem8');
    cfg.randomSeed = 20261205+2*isBem;
    cfg.numIterations = 1;
    cfg.scenarios = struct('caseIndices',1:(16-8*isBem));
    cfg.simulation = struct('generationThreads',8,'samplingRate',256,'timeWindow',[0 (255-128*isBem)/256], ...
        'averageReference',true,'centerSensorTime',false,'sensorSnrMode','global_rms');
    cfg.algorithmOptions.ByAlgorithm.MNE.SourceCovariance = 'none';
    cfg.algorithmOptions.ByAlgorithm.eLORETA = struct('RegularizationParameter',.01, ...
        'MaxIterations',100,'Tolerance',1e-8);
    cfg.algorithmOptions.ByAlgorithm.LCMV = struct('Type','ug','RegularizationParameter',.05);
elseif strcmp(profile,'full')
    % The original 4747-vertex model is a sibling of ESI_toolbox.
    data = fullfile(fileparts(fileparts(seal)),'unified_framework_ESI');
    cfg.paths.referenceDataDir = data;
    cfg.paths.gainFile = fullfile(data,'Gain_4747_default.mat');
    cfg.paths.cortexFile = fullfile(data,'Cortex_4747_default.mat');
    cfg.numIterations = 20;
    cfg.saveEveryScenario = true;
    cfg.scenarios = struct('nPatch',1:3,'snrDb',-5:5:10,'patchAreaMm2',[100 300 600], ...
        'waveformType',{{'erp','ersp','spike'}},'noiseType',{{'white','pink','resting'}});
    cfg.simulation.sensorSnrMode = 'robust_global_rms';
    cfg.simulation.centerSensorTime = true;
    cfg.metrics.emd.enabled = true;
end
end
