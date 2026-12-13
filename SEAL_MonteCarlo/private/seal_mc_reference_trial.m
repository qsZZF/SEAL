function t = seal_mc_reference_trial(cfg,s,seed)
% Adapt one original benchmark case, generated in memory, to the MC interface.
folder = cfg.paths.referenceDataDir;
% Original model projection and NN'/T used eight threads. Solvers keep
% their own replay budget after this function returns.
previous = maxNumCompThreads(cfg.simulation.generationThreads);
restoreThreads = onCleanup(@() maxNumCompThreads(previous));
name = 'generate_reference_cases';
if strcmp(cfg.profile,'bem8'), name = 'generate_bem_cases'; end
old = path;
cleanup = onCleanup(@() path(old));
addpath(folder,'-begin');
assert(strcmpi(which(name),fullfile(folder,[name '.m'])),'Unexpected reference generator on path.');
if strcmp(cfg.profile,'bem8')
    [c,m] = generate_bem_cases(cfg.paths.gainFile,[],s.referenceId);
else
    [c,m] = generate_reference_cases(cfg.paths.gainFile,[],s.referenceId);
end
assert(c.noise_seed==seed,'Reference noise seed has changed.');
info = struct('Vertices',m.vertices_m,'Faces',m.faces,'VertConn',m.VertConn, ...
    'VertexArea',m.VertexArea_mm2,'CoordinateScaleToMm',1000);
s.nPatch = c.n_sources;
s.snrDb = c.target_snr_db;
s.patchAreaMm2 = mean(c.actual_area_mm2);
s.waveformType = 'custom';
s.noiseType = 'white';
meta = c.sensor_metadata;
meta.actual_area_mm2 = c.actual_area_mm2;
meta.realized_sensor_snr_db = c.achieved_snr_db;
meta.realized_sensor_snr_reference_db = c.achieved_snr_db;
meta.case_id = c.id;
rois = struct('seedvox',num2cell(c.seed_vertices),'patch_indices',c.active_indices, ...
    'spatial_weights',c.source_metadata.spatial_weights);
t = struct('scenario',s,'iteration',1,'seed',seed,'rois',rois, ...
    'seedVertices',c.seed_vertices,'activeIndices',{c.active_indices}, ...
    'source',c.S,'sensor',c.Y,'cleanSensor',c.Yclean,'sensorNoise',c.noise, ...
    'leadfield',m.Lavg,'cortex',info,'timeVector',m.time,'metadata',meta, ...
    'noiseCovariance',c.noiseCov,'cfg',cfg);
end
