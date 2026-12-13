function trial = seal_mc_run_trial(cfg, scenario, iteration, seed, cortex, L, time, rois)
%SEAL_MC_RUN_TRIAL Generate one trial or reproduce it using saved ROIs.
%   trial = seal_mc_run_trial(cfg, scenarioId, iteration)
%   Batch calls can pass a scenario struct and an already loaded model.
id = NaN;
if nargin<7 && isfield(cfg,'numThreads')
    previous = maxNumCompThreads(cfg.numThreads);
    restoreThreads = onCleanup(@() maxNumCompThreads(previous));
end
if isnumeric(scenario)
    id = scenario;
    grid = seal_mc_scenarios(cfg);
    scenario = grid(id);
end
if nargin < 4 || isempty(seed), seed = seal_mc_seed(cfg.randomSeed,scenario,iteration); end
if isfield(scenario,'referenceId')
    assert(iteration==1,'Fixed benchmarks have a single repetition per case.');
    trial = seal_mc_reference_trial(cfg,scenario,seed);
    trial.scenario_id = id;
    return
end
if nargin < 7 || isempty(which('seal_generate_sensor_activity'))
    paths = seal_mc_setup(cfg,'generation'); %#ok<NASGU>
end
if nargin < 7
    [L,cortex,time] = seal_mc_load_forward_model(cfg);
end
old = rng;
guard = onCleanup(@() rng(old));
rng(seed,'twister');
sim = cfg.simulation;
opts = struct('random_seed',seed,'sensor_noise_type',scenario.noiseType, ...
    'sensor_snr_db',scenario.snrDb,'sensor_snr_mode',sim.sensorSnrMode, ...
    'sensor_snr_clip_quantile',sim.sensorSnrClipQuantile,'average_reference',sim.averageReference);
% Earlier result folders used the generator's default of temporal centering.
if isfield(sim,'centerSensorTime'), opts.center_sensor_time = sim.centerSensorTime; end
replaying = nargin >= 8;
for attempt = 1:50
    if ~replaying
        rois = samplePatches(cortex,time,sim,scenario,seed);
        if isempty(rois), continue; end
    end
    [Y,clean,N,S,meta] = seal_generate_sensor_activity(cortex,rois,time,L,opts);
    if replaying, break; end
    active = cellfun(@(v) v(:),meta.active_indices,'UniformOutput',false);
    vertices = vertcat(active{:});
    if numel(unique(vertices)) == numel(vertices)
        for k = 1:numel(rois)
            [v,order] = sort(active{k});
            weights = meta.spatial_weights{k}(order);
            assert(weights(v==rois(k).seedvox)==max(weights),'Patch weights do not match the seed.');
            rois(k).patch_indices = v;
            rois(k).spatial_weights = weights;
            meta.active_indices{k} = v;
            meta.spatial_weights{k} = weights;
        end
        break
    end
    rois = [];
end
if isempty(rois), error('seal_mc:Placement','Cannot place %d disjoint patches.',scenario.nPatch); end
if ~all(isfinite(Y(:))) || ~all(isfinite(S(:))) || ~any(clean(:))
    error('seal_mc:InvalidSignal','The simulated signal is empty or nonfinite.');
end
if isfinite(scenario.snrDb) && ~ismember(lower(scenario.noiseType),{'none','off','zero','zeros'}) && ~any(N(:))
    error('seal_mc:InvalidNoise','Noise is zero for a finite target SNR.');
end
if ~any(N(:))
    meta.realized_sensor_snr_db = Inf;
    meta.realized_sensor_snr_reference_db = Inf;
else
    meta.realized_sensor_snr_db = 20*log10(norm(clean,'fro')/norm(N,'fro'));
    if strcmpi(sim.sensorSnrMode,'global_rms')
        meta.realized_sensor_snr_reference_db = meta.realized_sensor_snr_db;
    end
end
if isfield(cortex,'VertexArea')
    meta.actual_area_mm2 = cellfun(@(v) sum(cortex.VertexArea(v)),meta.active_indices);
end
noise = N-mean(N,2);
C = (noise*noise')/max(size(noise,2)-1,1);
C = (C+C')/2 + eye(size(C))*trace(C)/size(C,1)*1e-6;
trial = struct('scenario_id',id,'scenario',scenario,'iteration',iteration,'seed',seed, ...
    'rois',rois,'seedVertices',[rois.seedvox],'activeIndices',{meta.active_indices}, ...
    'source',S,'sensor',Y,'cleanSensor',clean,'sensorNoise',N,'leadfield',L, ...
    'cortex',cortex,'timeVector',time,'metadata',meta,'noiseCovariance',C,'cfg',cfg);
end

function rois = samplePatches(cortex,time,sim,s,seed)
validateattributes(sim.minSeedDistanceMm,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(sim.decayMm,{'numeric'},{'scalar','positive','finite'});
xyz = double(cortex.Vertices);
if max(abs(xyz(:))) < 10, xyz = xyz*1000; end
n = size(xyz,1);
if s.nPatch > n, error('seal_mc:Placement','More patches than vertices.'); end
allowed = true(n,1);
rois = repmat(struct('seedvox',0,'extent',s.patchAreaMm2,'extent_type','area_mm2'),1,s.nPatch);
for k = 1:s.nPatch
    idx = find(allowed);
    if isempty(idx), rois = []; return; end
    v = idx(randi(numel(idx)));
    rois(k).seedvox = v;
    rois(k).waveform_params = waveform(s.waveformType,sim,time,mod(seed+2+2*k,2^32));
    allowed(vecnorm(xyz-xyz(v,:),2,2)<sim.minSeedDistanceMm) = false;
    allowed(v) = false;
end
end

function p = waveform(type,sim,t,seed)
% Separate streams keep ROI jitter independent of placement and sensor noise.
r = RandStream('mt19937ar','Seed',seed);
j = sim.waveformRandomization;
offset = @(d) j.enabled*(2*rand(r)-1)*d;
vary = @(x,d) x*(1+offset(d));
middle = mean(t([1 end]));
latency = @(dt) middle+dt+offset(j.latencyJitterS);
width = @(dt) max(eps,vary(dt,j.widthJitterFraction));
duration = @(dt) max(eps,vary(dt,j.durationJitterFraction));
amplitude = mean(j.amplitudeRange)+offset(diff(j.amplitudeRange)/2);
p = struct('waveformtype',type,'samplingRate',sim.samplingRate,'amplitude',amplitude, ...
    'random_seed',mod(seed+1,2^32),'decay',sim.decayMm);
switch lower(type)
    case 'erp'
        p.components = struct('type','gaussian','latency_s',{latency(.08),latency(.18)}, ...
            'amplitude_rel',{vary(1,.15),vary(-.5,.20)},'width_s',{width(.035),width(.06)});
    case 'ersp'
        p.base_frequency_band_Hz = max(eps,10+offset(j.frequencyJitterHz));
        p.base_phase_rad = j.enabled*2*pi*rand(r);
        p.base_amplitude = vary(1,.15);
        p.modulation = struct('type','burst','latency_s',latency(.15),'width_s',duration(.3), ...
            'taper',vary(.25,.2),'min_rel_amplitude',vary(.1,.3));
    case 'gaussian_pulse'
        p.pulse_center_time_s = latency(.1);
        p.pulse_width_time_s = width(.05);
    case 'spike'
        p.latency_s = latency(.1);
        p.duration_s = duration(.07);
        p.decay_tau_s = p.duration_s/vary(4,.2);
        p.shape = 'exponential_decay';
        if j.enabled && rand(r) >= .75, p.shape = 'triangular'; end
    case {'resting_alpha','resting_beta','resting_theta','resting_delta','resting_gamma'}
        bands = struct('alpha',[10 4],'beta',[20 8],'theta',[6 3],'delta',[2 2],'gamma',[40 10]);
        band = bands.(lower(type(9:end)));
        p.center_frequency_Hz = max(eps,band(1)+offset(j.restingFrequencyJitterHz));
        p.bandwidth_Hz = max(eps,vary(band(2),j.restingBandwidthJitterFraction));
        p.envelope_properties = struct('min_gain',vary(.35,.25),'max_gain',vary(1.2,.2), ...
            'control_interval_s',duration(.35));
    case 'ar'
        p.ar_coeffs = [.75 -.25]+j.enabled*.05*randn(r,1,2);
        p.innovation_variance = vary(1,.25);
        p.burn_in_samples = max(200,round(5*sim.samplingRate));
    case 'resting_pinknoise'
        % SEAL supplies the waveform.
    otherwise
        error('seal_mc:Waveform','Unknown waveform: %s.',type);
end
end
