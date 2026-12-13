function cases = seal_mc_scenarios(cfg)
%SEAL_MC_SCENARIOS Cartesian product in the original scenario order.
s = cfg.scenarios;
if isfield(cfg,'profile') && ismember(cfg.profile,{'bem8','sphere16'})
    ref = seal_mc_default_config(cfg.profile);
    assert(cfg.numIterations==1 && cfg.randomSeed==ref.randomSeed && ...
        isequaln(cfg.simulation,ref.simulation) && isequal(fieldnames(s),{'caseIndices'}), ...
        'seal_mc:FixedProtocol','Only caseIndices can vary for a fixed benchmark.');
    ids = s.caseIndices(:);
    validateattributes(ids,{'numeric'},{'integer','positive','nonempty','<=',numel(ref.scenarios.caseIndices)});
    assert(numel(unique(ids))==numel(ids),'Duplicate benchmark cases.');
    cases = struct('referenceId',num2cell(ids));
    return
end
validateattributes(s.nPatch,{'numeric'},{'vector','integer','positive','nonempty'});
validateattributes(s.patchAreaMm2,{'numeric'},{'vector','positive','finite','nonempty'});
validateattributes(s.snrDb,{'numeric'},{'vector','real','nonnan','nonempty'});
assert(all(s.snrDb>-Inf),'SNR must be finite or +Inf for noiseless data.');
wave = cellstr(s.waveformType);
noise = cellstr(s.noiseType);
assert(~isempty(wave) && ~isempty(noise),'The waveform and noise sets must be nonempty.');
[i,j,a,b,c] = ndgrid(1:numel(noise),1:numel(wave),s.patchAreaMm2,s.snrDb,s.nPatch);
cases = struct('nPatch',num2cell(c(:)),'snrDb',num2cell(b(:)), ...
    'patchAreaMm2',num2cell(a(:)),'waveformType',reshape(wave(j),[],1), ...
    'noiseType',reshape(noise(i),[],1));
end
