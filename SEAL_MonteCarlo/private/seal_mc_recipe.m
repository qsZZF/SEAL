function recipe = seal_mc_recipe(cfg,portable)
% Only the generation protocol, references and checksums belong in a recipe.
if nargin<2, portable=true; end
root = fileparts(fileparts(mfilename('fullpath')));
validateattributes(cfg.numIterations,{'numeric'},{'positive','scalar','finite','integer'});
validateattributes(cfg.numThreads,{'numeric'},{'positive','scalar','finite','integer'});
validateattributes(cfg.randomSeed,{'numeric'},{'nonnegative','scalar','integer','<',2^32});
seal_mc_scenarios(cfg);
recipe = struct('format','seal-mc-2','profile',cfg.profile,'randomSeed',cfg.randomSeed, ...
    'numIterations',cfg.numIterations,'numThreads',cfg.numThreads,'rng','twister', ...
    'simulation',cfg.simulation,'scenarios',cfg.scenarios,'matlabVersion',version);
for field = {'sealRoot','referenceDataDir','gainFile','cortexFile'}
    recipe.paths.(field{1}) = char(cfg.paths.(field{1}));
end
models = unique({recipe.paths.gainFile,recipe.paths.cortexFile},'stable');
recipe.modelHash = seal_mc_file_digest(models);
files = {fullfile(root,'seal_mc_load_forward_model.m'),fullfile(root,'seal_mc_run_trial.m'), ...
    fullfile(root,'private','seal_mc_trial_digest.m'), ...
    fullfile(root,'seal_mc_scenarios.m'),fullfile(root,'private','seal_mc_seed.m')};
if ismember(cfg.profile,{'bem8','sphere16'})
    assert(numel(models)==1,'Fixed cases use one combined model file.');
    name = 'generate_reference_cases.m';
    if strcmp(cfg.profile,'bem8'), name = 'generate_bem_cases.m'; end
    files = [files {fullfile(root,'private','seal_mc_reference_trial.m'), ...
        fullfile(recipe.paths.referenceDataDir,name)}];
end
for f = {'source_activity','sensor_activity','sensor_noise','waveform'}
    files{end+1} = fullfile(recipe.paths.sealRoot,'DataGeneration',['seal_generate_' f{1} '.m']); %#ok<AGROW>
end
% Bundled templates move with the checkout. Non-bundled models keep
% their explicit paths and the original file digest convention.
defaults = seal_mc_default_config(cfg.profile);
portable = portable && ~strcmp(cfg.profile,'full') && ...
    isequal(recipe.paths,rmfield(defaults.paths,'algorithmRoot'));
recipe.generatorHash = seal_mc_file_digest(files,portable);
if portable
    recipe.pathBase = 'SEAL';
    recipe.paths.sealRoot = '.';
    for field = {'referenceDataDir','gainFile','cortexFile'}
        relative = recipe.paths.(field{1})(numel(cfg.paths.sealRoot)+2:end);
        recipe.paths.(field{1}) = strrep(relative,filesep,'/');
    end
end
recipe.checksum = seal_mc_digest(jsonencode(recipe,'ConvertInfAndNaN',false));
end
