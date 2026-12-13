function [cfg, recipe] = seal_mc_open_plan(file, cfg)
% Check the saved recipe before generating any observations.
data = load(file,'recipe');
if ~isfield(data,'recipe') || ~isfield(data.recipe,'checksum') || ~isfield(data.recipe,'format') || ...
        ~strcmp(data.recipe.format,'seal-mc-2') || ...
        ~strcmp(seal_mc_digest(jsonencode(rmfield(data.recipe,'checksum'),'ConvertInfAndNaN',false)),data.recipe.checksum)
    error('seal_mc:InvalidPlan','Invalid or edited recipe. Create a new plan for changed inputs.');
end
recipe = data.recipe;
local = seal_mc_default_config(recipe.profile);
if nargin<2 || isempty(cfg), cfg=local; end
if ~isfolder(cfg.paths.algorithmRoot), cfg.paths.algorithmRoot=local.paths.algorithmRoot; end
for field={'profile','randomSeed','numIterations','numThreads','simulation','scenarios'}
    cfg.(field{1}) = recipe.(field{1});
end
portable = isfield(recipe,'pathBase') && strcmp(recipe.pathBase,'SEAL');
for field={'sealRoot','referenceDataDir','gainFile','cortexFile'}
    key = field{1};
    p = recipe.paths.(key);
    if portable
        p = local.paths.(key);
    elseif ~isfile(p) && ~isfolder(p)
        p = cfg.paths.(key);
        if ~isfile(p) && ~isfolder(p), p = local.paths.(key); end
    end
    cfg.paths.(key) = p;
end
actual = seal_mc_recipe(cfg,portable);
if portable && ~isequal(recipe.paths,actual.paths)
    error('seal_mc:InvalidPlan','Unexpected template path in the recipe.');
end
if ~strcmp(recipe.modelHash,actual.modelHash)
    error('seal_mc:ModelChanged','The head model does not match this recipe.');
end
if ~strcmp(recipe.generatorHash,actual.generatorHash)
    error('seal_mc:GeneratorChanged','The data generation code has changed. Restore it or create a new plan.');
end
if ~strcmp(recipe.matlabVersion,version)
    warning('seal_mc:Version','This plan was created using MATLAB %s.',recipe.matlabVersion);
end
end
