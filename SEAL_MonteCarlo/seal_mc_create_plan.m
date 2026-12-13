function file = seal_mc_create_plan(cfg)
%SEAL_MC_CREATE_PLAN Save a compact, solver-independent generation recipe.
%   file = seal_mc_create_plan(seal_mc_default_config('bem'));
%   result = seal_mc_validate(file,{'MNE','FOCUSS'});
if nargin==0, cfg=seal_mc_default_config(); end
recipe = seal_mc_recipe(cfg);
folder = fullfile(cfg.outputDir,['plan_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
[ok,msg] = mkdir(folder);
assert(ok && isempty(msg),'Cannot create a new plan folder %s. %s',folder,msg);
file = fullfile(folder,'recipe.mat');
save(file,'recipe','-v7');
end
