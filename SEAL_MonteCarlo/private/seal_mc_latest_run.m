function folder = seal_mc_latest_run()
%SEAL_MC_LATEST_RUN Find the latest saved dataset in the default output folder.
cfg = seal_mc_default_config();
files = dir(fullfile(cfg.outputDir,'seal_mc_*','metadata.mat'));
if isempty(files), error('seal_mc:NoResults','Run run_seal_monte_carlo first.'); end
[~,latest] = max([files.datenum]);
folder = files(latest).folder;
end
