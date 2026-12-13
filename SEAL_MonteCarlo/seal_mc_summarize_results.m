function summary = seal_mc_summarize_results(rows)
%SEAL_MC_SUMMARIZE_RESULTS Keep every attempt in the counts and score valid rows.
summary = table();
if isempty(rows), return; end
keys = {'algorithm','n_patch','snr_db','patch_area_mm2','waveform_type','noise_type'};
keys = intersect(keys,rows.Properties.VariableNames,'stable');
if isempty(keys)
    g = ones(height(rows),1);
else
    [g,summary] = findgroups(rows(:,keys));
end
status = repmat("ok",height(rows),1);
if ismember('status',rows.Properties.VariableNames), status = string(rows.status); end
ok = status=="ok";
summary.n_total = accumarray(g,1);
summary.n_ok = accumarray(g,double(ok));
summary.n_empty = accumarray(g,double(status=="empty"));
summary.n_failed = summary.n_total-summary.n_ok-summary.n_empty;
summary.success_rate = summary.n_ok./summary.n_total;
if ismember('converged',rows.Properties.VariableNames)
    summary.n_converged = accumarray(g,double(rows.converged==1));
    summary.n_not_converged = accumarray(g,double(rows.converged==0));
end
names = [seal_mc_metric_names(),{'runtime_sec','iterations'}];
for f = intersect(names,rows.Properties.VariableNames,'stable')
    x = rows.(f{1});
    x(~ok | ~isfinite(x)) = NaN;
    summary.([f{1} '_mean']) = splitapply(@(v) mean(v,'omitnan'),x,g);
    summary.([f{1} '_std']) = splitapply(@(v) std(v,'omitnan'),x,g);
    summary.([f{1} '_median']) = splitapply(@(v) median(v,'omitnan'),x,g);
end
end
