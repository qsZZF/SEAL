function signature = seal_mc_trial_digest(t)
% Hash actual observations and active sources without persisting any matrices.
patches = cellfun(@(x) x(:),t.activeIndices,'UniformOutput',false);
ids = unique(vertcat(patches{:}));
signature = string(seal_mc_digest(double(t.seedVertices(:)),double(ids(:)), ...
    double(t.source(ids,:)),double(t.sensor),double(t.sensorNoise),double(t.noiseCovariance)));
end
