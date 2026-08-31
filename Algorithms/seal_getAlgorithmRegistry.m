function reg = seal_getAlgorithmRegistry()
%SEAL_GETALGORITHMREGISTRY Return the legacy GUI registry view.
%   This compatibility wrapper keeps the parent/title/params contract used
%   by the current GUI and quick-execution path. The authoritative metadata
%   lives in the independent seal_spec_*.m files loaded by
%   seal_getAlgorithmCatalog.

catalog = seal_getAlgorithmCatalog();
algorithms = catalog.Algorithms;
reg = struct();

for index = 1:numel(algorithms)
    spec = algorithms(index);
    if ~spec.Enabled
        continue;
    end
    legacy = spec.Legacy;
    reg.(spec.ID) = struct( ...
        'parent', legacy.Parent, ...
        'title', legacy.Title, ...
        'params', {legacy.Params});
end
end
