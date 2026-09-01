function metadata = seal_validateAlgorithmOutput( ...
        spec, resolvedParameters, context, rawSource)
%SEAL_VALIDATEALGORITHMOUTPUT Enforce the registered source-row contract.
%   metadata = seal_validateAlgorithmOutput(spec, params, context, raw)
%   resolves the algorithm output layout and verifies that RAW has one row
%   per leadfield component or one row per source location, as declared.
%   RAW is never reshaped, reduced, normalized, or otherwise modified.

    if nargin < 4
        error('SEAL:AlgorithmOutput:MissingRawSource', ...
            'spec, resolvedParameters, context, and rawSource are required.');
    end
    if ~(isnumeric(rawSource) && ~isempty(rawSource) && ...
            ndims(rawSource) <= 3)
        error('SEAL:AlgorithmOutput:InvalidRawSource', ...
            'rawSource must be a nonempty numeric array with at most three dimensions.');
    end

    metadata = seal_resolveAlgorithmOutputLayout( ...
        spec, resolvedParameters, context, rawSource);

    if ~metadata.RowCountMatches
        error('SEAL:AlgorithmOutput:RowCountMismatch', ...
            ['Algorithm "%s" resolved to layout "%s" and therefore ' ...
             'requires %d source rows, but the raw solver output has %d. ' ...
             'No orientation aggregation was applied.'], ...
            metadata.AlgorithmID, metadata.Layout, ...
            metadata.ExpectedRows, metadata.ObservedRows);
    end

    metadata.Validated = true;
    metadata.IsValid = true;
    metadata.ValidationStatus = 'valid';
end
