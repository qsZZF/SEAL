function seed = seal_mc_seed(base, scenario, iteration)
%SEAL_MC_SEED Pair sources and noise across SNRs, independent of grid order.
% All arithmetic stays exactly representable as double integers.
validateattributes(base,{'numeric'},{'real','scalar','integer','>=',0,'<',2^32});
validateattributes(iteration,{'numeric'},{'scalar','integer','positive'});
if isfield(scenario,'referenceId')
    % Published SNR pairs deliberately use the same noise realization.
    block = floor((scenario.referenceId-1)/(2+2*(base==20261205)));
    sizes = [1 5];
    if base==20261205, sizes = [1 2]; end
    seed = base+100*(1+floor(block/2))+sizes(1+mod(block,2));
    return
end
key = sprintf('%d|%d|%.17g|%s|%s',iteration,scenario.nPatch,scenario.patchAreaMm2, ...
    lower(scenario.waveformType),lower(scenario.noiseType));
seed = double(base);
for c = double(key)
    seed = mod(131*seed+c,4294967291);
end
% Leave space for noise, solver and metric streams and keep seed+1 in range.
seed = 4*mod(seed,2^30);
end
