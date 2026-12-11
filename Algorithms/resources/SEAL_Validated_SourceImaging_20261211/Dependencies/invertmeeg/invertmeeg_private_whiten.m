function [DataW, LW, Whitener, SensorTransform, TraceScale] = invertmeeg_private_whiten(Data, L, Cnoise, traceNormalize)
% Whitening helper for direct MATLAB ports of invertmeeg solvers.

    nCh = size(L, 1);
    if isempty(Cnoise)
        Cnoise = eye(nCh);
    end
    Cnoise = double((Cnoise + Cnoise') / 2);
    [U, S] = svd(Cnoise, 'econ');
    s = diag(S);
    tol = max(s) * 1e-12;
    keep = s > tol;
    if any(keep)
        Whitener = diag(1 ./ sqrt(s(keep))) * U(:, keep)';
    else
        Whitener = eye(nCh);
    end
    DataW = Whitener * Data;
    LW = Whitener * L;
    SensorTransform = Whitener;
    TraceScale = 1.0;
    if traceNormalize
        tr = trace(LW * LW');
        if tr > 0
            TraceScale = size(LW, 1) / tr;
            scale = sqrt(TraceScale);
            DataW = scale * DataW;
            LW = scale * LW;
        end
    end
end
