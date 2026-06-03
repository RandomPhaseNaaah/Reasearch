function [T, mu, occRJ, info] = solve_RJ_mesh(E, P, U)
%SOLVE_RJ_MESH Solve n_k=T/(E_k-mu) from finite-spectrum P and U.

    E = real(E(:));
    M = numel(E);
    T = NaN;
    mu = NaN;
    occRJ = NaN(M,1);
    info = struct('valid', false, 'branch', 'undefined', 'u', NaN, 'meanE', mean(E));

    if P <= 0 || ~isfinite(P) || ~isfinite(U) || M < 2
        info.branch = 'invalid input';
        return
    end

    u = U/P;
    meanE = mean(E);
    info.u = u;
    info.meanE = meanE;
    scale = max([1, abs(E(:).'), abs(u), max(E)-min(E)]);

    if abs(u - meanE) < 1e-11*scale
        T = Inf;
        mu = Inf;
        occRJ = (P/M)*ones(M,1);
        info.valid = true;
        info.branch = 'infinite temperature equipartition';
        return
    end

    ratio = @(muVal) sum(E./(E - muVal))/sum(1./(E - muVal));
    if u < meanE
        info.branch = 'positive T: mu < min(E)';
        xRoot = find_positive_root(@(x) ratio(min(E)-x) - u, scale);
        mu = min(E) - xRoot;
    else
        info.branch = 'negative T: mu > max(E)';
        xRoot = find_positive_root(@(x) ratio(max(E)+x) - u, scale);
        mu = max(E) + xRoot;
    end

    denom = E - mu;
    T = P/sum(1./denom);
    occRJ = T./denom;
    tol = 1e-9*max(1, P/M);
    occRJ(occRJ < 0 & abs(occRJ) < tol) = 0;
    info.valid = all(occRJ >= -tol) && isfinite(T) && isfinite(mu);
end

function xRoot = find_positive_root(f, scale)
    xGrid = scale*logspace(-12, 12, 700).';
    y = arrayfun(f, xGrid);
    finite = isfinite(y);
    xGrid = xGrid(finite);
    y = y(finite);
    idx = find(y(1:end-1).*y(2:end) <= 0, 1, 'first');
    if isempty(idx)
        [~, idxMin] = min(abs(y));
        if abs(y(idxMin)) < 1e-8
            xRoot = xGrid(idxMin);
            return
        end
        error('No positive root found for RJ equation.');
    end
    xRoot = fzero(f, [xGrid(idx), xGrid(idx+1)]);
end
