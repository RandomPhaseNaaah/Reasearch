clear
close all
clc

%% Note.12 M unitarity verification
% This script does not modify Science2023.m.  It compares three linear
% two-roundtrip matrices in the same interleaved order [v1,u1,v2,u2,...].

cases(1) = struct('name',"Current Science2023 parameters", ...
    'C',0.5, 'phi',0.5*pi, 'N',20);
cases(2) = struct('name',"Science Fig.2-like parameters", ...
    'C',0.3, 'phi',0.25*pi, 'N',20);

allResults = table();

for caseIdx = 1:numel(cases)
    cfg = cases(caseIdx);
    fprintf('\n=== %s ===\n', cfg.name);
    fprintf('C = %.6g, phi/pi = %.6g, N = %d\n', cfg.C, cfg.phi/pi, cfg.N);

    matrices = build_note12_test_matrices(cfg);
    resultCase = diagnose_matrix_set(matrices, cfg);
    allResults = [allResults; resultCase]; %#ok<AGROW>

    plot_matrix_difference(matrices, cfg);
end

disp(' ');
disp('=== Compact summary ===');
disp(allResults);

%% Local functions

function matrices = build_note12_test_matrices(cfg)
    N = cfg.N;
    nSites = N + 1;
    beta = acos(sqrt(cfg.C));
    r = cos(beta);
    t = sin(beta);
    phi = cfg.phi;

    UCell = [-r^2*exp(1i*phi), 1i*t*r*exp(1i*phi); ...
              1i*t*r*exp(-1i*phi), -r^2*exp(-1i*phi)];
    LCell = [t^2, 1i*t*r; 0, 0];
    RCell = [0, 0; 1i*t*r, t^2];

    onesL = spdiags(ones(nSites,1), -1, nSites, nSites);
    onesR = spdiags(ones(nSites,1), +1, nSites, nSites);
    bulkOpen = kron(eye(nSites), UCell) + kron(onesL, LCell) + kron(onesR, RCell);

    MPeriodic = bulkOpen;
    MPeriodic(1:2, 2*nSites-1:2*nSites) = LCell;
    MPeriodic(2*nSites-1:2*nSites, 1:2) = RCell;

    MCurrentPatch = bulkOpen;
    boundaryCell = [-exp(1i*phi), 0; 0, -exp(-1i*phi)];
    MCurrentPatch(1:2, 1:2) = boundaryCell;
    MCurrentPatch(2*nSites-1:2*nSites, 2*nSites-1:2*nSites) = boundaryCell;
    MCurrentPatch(3:4, 1:2) = zeros(2);
    MCurrentPatch(2*nSites-3:2*nSites-2, 2*nSites-1:2*nSites) = zeros(2);

    MReflective = build_reflective_from_basis(nSites, t, r, phi);

    matrices = struct();
    matrices.periodic = full(MPeriodic);
    matrices.reflective = full(MReflective);
    matrices.currentPatch = full(MCurrentPatch);
end

function M = build_reflective_from_basis(nSites, tBulk, rBulk, phi)
    t = tBulk*ones(nSites,1);
    r = rBulk*ones(nSites,1);
    t([1,end]) = 0;
    r([1,end]) = 1;

    dim = 2*nSites;
    M = zeros(dim, dim);
    for col = 1:dim
        e = zeros(dim,1);
        e(col) = 1;
        psi1 = one_roundtrip_linear_reflective(e, t, r, +phi/2, -phi/2);
        psi2 = one_roundtrip_linear_reflective(psi1, t, r, -phi/2, +phi/2);
        M(:,col) = psi2;
    end
end

function psiNext = one_roundtrip_linear_reflective(psi, t, r, phiU, phiV)
    % Interleaved state order is [v1,u1,v2,u2,...].
    v = psi(1:2:end);
    u = psi(2:2:end);

    mixedU = (t(:).*u + 1i*r(:).*v) * exp(1i*phiU);
    mixedV = (t(:).*v + 1i*r(:).*u) * exp(1i*phiV);

    uNext = zeros(size(u));
    vNext = zeros(size(v));

    % Reflective boundary is imposed before composing the two-roundtrip M.
    uNext(2:end) = mixedU(1:end-1);
    vNext(1:end-1) = mixedV(2:end);
    uNext(1) = mixedV(1);
    vNext(end) = mixedU(end);

    psiNext = zeros(size(psi));
    psiNext(1:2:end) = vNext;
    psiNext(2:2:end) = uNext;
end

function resultCase = diagnose_matrix_set(matrices, cfg)
    names = ["periodic"; "reflective"; "current_patch"];
    fields = ["periodic"; "reflective"; "currentPatch"];
    nMat = numel(names);

    caseName = strings(nMat,1);
    matrixName = strings(nMat,1);
    unitLeft = zeros(nMat,1);
    unitRight = zeros(nMat,1);
    normalErr = zeros(nMat,1);
    maxEigAbsErr = zeros(nMat,1);
    maxRowNormErr = zeros(nMat,1);
    maxColNormErr = zeros(nMat,1);

    for idx = 1:nMat
        M = matrices.(fields(idx));
        dim = size(M,1);
        I = eye(dim);
        eigValues = eig(M);

        caseName(idx) = cfg.name;
        matrixName(idx) = names(idx);
        unitLeft(idx) = norm(M'*M - I, 'fro')/norm(I, 'fro');
        unitRight(idx) = norm(M*M' - I, 'fro')/norm(I, 'fro');
        normalErr(idx) = norm(M'*M - M*M', 'fro')/norm(I, 'fro');
        maxEigAbsErr(idx) = max(abs(abs(eigValues) - 1));
        maxRowNormErr(idx) = max(abs(sum(abs(M).^2, 2) - 1));
        maxColNormErr(idx) = max(abs(sum(abs(M).^2, 1) - 1)).';

        fprintf('%-14s  unitL %.3e  unitR %.3e  normal %.3e  eigAbs %.3e  row %.3e  col %.3e\n', ...
            matrixName(idx), unitLeft(idx), unitRight(idx), normalErr(idx), ...
            maxEigAbsErr(idx), maxRowNormErr(idx), maxColNormErr(idx));
    end

    diffErr = norm(matrices.currentPatch - matrices.reflective, 'fro') ...
        / norm(matrices.reflective, 'fro');
    fprintf('current_patch vs reflective relative Frobenius error: %.3e\n', diffErr);

    patchVsReflective = diffErr*ones(nMat,1);
    resultCase = table(caseName, matrixName, unitLeft, unitRight, normalErr, ...
        maxEigAbsErr, maxRowNormErr, maxColNormErr, patchVsReflective);
end

function plot_matrix_difference(matrices, cfg)
    diffMat = abs(matrices.currentPatch - matrices.reflective);

    figure('Color','w', 'Name', char("Note.12 M difference - " + cfg.name));
    imagesc(diffMat);
    axis image
    colormap hot
    colorbar
    xlabel('Column index in [v_1,u_1,v_2,u_2,...]');
    ylabel('Row index in [v_1,u_1,v_2,u_2,...]');
    title(sprintf('|M_{current patch} - M_{reflective}|, C=%.3g, \\phi/\\pi=%.3g', ...
        cfg.C, cfg.phi/pi));
end
