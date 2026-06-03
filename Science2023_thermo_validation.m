%% Science2023 validation copy with waveguide-style thermodynamic diagnostics
% The original Science2023.m is not modified.
% Dynamics below follows the user's Science2023.m pointwise evolution form.

clear; clc; close all;
rng(31);

%% Constants & Variables

cfg = science2023_validation_config("scienceFig2Quick");

%% Propagation Operator

[UF, lat] = build_science2023_original_UF(cfg);
causalAudit = audit_UF_against_causal_update(UF, cfg);

%% Spectrum

[modes, band] = calculate_modes_and_bulk_upper_band(UF, cfg);

fprintf('\n=== Linear mesh checks ===\n');
fprintf('Preset: %s\n', cfg.presetName);
fprintf('Original-style N = %d, field columns = %d, total modes = %d\n', ...
    cfg.N, lat.fieldColumns, modes.nModes);
fprintf('Upper bulk modes: %d of %d upper modes; removed localized/edge-like modes: %s\n', ...
    band.nModes, band.nAllUpperModes, mat2str(band.edgeIdx(:).'));
fprintf('Unitarity error ||U^*U-I||/M = %.3e\n', modes.unitaryError);
fprintf('Mode orthogonality error ||V^*V-I||/M = %.3e\n', modes.orthogonalityError);
fprintf('Causal two-step UF audit: relative full-matrix error = %.3e, sampled basis error = %.3e\n', ...
    causalAudit.relativeFullError, causalAudit.relativeSampleError);
if causalAudit.relativeFullError > cfg.causalAuditWarn
    fprintf('Warning: UF and the pointwise causal update are not identical under the current indexing/boundary convention.\n');
end

%% Initial mode selections

positiveCase = make_initial_case("positiveCase", "low-energy", cfg, modes, band, cfg.seedPositive);
negativeCase = make_initial_case("negativeCase", "high-energy", cfg, modes, band, cfg.seedNegative);

%% Pulse evolution and diagnostics

result = struct();
result.cfg = cfg;
result.lat = lat;
result.causalAudit = causalAudit;
result.modes = modes;
result.band = band;
result.positiveCase = run_thermalization_case(positiveCase, cfg, modes, band);
result.negativeCase = run_thermalization_case(negativeCase, cfg, modes, band);

%% Summary

print_case_summary(result.positiveCase, cfg);
print_case_summary(result.negativeCase, cfg);

outDir = fileparts(mfilename("fullpath"));
if isempty(outDir)
    outDir = pwd;
end
stamp = char(datetime("now", "Format", "yyyyMMdd_HHmmss"));
outFile = fullfile(outDir, "Science2023_thermo_validation_result_" + stamp + ".mat");
save(outFile, "cfg", "lat", "modes", "band", "result");
fprintf('\nSaved result: %s\n', outFile);

%% Figures

if cfg.makePlots
    plot_validation_diagnostics(result);
end

%% Functions

function cfg = science2023_validation_config(presetName)
    arguments
        presetName (1,1) string = "scienceFig2Quick"
    end

    cfg = struct();
    cfg.presetName = char(presetName);
    cfg.makePlots = true;
    cfg.Nr = 20;                % random initial phases
    cfg.M = 80;                 % short propagation for quick statistical checks
    cfg.longRunM = 250;
    cfg.sampleEvery = 2;        % diagnostics at odd m, matching the original mode-space plot
    cfg.nExcited = 10;
    cfg.P0 = 100;
    cfg.xi = 0.02;
    cfg.seedPositive = 101;
    cfg.seedNegative = 202;
    cfg.rjErrorWarn = 0.35;
    cfg.leakageWarn = 0.20;
    cfg.powerDriftWarn = 1e-8;
    cfg.edgeWeightThreshold = 0.35;
    cfg.iprThreshold = 0.18;
    cfg.causalAuditBasisCount = 8;
    cfg.causalAuditWarn = 1e-10;

    switch presetName
        case "scienceFig2Quick"
            cfg.C = 0.30;
            cfg.beta = acos(sqrt(cfg.C));
            cfg.N = 20;         % gives 2*(N+1)=42 modes, as in Science Fig.2
            cfg.phi = 0.25*pi;
        case "debugOriginal"
            cfg.C = 0.50;
            cfg.beta = acos(sqrt(cfg.C));
            cfg.N = 21;         % user's preliminary script value
            cfg.phi = 1.00*pi;
            cfg.M = 60;
            cfg.Nr = 3;
            cfg.P0 = 1;
            cfg.xi = 5;
        otherwise
            error('Unknown presetName: %s', presetName);
    end
end

function [UF, lat] = build_science2023_original_UF(cfg)
    N = cfg.N;
    r = cos(cfg.beta);
    t = sin(cfg.beta);
    phi = cfg.phi;

    U_cell = [-r^2*exp(1i*phi), 1i*t*r*exp(1i*phi); ...
              1i*t*r*exp(-1i*phi), -r^2*exp(-1i*phi)];
    L_cell = [t^2, 1i*t*r; ...
              0, 0];
    R_cell = [0, 0; ...
              1i*t*r, t^2];

    ones_L = spdiags(ones(N+1,1), -1, N+1, N+1);
    ones_R = spdiags(ones(N+1,1), +1, N+1, N+1);

    UF = kron(eye(N+1), U_cell) + kron(ones_L, L_cell) + kron(ones_R, R_cell);
    UF(1:2, 2*(N+1)-1:2*(N+1)) = L_cell;
    UF(2*(N+1)-1:2*(N+1), 1:2) = R_cell;

    lat = struct();
    lat.fieldColumns = 2*N + 1;
    lat.modeDimension = 2*(N+1);
    lat.position = -N:N;
    lat.modePosition = 1:2*(N+1);
    lat.boundary = 'same as Science2023.m: UF has wrapped cell links; point evolution uses the original double-loop indexing';
end

function audit = audit_UF_against_causal_update(UF, cfg)
    nModes = size(UF, 1);
    UFcausal = zeros(nModes, nModes);

    for col = 1:nModes
        psi0 = zeros(nModes, 1);
        psi0(col) = 1;
        [u0, v0] = psi_to_original_uv_row(psi0, cfg.N);
        [u3, v3] = propagate_two_roundtrips_causal_linear(u0, v0, cfg);
        UFcausal(:, col) = original_uv_row_to_psi(u3, v3);
    end

    sampleIdx = unique(round(linspace(1, nModes, min(cfg.causalAuditBasisCount, nModes))));
    audit = struct();
    audit.relativeFullError = norm(UF - UFcausal, 'fro')/max(norm(UF, 'fro'), eps);
    audit.relativeSampleError = norm(UF(:, sampleIdx) - UFcausal(:, sampleIdx), 'fro')/ ...
        max(norm(UF(:, sampleIdx), 'fro'), eps);
    audit.sampleIdx = sampleIdx(:);
    audit.UFcausal = UFcausal;
    audit.note = 'UFcausal is built by applying the same Science2023.m pointwise causal equation for two linear roundtrips.';
end

function [u3, v3] = propagate_two_roundtrips_causal_linear(u0, v0, cfg)
    u = zeros(3, 2*cfg.N+1);
    v = zeros(3, 2*cfg.N+1);
    u(1, :) = u0;
    v(1, :) = v0;

    phiU = [-0.5*cfg.phi; +0.5*cfg.phi; -0.5*cfg.phi];
    phiV = [+0.5*cfg.phi; -0.5*cfg.phi; +0.5*cfg.phi];

    for m = 2:3
        for n = -(cfg.N-1):1:(cfg.N-1)
            u(m, n+cfg.N+1) = (cos(cfg.beta)*u(m-1, n+cfg.N+2) + ...
                1i*sin(cfg.beta)*v(m-1, n+cfg.N+2))*exp(1i*phiU(m));
            v(m, n+cfg.N+1) = (1i*sin(cfg.beta)*u(m-1, n+cfg.N) + ...
                cos(cfg.beta)*v(m-1, n+cfg.N))*exp(1i*phiV(m));
        end
    end

    u3 = u(3, :);
    v3 = v(3, :);
end

function [modes, band] = calculate_modes_and_bulk_upper_band(UF, cfg)
    [V, value] = eig(full(UF), 'vector');
    [epsilon, ind] = sort(real(-1i*log(value)), 'descend');
    V = V(:, ind);
    value = value(ind);

    for kk = 1:size(V, 2)
        V(:, kk) = V(:, kk)/max(norm(V(:, kk)), eps);
        [~, idxMax] = max(abs(V(:, kk)));
        V(:, kk) = V(:, kk)*exp(-1i*angle(V(idxMax, kk)));
    end

    modes = struct();
    modes.V = V;
    modes.lambda = value;
    modes.epsilon = epsilon(:);
    modes.nModes = numel(epsilon);
    modes.unitaryError = norm(UF'*UF - eye(size(UF)), "fro")/max(1, size(UF, 1));
    modes.orthogonalityError = norm(V'*V - eye(size(V, 2)), "fro")/max(1, size(V, 2));
    modes.branch = 'Science2023.m: real(-1i*log(lambda)), sorted descending';

    nBand = modes.nModes/2;
    allUpperIdx = (1:nBand).';  % descending sort: first half is the high-quasienergy band
    [edgeWeight, ipr] = mode_localization_metrics_original_grid(V(:, allUpperIdx), cfg.N);
    edgeMask = edgeWeight > cfg.edgeWeightThreshold | ipr > cfg.iprThreshold;
    bulkIdx = allUpperIdx(~edgeMask);

    band = struct();
    band.name = 'upper bulk';
    band.allUpperIdx = allUpperIdx;
    band.edgeIdx = allUpperIdx(edgeMask);
    band.idx = bulkIdx;
    band.localIdx = (1:numel(bulkIdx)).';
    band.allUpperRawEnergy = modes.epsilon(allUpperIdx);
    band.rawEnergy = modes.epsilon(bulkIdx);
    band.energyZero = mean(band.rawEnergy);
    band.energy = band.rawEnergy - band.energyZero;
    band.edgeWeightAllUpper = edgeWeight;
    band.iprAllUpper = ipr;
    band.bulkMaskAllUpper = ~edgeMask;
    band.nModes = numel(bulkIdx);
    band.nAllUpperModes = nBand;
end

function [edgeWeight, ipr] = mode_localization_metrics_original_grid(modeMatrix, N)
    nModes = size(modeMatrix, 2);
    edgeWeight = zeros(nModes, 1);
    ipr = zeros(nModes, 1);

    for kk = 1:nModes
        [uMode, vMode] = mode_to_original_uv(modeMatrix(:, kk), N);
        profile = abs(uMode(:)).^2 + abs(vMode(:)).^2;
        profile = profile/max(sum(profile), eps);
        edgeWeight(kk) = profile(1) + profile(end);
        ipr(kk) = sum(profile.^2);
    end
end

function caseInfo = make_initial_case(caseName, windowName, cfg, ~, band, seed)
    rng(seed);
    nExcited = min(cfg.nExcited, band.nModes);

    switch windowName
        case "low-energy"
            [~, energyOrder] = sort(band.energy, 'ascend');
            selectedLocal = sort(energyOrder(1:nExcited));
            expectedSign = +1;
        case "high-energy"
            [~, energyOrder] = sort(band.energy, 'descend');
            selectedLocal = sort(energyOrder(1:nExcited));
            expectedSign = -1;
        otherwise
            error('Unknown windowName: %s', windowName);
    end

    caseInfo = struct();
    caseInfo.name = char(caseName);
    caseInfo.windowName = char(windowName);
    caseInfo.selectedLocal = selectedLocal;
    caseInfo.selectedGlobal = band.idx(selectedLocal);
    caseInfo.selectedEnergy = band.energy(selectedLocal);
    caseInfo.expectedTSign = expectedSign;
    caseInfo.seed = seed;
end

function caseResult = run_thermalization_case(caseInfo, cfg, modes, band)
    sampleIdx = 1:cfg.sampleEvery:cfg.M;
    nSamples = numel(sampleIdx);
    occAll = zeros(nSamples, band.nModes, cfg.Nr);
    fieldAll = zeros(nSamples, 2*cfg.N+1, cfg.Nr);
    thermoAll = initialize_thermo_arrays(nSamples, cfg.Nr);

    for rr = 1:cfg.Nr
        rng(caseInfo.seed + 1000*rr);

        ck0 = zeros(modes.nModes, 1);
        theta = 2*pi*rand(numel(caseInfo.selectedGlobal), 1);
        ck0(caseInfo.selectedGlobal) = sqrt(cfg.P0/numel(caseInfo.selectedGlobal)) .* exp(1i*theta);
        psiSelected = modes.V * ck0;

        u = zeros(cfg.M, 2*cfg.N+1);
        v = zeros(cfg.M, 2*cfg.N+1);
        u(1, 1:2:2*cfg.N+1) = psiSelected(2:2:end);
        v(1, 1:2:2*cfg.N+1) = psiSelected(1:2:end);

        phiU = zeros(cfg.M, 1);
        phiV = zeros(cfg.M, 1);
        for mm = 1:cfg.M
            if mod(mm, 2) == 1
                phiU(mm) = -0.5*cfg.phi;
                phiV(mm) = +0.5*cfg.phi;
            else
                phiU(mm) = +0.5*cfg.phi;
                phiV(mm) = -0.5*cfg.phi;
            end
        end

        for m = 2:cfg.M
            for n = -(cfg.N-1):1:(cfg.N-1)
                u(m, n+cfg.N+1) = (cos(cfg.beta)*u(m-1, n+cfg.N+2) + ...
                    1i*sin(cfg.beta)*v(m-1, n+cfg.N+2))*exp(1i*phiU(m));
                u(m, n+cfg.N+1) = u(m, n+cfg.N+1)*exp(1i*cfg.xi*abs(u(m, n+cfg.N+1)).^2);

                v(m, n+cfg.N+1) = (1i*sin(cfg.beta)*u(m-1, n+cfg.N) + ...
                    cos(cfg.beta)*v(m-1, n+cfg.N))*exp(1i*phiV(m));
                v(m, n+cfg.N+1) = v(m, n+cfg.N+1)*exp(1i*cfg.xi*abs(v(m, n+cfg.N+1)).^2);
            end
        end

        for ss = 1:nSamples
            m = sampleIdx(ss);
            obs = calc_band_observables_original_grid(u(m, :), v(m, :), modes, band);
            occAll(ss, :, rr) = obs.occBand;
            fieldAll(ss, :, rr) = abs(u(m, :)).^2 + abs(v(m, :)).^2;
            thermoAll = store_thermo_sample(thermoAll, obs, ss, rr);
        end
    end

    caseResult = struct();
    caseResult.name = caseInfo.name;
    caseResult.windowName = caseInfo.windowName;
    caseResult.selectedLocal = caseInfo.selectedLocal;
    caseResult.selectedGlobal = caseInfo.selectedGlobal;
    caseResult.selectedEnergy = caseInfo.selectedEnergy;
    caseResult.expectedTSign = caseInfo.expectedTSign;
    caseResult.sampleIdx = sampleIdx(:);
    caseResult.occMean = mean(occAll, 3);
    caseResult.occStd = std(occAll, 0, 3);
    caseResult.fieldMean = mean(fieldAll, 3);
    caseResult.fieldStd = std(fieldAll, 0, 3);
    caseResult.rawOcc = occAll;
    caseResult.thermo = average_thermo_arrays(thermoAll);
    caseResult.initialRJ = fit_rj_from_occ(band.energy, caseResult.occMean(1, :).', caseResult.occStd(1, :).');
    caseResult.finalRJ = fit_rj_from_occ(band.energy, caseResult.occMean(end, :).', caseResult.occStd(end, :).');
    lateStart = max(1, round(0.75*nSamples));
    caseResult.lateRJ = fit_rj_from_occ(band.energy, mean(caseResult.occMean(lateStart:end, :), 1).', ...
        mean(caseResult.occStd(lateStart:end, :), 1).');
    caseResult.validation = validate_case(caseResult, cfg);
end

function obs = calc_band_observables_original_grid(vecU, vecV, modes, band)
    occFull = project_original_grid(vecU, vecV, modes.V);
    occBand = occFull(band.idx);

    totalPower = sum(abs(vecU(:)).^2) + sum(abs(vecV(:)).^2);
    bandPower = sum(occBand);
    bandEnergy = sum(band.energy(:).*occBand(:));
    entropy = sum(log(max(occBand(:), realmin)));
    [T, mu, occRJ, rjInfo] = solve_rj_mesh(band.energy, bandPower, bandEnergy);

    obs = struct();
    obs.occFull = occFull;
    obs.occBand = occBand;
    obs.totalPower = totalPower;
    obs.modalPower = sum(occFull);
    obs.bandPower = bandPower;
    obs.upperFraction = bandPower/max(totalPower, eps);
    obs.leakage = max(0, 1 - obs.upperFraction);
    obs.bandEnergy = bandEnergy;
    obs.entropy = entropy;
    obs.T = T;
    obs.mu = mu;
    obs.occRJ = occRJ;
    obs.rjInfo = rjInfo;
    obs.RJError = norm(occBand(:)-occRJ(:))/max(norm(occBand(:)), eps);
end

function occ = project_original_grid(vecU, vecV, eigenmode)
    nModes = size(eigenmode, 2);
    Ngrid = nModes - 1;
    occ = zeros(nModes, 1);

    for modeNum = 1:nModes
        uMode = zeros(1, Ngrid);
        vMode = zeros(1, Ngrid);
        uMode(1:2:end) = eigenmode(2:2:end, modeNum);
        vMode(1:2:end) = eigenmode(1:2:end, modeNum);
        innerU = vecU*uMode';
        innerV = vecV*vMode';
        occ(modeNum) = abs(innerU + innerV)^2;
    end
end

function [uMode, vMode] = mode_to_original_uv(psi, N)
    uMode = zeros(1, 2*N+1);
    vMode = zeros(1, 2*N+1);
    uMode(1:2:end) = psi(2:2:end);
    vMode(1:2:end) = psi(1:2:end);
end

function [uRow, vRow] = psi_to_original_uv_row(psi, N)
    uRow = zeros(1, 2*N+1);
    vRow = zeros(1, 2*N+1);
    uRow(1:2:end) = psi(2:2:end);
    vRow(1:2:end) = psi(1:2:end);
end

function psi = original_uv_row_to_psi(uRow, vRow)
    nSites = numel(1:2:numel(uRow));
    psi = zeros(2*nSites, 1);
    psi(1:2:end) = vRow(1:2:end).';
    psi(2:2:end) = uRow(1:2:end).';
end

function fit = fit_rj_from_occ(energy, occ, occStd)
    if nargin < 3
        occStd = zeros(size(occ));
    end
    occ = max(real(occ(:)), 0);
    occStd = real(occStd(:));
    P = sum(occ);
    U = sum(energy(:).*occ);
    [T, mu, occRJ, info] = solve_rj_mesh(energy, P, U);

    fit = struct();
    fit.P = P;
    fit.U = U;
    fit.S = sum(log(max(occ, realmin)));
    fit.T = T;
    fit.mu = mu;
    fit.occ = occ;
    fit.occStd = occStd;
    fit.occRJ = occRJ;
    fit.RJError = norm(occ-occRJ)/max(norm(occ), eps);
    fit.info = info;
end

function [T, mu, occRJ, info] = solve_rj_mesh(energy, P, U)
    energy = real(energy(:));
    nModes = numel(energy);
    T = NaN;
    mu = NaN;
    occRJ = NaN(nModes, 1);
    info = struct('valid', false, 'branch', 'undefined');

    if P <= 0 || ~isfinite(P) || ~isfinite(U)
        info.branch = 'invalid P or U';
        return
    end

    uMean = U/P;
    eMean = mean(energy);
    scale = max([1; abs(energy); abs(uMean)]);

    if abs(uMean - eMean) < 1e-12*scale
        T = Inf;
        mu = Inf;
        occRJ = (P/nModes)*ones(nModes, 1);
        info.valid = true;
        info.branch = 'infinite temperature';
        return
    end

    ratio = @(muVal) sum(energy./(energy - muVal))/sum(1./(energy - muVal));

    if uMean < eMean
        info.branch = 'positive T, mu below band';
        xRoot = positive_root(@(x) ratio(min(energy) - x) - uMean, scale);
        mu = min(energy) - xRoot;
    else
        info.branch = 'negative T, mu above band';
        xRoot = positive_root(@(x) ratio(max(energy) + x) - uMean, scale);
        mu = max(energy) + xRoot;
    end

    denom = energy - mu;
    T = P/sum(1./denom);
    occRJ = T./denom;
    info.valid = all(isfinite(occRJ)) && all(occRJ >= -1e-9) && isfinite(T) && isfinite(mu);
end

function xRoot = positive_root(fun, scale)
    lo = max(1e-12, 1e-9*scale);
    hi = max(1, scale);
    fLo = fun(lo);
    fHi = fun(hi);

    count = 0;
    while sign(fLo) == sign(fHi) && count < 80
        hi = 2*hi;
        fHi = fun(hi);
        count = count + 1;
    end

    if sign(fLo) == sign(fHi)
        xGrid = logspace(log10(lo), log10(hi), 400);
        fGrid = arrayfun(fun, xGrid);
        [~, idx] = min(abs(fGrid));
        xRoot = xGrid(idx);
    else
        xRoot = fzero(fun, [lo, hi]);
    end
end

function thermoAll = initialize_thermo_arrays(nSamples, nRuns)
    names = ["P", "U", "S", "T", "mu", "RJError", "totalPower", "modalPower", "upperFraction", "leakage"];
    thermoAll = struct();
    for name = names
        thermoAll.(name) = zeros(nSamples, nRuns);
    end
end

function thermoAll = store_thermo_sample(thermoAll, obs, s, rr)
    thermoAll.P(s, rr) = obs.bandPower;
    thermoAll.U(s, rr) = obs.bandEnergy;
    thermoAll.S(s, rr) = obs.entropy;
    thermoAll.T(s, rr) = obs.T;
    thermoAll.mu(s, rr) = obs.mu;
    thermoAll.RJError(s, rr) = obs.RJError;
    thermoAll.totalPower(s, rr) = obs.totalPower;
    thermoAll.modalPower(s, rr) = obs.modalPower;
    thermoAll.upperFraction(s, rr) = obs.upperFraction;
    thermoAll.leakage(s, rr) = obs.leakage;
end

function thermo = average_thermo_arrays(thermoAll)
    fields = fieldnames(thermoAll);
    thermo = struct();
    for ii = 1:numel(fields)
        name = fields{ii};
        thermo.(name) = mean(thermoAll.(name), 2, "omitnan");
        thermo.([name 'Std']) = std(thermoAll.(name), 0, 2, "omitnan");
        thermo.([name 'Raw']) = thermoAll.(name);
    end

    thermo.relativeTotalPowerDrift = max(abs(thermo.totalPower - thermo.totalPower(1)))/max(abs(thermo.totalPower(1)), eps);
    thermo.relativeBandEnergyDrift = max(abs(thermo.U - thermo.U(1)))/max(abs(thermo.U(1)), eps);
end

function validation = validate_case(caseResult, cfg)
    thermo = caseResult.thermo;
    validation = struct();
    validation.temperatureSignOK = sign(thermo.T(end)) == caseResult.expectedTSign;
    validation.RJErrorOK = thermo.RJError(end) < cfg.rjErrorWarn;
    validation.leakageOK = thermo.leakage(end) < cfg.leakageWarn;
    validation.powerDriftOK = thermo.relativeTotalPowerDrift < cfg.powerDriftWarn;
end

function print_case_summary(caseResult, cfg)
    thermo = caseResult.thermo;
    fprintf('\n=== %s (%s) ===\n', caseResult.name, caseResult.windowName);
    fprintf('Random-phase realizations: %d\n', cfg.Nr);
    fprintf('Selected bulk upper-band local modes: %s\n', mat2str(caseResult.selectedLocal(:).'));
    fprintf('Selected global modes: %s\n', mat2str(caseResult.selectedGlobal(:).'));
    fprintf('Initial: T = %.6g, mu = %.6g, U = %.6g, P = %.6g, RJ error = %.6g\n', ...
        thermo.T(1), thermo.mu(1), thermo.U(1), thermo.P(1), thermo.RJError(1));
    fprintf('Final:   T = %.6g, mu = %.6g, U = %.6g, P = %.6g, RJ error = %.6g\n', ...
        thermo.T(end), thermo.mu(end), thermo.U(end), thermo.P(end), thermo.RJError(end));
    fprintf('Final bulk upper-band fraction = %.6g, leakage = %.6g\n', thermo.upperFraction(end), thermo.leakage(end));
    fprintf('Relative total-power drift = %.3e, relative bulk-band U drift = %.3e\n', ...
        thermo.relativeTotalPowerDrift, thermo.relativeBandEnergyDrift);
    fprintf('Expected T sign: %+d, sign OK = %d\n', caseResult.expectedTSign, caseResult.validation.temperatureSignOK);

    if thermo.RJError(end) >= cfg.rjErrorWarn
        fprintf('Warning: short-run RJ error is still large; treat this as diagnostics, not full Fig.2 thermalization.\n');
    end
end

function plot_validation_diagnostics(result)
    plot_spectrum_and_selected_modes(result);
    plot_physical_field_evolution(result);
    plot_modal_occupation(result);
    plot_thermodynamic_trajectories(result.positiveCase, result.negativeCase);
    plot_conservation_and_leakage(result.positiveCase, result.negativeCase);
    plot_rj_fits(result.positiveCase, result.negativeCase, result.band);
    plot_selected_eigenmode_profiles(result);
end

function plot_spectrum_and_selected_modes(result)
    modes = result.modes;
    band = result.band;
    pos = result.positiveCase;
    neg = result.negativeCase;

    figure('Name', 'Spectrum and initial selected modes', 'Color', 'w');
    tiledlayout(1, 2, 'TileSpacing', 'compact');

    nexttile;
    plot(1:modes.nModes, modes.epsilon/pi, 'ko', 'MarkerSize', 4, 'DisplayName', 'all modes'); hold on;
    plot(band.allUpperIdx, modes.epsilon(band.allUpperIdx)/pi, 'co', 'MarkerSize', 5, 'DisplayName', 'all upper');
    plot(band.idx, modes.epsilon(band.idx)/pi, 'bo', 'MarkerSize', 5, 'DisplayName', 'bulk upper');
    if ~isempty(band.edgeIdx)
        plot(band.edgeIdx, modes.epsilon(band.edgeIdx)/pi, 'ms', 'MarkerFaceColor', 'm', 'DisplayName', 'removed localized');
    end
    plot(pos.selectedGlobal, modes.epsilon(pos.selectedGlobal)/pi, 'ro', 'MarkerFaceColor', 'r', 'DisplayName', 'positive init');
    plot(neg.selectedGlobal, modes.epsilon(neg.selectedGlobal)/pi, 'go', 'MarkerFaceColor', 'g', 'DisplayName', 'negative init');
    xlabel('Floquet mode number');
    ylabel('\epsilon / \pi');
    title('Science2023.m-style Floquet spectrum');
    legend('Location', 'best');
    grid on;

    nexttile;
    plot(band.localIdx, band.energy/pi, 'b.-'); hold on;
    plot(pos.selectedLocal, band.energy(pos.selectedLocal)/pi, 'ro', 'MarkerFaceColor', 'r');
    plot(neg.selectedLocal, band.energy(neg.selectedLocal)/pi, 'go', 'MarkerFaceColor', 'g');
    yline(0, 'k:');
    xlabel('Bulk upper-band local mode');
    ylabel('Centered energy / \pi');
    title('Thermodynamic subspace');
    grid on;
end

function plot_physical_field_evolution(result)
    lat = result.lat;
    pos = result.positiveCase;
    neg = result.negativeCase;

    figure('Name', 'Physical field evolution from Science2023.m matrices', 'Color', 'w');
    tiledlayout(1, 2, 'TileSpacing', 'compact');
    plot_one_physical_field(lat.position, pos.sampleIdx, pos.fieldMean, 'Positive case');
    plot_one_physical_field(lat.position, neg.sampleIdx, neg.fieldMean, 'Negative case');
end

function plot_one_physical_field(position, sampleIdx, intensity, plotTitle)
    nexttile;
    imagesc(position, sampleIdx, intensity);
    xlabel('Position');
    ylabel('Roundtrip');
    title([plotTitle ': |u|^2 + |v|^2']);
    set(gca, 'YDir', 'normal');
    colorbar;
    colormap hot;
end

function plot_modal_occupation(result)
    band = result.band;
    pos = result.positiveCase;
    neg = result.negativeCase;

    figure('Name', 'Bulk upper-band modal occupation evolution', 'Color', 'w');
    tiledlayout(1, 2, 'TileSpacing', 'compact');

    nexttile;
    imagesc(band.localIdx, pos.sampleIdx, pos.occMean);
    set(gca, 'YDir', 'normal');
    xlabel('Bulk upper-band mode');
    ylabel('Roundtrip');
    title('Positive case occupation');
    colorbar;

    nexttile;
    imagesc(band.localIdx, neg.sampleIdx, neg.occMean);
    set(gca, 'YDir', 'normal');
    xlabel('Bulk upper-band mode');
    ylabel('Roundtrip');
    title('Negative case occupation');
    colorbar;
end

function plot_thermodynamic_trajectories(pos, neg)
    fields = ["T", "mu", "U", "S", "P", "RJError"];
    labels = ["T", "\mu", "U", "S", "P", "RJ error"];

    figure('Name', 'Thermodynamic trajectories', 'Color', 'w');
    tiledlayout(2, 3, 'TileSpacing', 'compact');
    for ii = 1:numel(fields)
        nexttile;
        plot(pos.sampleIdx, pos.thermo.(fields(ii)), 'r-', 'LineWidth', 1.2); hold on;
        plot(neg.sampleIdx, neg.thermo.(fields(ii)), 'g-', 'LineWidth', 1.2);
        xlabel('Roundtrip');
        ylabel(labels(ii));
        title(labels(ii));
        legend('positive init', 'negative init', 'Location', 'best');
        grid on;
    end
end

function plot_conservation_and_leakage(pos, neg)
    figure('Name', 'Conservation and leakage checks', 'Color', 'w');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    nexttile;
    plot(pos.sampleIdx, relative_drift(pos.thermo.totalPower), 'r-', 'LineWidth', 1.2); hold on;
    plot(neg.sampleIdx, relative_drift(neg.thermo.totalPower), 'g-', 'LineWidth', 1.2);
    xlabel('Roundtrip'); ylabel('Relative total P drift'); grid on;
    legend('positive init', 'negative init', 'Location', 'best');

    nexttile;
    plot(pos.sampleIdx, pos.thermo.upperFraction, 'r-', 'LineWidth', 1.2); hold on;
    plot(neg.sampleIdx, neg.thermo.upperFraction, 'g-', 'LineWidth', 1.2);
    xlabel('Roundtrip'); ylabel('Bulk upper-band power fraction'); grid on;

    nexttile;
    plot(pos.sampleIdx, pos.thermo.leakage, 'r-', 'LineWidth', 1.2); hold on;
    plot(neg.sampleIdx, neg.thermo.leakage, 'g-', 'LineWidth', 1.2);
    xlabel('Roundtrip'); ylabel('Out-of-subspace leakage'); grid on;

    nexttile;
    plot(pos.sampleIdx, relative_drift(pos.thermo.U), 'r-', 'LineWidth', 1.2); hold on;
    plot(neg.sampleIdx, relative_drift(neg.thermo.U), 'g-', 'LineWidth', 1.2);
    xlabel('Roundtrip'); ylabel('Relative bulk-band U drift'); grid on;
end

function plot_rj_fits(pos, neg, band)
    figure('Name', 'Initial and final RJ fits', 'Color', 'w');
    tiledlayout(2, 2, 'TileSpacing', 'compact');

    plot_single_rj_fit(band, pos.initialRJ, 'Positive initial');
    plot_single_rj_fit(band, pos.finalRJ, 'Positive final');
    plot_single_rj_fit(band, neg.initialRJ, 'Negative initial');
    plot_single_rj_fit(band, neg.finalRJ, 'Negative final');
end

function plot_single_rj_fit(band, fit, plotTitle)
    nexttile;
    errorbar(band.energy/pi, fit.occ, fit.occStd, 'ko', ...
        'MarkerSize', 4, 'LineWidth', 1.0, 'CapSize', 5); hold on;
    plot(band.energy/pi, fit.occRJ, 'r-', 'LineWidth', 1.3);
    xlabel('Centered bulk upper-band energy / \pi');
    ylabel('n_k');
    title(sprintf('%s: T=%.3g, \\mu=%.3g, err=%.3g', plotTitle, fit.T, fit.mu, fit.RJError));
    legend('ensemble mean \pm std', 'RJ fit', 'Location', 'best');
    grid on;
end

function plot_selected_eigenmode_profiles(result)
    lat = result.lat;
    modes = result.modes;
    pos = result.positiveCase;
    neg = result.negativeCase;

    figure('Name', 'Selected eigenmode profiles', 'Color', 'w');
    tiledlayout(1, 2, 'TileSpacing', 'compact');

    nexttile;
    hold on;
    for ii = 1:numel(pos.selectedGlobal)
        [uMode, vMode] = mode_to_original_uv(modes.V(:, pos.selectedGlobal(ii)), result.cfg.N);
        plot(lat.position, abs(uMode).^2 + abs(vMode).^2, 'Color', [0.85, 0.2, 0.2, 0.35]);
    end
    xlabel('Position'); ylabel('|u|^2 + |v|^2');
    title('Positive selected modes');
    grid on;

    nexttile;
    hold on;
    for ii = 1:numel(neg.selectedGlobal)
        [uMode, vMode] = mode_to_original_uv(modes.V(:, neg.selectedGlobal(ii)), result.cfg.N);
        plot(lat.position, abs(uMode).^2 + abs(vMode).^2, 'Color', [0.2, 0.55, 0.2, 0.35]);
    end
    xlabel('Position'); ylabel('|u|^2 + |v|^2');
    title('Negative selected modes');
    grid on;
end

function drift = relative_drift(x)
    x = x(:);
    drift = (x - x(1))/max(abs(x(1)), eps);
end
