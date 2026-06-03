%% Science 2023 Fig.2 upper-band thermalization in a time-synthetic mesh
% Single-file version.  The optical field is propagated by pointwise
% one-roundtrip equations.  The two-roundtrip Floquet map is used only for
% linear mode calculation and stroboscopic thermodynamic diagnostics.
%
% Main reference: Marques Muniz et al., Science 379, 1019 (2023),
% Fig. 2 and Supplementary Eqs. (3)-(4), (13)-(18), and Note XVI.

clear; clc;
rng(31);

%% Configuration

cfg = struct();
cfg.N = 20;                 % N+1=21 synthetic positions; 2N+2=42 Floquet modes.
cfg.C = 0.30;               % Fig.2 open-band coupler splitting ratio C=t^2.
cfg.phi0 = 0.25*pi;         % Fig.2 open-band phase modulation.
cfg.chi = 0.10;             % Effective Kerr phase coefficient for simulations.
cfg.P0 = 100;               % Normalized optical power, as in Fig.2.
cfg.nExcited = 10;          % Ten modes are initially populated in one band.
cfg.nPeriods = 125;         % 125 two-roundtrip periods = 250 roundtrips.
cfg.storeFieldEvery = 10;   % Store site intensities every this many roundtrips.
cfg.makePlots = true;

%% Build finite mesh lattice, linear modes, and upper-band subspace

lat = build_mesh_from_science2023_sm(cfg);
modes = calc_modes(lat);
band = select_upper_band(modes);

assert(numel(band.idx) == 21, 'Expected 21 upper-band modes for cfg.N=20.');

%% Fig.2-like initial states: one upper band, two independent cases

[psiPositive0, initPositive] = init_band_window_state(modes, band, cfg.P0, 'low-energy', cfg.nExcited, 101);
[psiNegative0, initNegative] = init_band_window_state(modes, band, cfg.P0, 'high-energy', cfg.nExcited, 202);

%% Isolated propagation and upper-band thermodynamic diagnostics

result = run_fig2_band_thermalization_cases(lat, modes, band, psiPositive0, psiNegative0, cfg);
result.lat = lat;
result.modes = modes;
result.band = band;
result.initPositive = initPositive;
result.initNegative = initNegative;

fprintf('\n=== Science 2023 Fig.2 upper-band reproduction summary ===\n');
fprintf('Upper-band modes: %d of %d total modes. Band width = %.6g*pi.\n', ...
    numel(band.idx), modes.M, (max(band.E)-min(band.E))/pi);
fprintf('Positive case: initial T=%.6g, final T=%.6g, final RJ err=%.6g, final leakage=%.3e\n', ...
    result.positiveCase.T(1), result.positiveCase.T(end), ...
    result.positiveCase.RJ_error(end), result.positiveCase.leakage(end));
fprintf('Negative case: initial T=%.6g, final T=%.6g, final RJ err=%.6g, final leakage=%.3e\n', ...
    result.negativeCase.T(1), result.negativeCase.T(end), ...
    result.negativeCase.RJ_error(end), result.negativeCase.leakage(end));
fprintf('Positive case drifts: total P %.3e, upper-band U %.3e\n', ...
    result.positiveCase.relTotalPDrift, result.positiveCase.relBandUDrift);
fprintf('Negative case drifts: total P %.3e, upper-band U %.3e\n', ...
    result.negativeCase.relTotalPDrift, result.negativeCase.relBandUDrift);

save('mesh_isolated_thermalization_singlefile_result.mat', 'cfg', 'lat', 'modes', 'band', 'result');

if cfg.makePlots
    plot_waveguide_style_band_diagnostics(result);
end

%% Local functions: Science 2023 mesh construction and pointwise evolution

function lat = build_mesh_from_science2023_sm(cfg)
    N = getfield_with_default(cfg, 'N', 20);
    if mod(N,2) ~= 0
        error('Science 2023 finite-lattice convention expects even cfg.N.');
    end
    nSites = N + 1;
    C = getfield_with_default(cfg, 'C', 0.30);
    phi0 = getfield_with_default(cfg, 'phi0', 0.25*pi);

    t = sqrt(C)*ones(nSites,1);
    r = sqrt(max(0, 1-C))*ones(nSites,1);
    t([1,end]) = 0;
    r([1,end]) = 1;

    dim = 2*nSites;
    U = zeros(dim, dim);
    for j = 1:dim
        e = zeros(dim,1);
        e(j) = 1;
        U(:,j) = science2023_two_roundtrip_step(e, t, r, phi0, 0);
    end

    lat = struct();
    lat.name = 'science2023_sm';
    lat.U = U;
    lat.N = N;
    lat.nSites = nSites;
    lat.dim = dim;
    lat.positions = (-N/2:N/2).';
    lat.C = C;
    lat.phi0 = phi0;
    lat.t = t;
    lat.r = r;
    lat.stateOrder = '[v(-N/2:N/2); u(-N/2:N/2)]';
    lat.boundary = 'reflective: t(edge)=0, r(edge)=1';
end

function psi2 = science2023_two_roundtrip_step(psi0, t, r, phi0, chi)
    psi1 = science2023_one_roundtrip_step(psi0, t, r, +phi0/2, -phi0/2, chi);
    psi2 = science2023_one_roundtrip_step(psi1, t, r, -phi0/2, +phi0/2, chi);
end

function psiNext = science2023_one_roundtrip_step(psi, t, r, phiU, phiV, chi)
    nSites = numel(t);
    v = psi(1:nSites);
    u = psi((nSites+1):end);

    mixedU = t(:).*u + 1i*r(:).*v;
    mixedV = t(:).*v + 1i*r(:).*u;
    mixedU = mixedU .* exp(1i*chi*abs(mixedU).^2) * exp(1i*phiU);
    mixedV = mixedV .* exp(1i*chi*abs(mixedV).^2) * exp(1i*phiV);

    vNext = zeros(nSites,1);
    uNext = zeros(nSites,1);
    uNext(2:end) = mixedU(1:end-1);
    vNext(1:end-1) = mixedV(2:end);
    uNext(1) = mixedV(1);
    vNext(end) = mixedU(end);

    psiNext = [vNext; uNext];
end

%% Local functions: modes, band selection, and Rayleigh-Jeans thermodynamics

function modes = calc_modes(lat)
    U = full(lat.U);
    [V,Tschur] = schur(U, 'complex');
    lambda = diag(Tschur);
    epsilon = wrapToPiLocal(-angle(lambda));
    [epsilon, order] = sort(real(epsilon), 'ascend');
    lambda = lambda(order);
    V = V(:,order);

    for k = 1:size(V,2)
        nk = norm(V(:,k));
        if nk > 0
            V(:,k) = V(:,k)/nk;
        end
    end

    modes = struct();
    modes.V = V;
    modes.lambda = lambda;
    modes.epsilon = epsilon;
    modes.M = numel(epsilon);
    modes.gramErr = norm(V'*V - eye(size(V,2)), 'fro')/max(1,size(V,2));
    modes.unitaryErr = norm(U'*U - eye(size(U,1)), 'fro')/max(1,size(U,1));
    modes.branch = 'epsilon=wrapToPi(-angle(lambda)); upper band centered separately';
end

function band = select_upper_band(modes)
    Mband = modes.M/2;
    if abs(Mband - round(Mband)) > 0
        error('Expected an even total number of Floquet modes.');
    end
    Mband = round(Mband);
    idx = (Mband+1:modes.M).';
    epsBand = modes.epsilon(idx);

    band = struct();
    band.name = 'upper';
    band.idx = idx;
    band.localMode = (1:Mband).';
    band.epsilonRaw = epsBand(:);
    band.energyZero = mean(epsBand);
    band.E = epsBand(:) - band.energyZero;
    band.M = Mband;
    band.fullModeCount = modes.M;
end

function [T, mu, occRJ, info] = solve_RJ_mesh(E, P, U)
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

function [psi, initInfo] = init_band_window_state(modes, band, P, branch, nExcited, seed)
    if nargin >= 6 && ~isempty(seed)
        rng(seed);
    end
    nExcited = max(1, min(band.M, nExcited));

    switch lower(branch)
        case 'low-energy'
            selectedLocal = (1:nExcited).';
        case 'high-energy'
            selectedLocal = (band.M-nExcited+1:band.M).';
        otherwise
            error('branch must be ''low-energy'' or ''high-energy''.');
    end

    selectedGlobal = band.idx(selectedLocal);
    c = zeros(modes.M,1);
    c(selectedGlobal) = sqrt(P/nExcited) .* exp(1i*2*pi*rand(nExcited,1));
    psi = modes.V*c;
    psi = psi*sqrt(P/sum(abs(psi).^2));

    initInfo = struct();
    initInfo.branch = branch;
    initInfo.selectedLocalModes = selectedLocal;
    initInfo.selectedGlobalModes = selectedGlobal;
    initInfo.selectedE = band.E(selectedLocal);
end

function obs = calc_band_observables(psi, lat, modes, band, chi)
    cFull = modes.V' * psi(:);
    occFull = max(real(abs(cFull).^2), 0);
    occBand = occFull(band.idx);
    totalP = sum(abs(psi(:)).^2);
    modalTotalP = sum(occFull);
    P = sum(occBand);
    U = sum(band.E(:).*occBand);
    [T, mu, occRJ, rjInfo] = solve_RJ_mesh(band.E, P, U);

    obs = struct();
    obs.totalP = totalP;
    obs.modalTotalP = modalTotalP;
    obs.P = P;
    obs.bandPowerFraction = P/max(totalP, realmin);
    obs.leakage = max(0, 1 - obs.bandPowerFraction);
    obs.U = U;
    obs.H_L_band = U;
    obs.H_NL = 0.5*chi*sum(abs(psi(:)).^4);
    obs.H_tot_proxy = obs.H_L_band + obs.H_NL;
    obs.T = T;
    obs.mu = mu;
    obs.S = sum(log(max(occBand, realmin)));
    obs.occ = occBand;
    obs.occRJ = occRJ;
    obs.occFull = occFull;
    obs.RJ_error = norm(occBand - occRJ)/max(norm(occBand), realmin);
    obs.branch = rjInfo.branch;
    obs.u = U/max(P, realmin);
    obs.meanE = mean(band.E);
    obs.siteIntensity = site_intensity(psi, lat);
end

%% Local functions: isolated Fig.2-like propagation and monitoring

function result = run_fig2_band_thermalization_cases(lat, modes, band, psiPositive0, psiNegative0, cfg)
    chi = getfield_with_default(cfg, 'chi', 0.1);
    nPeriods = getfield_with_default(cfg, 'nPeriods', 125);
    storeFieldEvery = getfield_with_default(cfg, 'storeFieldEvery', 10);

    positiveCase = run_one_fig2_case(lat, modes, band, psiPositive0, chi, nPeriods, storeFieldEvery);
    negativeCase = run_one_fig2_case(lat, modes, band, psiNegative0, chi, nPeriods, storeFieldEvery);

    result = struct();
    result.positiveCase = positiveCase;
    result.negativeCase = negativeCase;
    result.notes = ['Single upper-band thermodynamics. Field propagation uses pointwise one-roundtrip ' ...
        'equations; mode projection and RJ diagnostics are evaluated every two roundtrips.'];
end

function out = run_one_fig2_case(lat, modes, band, psi0, chi, nPeriods, storeFieldEvery)
    psi = psi0(:);
    out = init_case_arrays(nPeriods + 1, band.M);
    field = init_field_store(lat, nPeriods, storeFieldEvery);

    out = store_case_obs(out, 1, 0, psi, lat, modes, band, chi);
    field = maybe_store_field(field, 0, psi, lat);

    for p = 1:nPeriods
        psi = science2023_one_roundtrip_step(psi, lat.t, lat.r, +lat.phi0/2, -lat.phi0/2, chi);
        field = maybe_store_field(field, 2*p-1, psi, lat);
        psi = science2023_one_roundtrip_step(psi, lat.t, lat.r, -lat.phi0/2, +lat.phi0/2, chi);
        field = maybe_store_field(field, 2*p, psi, lat);
        out = store_case_obs(out, p+1, 2*p, psi, lat, modes, band, chi);
    end

    out.roundtrip = out.m;
    out.field = field;
    out.relTotalPDrift = relative_drift(out.totalP);
    out.relBandUDrift = relative_drift(out.U);
end

function out = init_case_arrays(n, Mband)
    names = {'m','totalP','modalTotalP','P','bandPowerFraction','leakage','U', ...
        'H_L_band','H_NL','H_tot_proxy','T','mu','S','u','RJ_error'};
    for k = 1:numel(names)
        out.(names{k}) = NaN(n,1);
    end
    out.branch = strings(n,1);
    out.occ = NaN(Mband,n);
    out.occRJ = NaN(Mband,n);
end

function out = store_case_obs(out, idx, m, psi, lat, modes, band, chi)
    now = calc_band_observables(psi, lat, modes, band, chi);
    fields = {'totalP','modalTotalP','P','bandPowerFraction','leakage','U', ...
        'H_L_band','H_NL','H_tot_proxy','T','mu','S','u','RJ_error'};
    out.m(idx) = m;
    for k = 1:numel(fields)
        out.(fields{k})(idx) = now.(fields{k});
    end
    out.branch(idx) = string(now.branch);
    out.occ(:,idx) = now.occ;
    out.occRJ(:,idx) = now.occRJ;
end

function field = init_field_store(lat, nPeriods, storeEvery)
    if storeEvery <= 0
        field = struct('enabled', false);
        return
    end
    maxRoundtrip = 2*nPeriods;
    keep = 0:storeEvery:maxRoundtrip;
    field = struct();
    field.enabled = true;
    field.keepRoundtrip = keep(:);
    field.next = 1;
    field.roundtrip = NaN(numel(keep),1);
    field.intensity = NaN(lat.nSites, numel(keep));
end

function field = maybe_store_field(field, m, psi, lat)
    if ~field.enabled || field.next > numel(field.keepRoundtrip)
        return
    end
    if m ~= field.keepRoundtrip(field.next)
        return
    end
    field.roundtrip(field.next) = m;
    field.intensity(:,field.next) = site_intensity(psi, lat);
    field.next = field.next + 1;
end

function I = site_intensity(psi, lat)
    v = psi(1:lat.nSites);
    u = psi((lat.nSites+1):end);
    I = abs(v).^2 + abs(u).^2;
end

%% Local functions: waveguide-style diagnostic plots

function plot_waveguide_style_band_diagnostics(result)
    pc = result.positiveCase;
    nc = result.negativeCase;
    band = result.band;
    modes = result.modes;
    lat = result.lat;

    figure('Name','Thermodynamic trajectories','Position',[100 70 1180 760]);
    tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
    plot_pair(pc.m, pc.T, nc.m, nc.T, 'T', 'RJ temperature trajectory');
    yline(0,'k:');
    plot_pair(pc.m, pc.mu, nc.m, nc.mu, '\mu', 'Chemical potential trajectory');
    plot_pair(pc.m, pc.U, nc.m, nc.U, 'U', 'Upper-band internal energy');
    plot_pair(pc.m, pc.S, nc.m, nc.S, 'S', 'Entropy proxy');
    plot_pair(pc.m, pc.H_NL, nc.m, nc.H_NL, 'H_{NL}', 'Nonlinear Hamiltonian proxy');
    plot_pair(pc.m, pc.H_tot_proxy, nc.m, nc.H_tot_proxy, 'H_{tot}', 'Band Hamiltonian proxy');

    figure('Name','RJ error evolution','Position',[130 100 980 420]);
    semilogy(pc.m, pc.RJ_error, 'LineWidth', 1.5); hold on;
    semilogy(nc.m, nc.RJ_error, 'LineWidth', 1.5);
    xlabel('roundtrip m'); ylabel('relative RJ error');
    title(sprintf('RJ error: final positive %.3g, negative %.3g', pc.RJ_error(end), nc.RJ_error(end)));
    legend('positive case','negative case','Location','best'); grid on;

    figure('Name','Conservation and leakage','Position',[150 120 1180 620]);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    plot_pair(pc.m, (pc.totalP-pc.totalP(1))/pc.totalP(1), nc.m, (nc.totalP-nc.totalP(1))/nc.totalP(1), ...
        '\DeltaP_{total}/P_0', 'Total power drift');
    plot_pair(pc.m, pc.bandPowerFraction, nc.m, nc.bandPowerFraction, 'P_{UB}/P_{total}', 'Upper-band power fraction');
    plot_pair(pc.m, pc.leakage, nc.m, nc.leakage, 'leakage', 'Out-of-upper-band leakage');
    plot_pair(pc.m, (pc.U-pc.U(1))/max(abs(pc.U(1)),realmin), nc.m, (nc.U-nc.U(1))/max(abs(nc.U(1)),realmin), ...
        '\DeltaU_{UB}/U_0', 'Upper-band U drift');

    figure('Name','Modal occupation evolution','Position',[170 140 1120 470]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    imagesc(pc.m, band.localMode, pc.occ);
    set(gca,'YDir','normal'); xlabel('roundtrip m'); ylabel('upper-band local mode');
    title('Positive case n_k(m)'); colorbar;
    nexttile;
    imagesc(nc.m, band.localMode, nc.occ);
    set(gca,'YDir','normal'); xlabel('roundtrip m'); ylabel('upper-band local mode');
    title('Negative case n_k(m)'); colorbar;

    figure('Name','Initial and final RJ fits','Position',[190 160 1200 760]);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    plot_occ_panel(band.E, pc.occ(:,1), pc.occRJ(:,1), pc.T(1), pc.mu(1), 'Positive initial');
    plot_occ_panel(band.E, pc.occ(:,end), pc.occRJ(:,end), pc.T(end), pc.mu(end), 'Positive final');
    plot_occ_panel(band.E, nc.occ(:,1), nc.occRJ(:,1), nc.T(1), nc.mu(1), 'Negative initial');
    plot_occ_panel(band.E, nc.occ(:,end), nc.occRJ(:,end), nc.T(end), nc.mu(end), 'Negative final');

    figure('Name','Initial selected modes and eigenmode profiles','Position',[210 180 1200 720]);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    plot(band.localMode, band.E/pi, 'k.-', 'LineWidth', 1.1); hold on;
    scatter(result.initPositive.selectedLocalModes, band.E(result.initPositive.selectedLocalModes)/pi, 60, 'b', 'filled');
    scatter(result.initNegative.selectedLocalModes, band.E(result.initNegative.selectedLocalModes)/pi, 60, 'r', 'filled');
    yline(0,'k:'); xlabel('upper-band local mode'); ylabel('centered \epsilon/\pi');
    title('Upper-band spectrum and selected modes');
    legend('upper band','positive selected','negative selected','Location','best'); grid on;
    plot_selected_mode_sum(lat, modes, result.initPositive.selectedGlobalModes, 'Positive case selected-mode site intensity');
    plot_selected_mode_sum(lat, modes, result.initNegative.selectedGlobalModes, 'Negative case selected-mode site intensity');
    nexttile;
    bar(band.localMode, pc.occ(:,1), 0.7, 'FaceColor',[0.2 0.35 0.85], 'FaceAlpha',0.65); hold on;
    bar(band.localMode, nc.occ(:,1), 0.45, 'FaceColor',[0.85 0.25 0.20], 'FaceAlpha',0.65);
    xlabel('upper-band local mode'); ylabel('n_k'); title('Initial upper-band occupations');
    legend('positive initial','negative initial','Location','best'); grid on;

    figure('Name','Real-space field evolution','Position',[230 200 1120 470]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    plot_field_panel(pc.field, lat, 'Positive case |u_n|^2+|v_n|^2');
    plot_field_panel(nc.field, lat, 'Negative case |u_n|^2+|v_n|^2');
end

function plot_pair(x1, y1, x2, y2, yLabelText, panelTitle)
    nexttile;
    plot(x1, y1, 'LineWidth', 1.5); hold on;
    plot(x2, y2, 'LineWidth', 1.5);
    xlabel('roundtrip m'); ylabel(yLabelText); title(panelTitle);
    legend('positive case','negative case','Location','best'); grid on;
end

function plot_occ_panel(E, occ, occRJ, T, mu, panelTitle)
    nexttile;
    [Es, idx] = sort(E);
    stem(Es/pi, occ(idx), 'filled', 'MarkerSize', 3, 'LineWidth', 0.8); hold on;
    plot(Es/pi, occRJ(idx), 'r-', 'LineWidth', 1.8);
    xlabel('centered \epsilon/\pi'); ylabel('n_k');
    title(sprintf('%s: T=%.3g, \\mu=%.3g', panelTitle, T, mu));
    legend('modal projection','RJ from band P,U','Location','best'); grid on;
end

function plot_selected_mode_sum(lat, modes, selectedGlobalModes, panelTitle)
    nexttile;
    Isum = zeros(lat.nSites,1);
    for j = 1:numel(selectedGlobalModes)
        Isum = Isum + mode_site_intensity(modes.V(:,selectedGlobalModes(j)), lat);
    end
    bar(lat.positions, Isum, 0.9);
    xlabel('synthetic site n'); ylabel('summed intensity');
    title(panelTitle); grid on;
end

function plot_field_panel(field, lat, panelTitle)
    nexttile;
    if ~field.enabled
        title([panelTitle ' (not stored)']);
        return
    end
    imagesc(field.roundtrip, lat.positions, field.intensity);
    set(gca,'YDir','normal'); xlabel('roundtrip m'); ylabel('synthetic site n');
    title(panelTitle); colorbar;
end

function I = mode_site_intensity(phi, lat)
    v = phi(1:lat.nSites);
    u = phi((lat.nSites+1):end);
    I = abs(v).^2 + abs(u).^2;
end

%% Local functions: utilities

function value = getfield_with_default(s, name, defaultValue)
    if isfield(s, name)
        value = s.(name);
    else
        value = defaultValue;
    end
end

function y = wrapToPiLocal(x)
    y = mod(x + pi, 2*pi) - pi;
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

function d = relative_drift(x)
    d = max(abs(x - x(1)))/max(abs(x(1)), realmin);
end
