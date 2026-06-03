%SIMULATE_TIME_MESH_DISCRETE_DIFFRACTION Discrete diffraction in a time-domain mesh lattice.
% This script implements the passive two-fiber-loop mesh lattice:
%
%   u_n^(m+1) = [cos(beta) u_(n+1)^m + i sin(beta) v_(n+1)^m] exp(+i phi)
%   v_n^(m+1) = [cos(beta) v_(n-1)^m + i sin(beta) u_(n-1)^m] exp(-i phi)
%
% Here u and v are the short- and long-loop fields, m is the round trip,
% and n is the time-bin / synthetic-position index. With phi = 0 this is an
% empty time-synthetic lattice; a broad wave packet spreads by discrete
% diffraction because the Floquet band has finite curvature near Q0 = 0.

clear; clc; close all;

%% Parameters
cfg = struct();
cfg.M = 140;                  % number of stored round trips
cfg.N = 220;                  % synthetic positions n = -N:N
cfg.beta = pi/4;              % 50:50 coupler; change to tune coupling
cfg.phi = 0;                  % no phase gradient: empty lattice
cfg.inputMode = "gaussian";   % "gaussian" or "single_site"
cfg.Q0 = 0;                   % Bloch momentum / phase tilt
cfg.n0 = 12;                  % Gaussian width
cfg.nCenter = 0;              % input center position
cfg.band = "upper";           % "upper" or "lower" for gaussian input
cfg.useStaggeredSites = true; % populate one parity sublattice at m = 0
cfg.plotRange = 90;           % displayed position range
cfg.saveResult = true;

%% Run simulation
result = run_passive_time_mesh_diffraction(cfg);

if cfg.saveResult
    save('simulate_time_mesh_discrete_diffraction_result.mat', 'result', 'cfg');
end

%% Plot
plot_time_mesh_diffraction(result);

%% Local functions
function result = run_passive_time_mesh_diffraction(cfg)
    M = cfg.M;
    N = cfg.N;
    n = -N:N;
    nSites = numel(n);

    u = zeros(M, nSites);
    v = zeros(M, nSites);

    [u(1,:), v(1,:)] = make_initial_state(n, cfg);

    for m = 2:M
        uPrev = u(m-1,:);
        vPrev = v(m-1,:);

        % Values at n+1 and n-1. Missing values at the numerical boundary
        % are left as zero, corresponding to a large open simulation window.
        uPlus = [uPrev(2:end), 0];
        vPlus = [vPrev(2:end), 0];
        uMinus = [0, uPrev(1:end-1)];
        vMinus = [0, vPrev(1:end-1)];

        u(m,:) = (cos(cfg.beta).*uPlus + 1i*sin(cfg.beta).*vPlus) .* exp(1i*cfg.phi);
        v(m,:) = (cos(cfg.beta).*vMinus + 1i*sin(cfg.beta).*uMinus) .* exp(-1i*cfg.phi);
    end

    intensityU = abs(u).^2;
    intensityV = abs(v).^2;
    intensity = intensityU + intensityV;
    power = sum(intensity, 2);
    center = sum(intensity .* n, 2) ./ max(power, eps);
    width = sqrt(sum(intensity .* (n - center).^2, 2) ./ max(power, eps));

    result = struct();
    result.cfg = cfg;
    result.n = n;
    result.m = (0:M-1).';
    result.u = u;
    result.v = v;
    result.intensityU = intensityU;
    result.intensityV = intensityV;
    result.intensity = intensity;
    result.power = power;
    result.center = center;
    result.width = width;
end

function [u0, v0] = make_initial_state(n, cfg)
    switch lower(string(cfg.inputMode))
        case "single_site"
            u0 = zeros(size(n));
            v0 = zeros(size(n));
            [~, idx0] = min(abs(n - cfg.nCenter));
            v0(idx0) = 1;

        case "gaussian"
            envelope = exp(-((n - cfg.nCenter).^2) ./ (cfg.n0^2)) ...
                .* exp(1i*cfg.Q0.*(n - cfg.nCenter));
            if cfg.useStaggeredSites
                envelope(mod(n - cfg.nCenter, 2) ~= 0) = 0;
            end
            [U, V] = mesh_band_eigenvector(cfg.beta, cfg.Q0, cfg.band);
            u0 = U .* envelope;
            v0 = V .* envelope;

        otherwise
            error('Unknown cfg.inputMode: %s', cfg.inputMode);
    end

    norm0 = sqrt(sum(abs(u0).^2 + abs(v0).^2));
    if norm0 == 0
        error('Initial state has zero norm.');
    end
    u0 = u0 ./ norm0;
    v0 = v0 ./ norm0;
end

function [U, V] = mesh_band_eigenvector(beta, Q0, band)
    lambda = asinh(cot(beta)*sin(Q0));

    switch lower(string(band))
        case "upper"
            U = 1/sqrt(1 + exp(-2*lambda));
            V = U*exp(-lambda)*exp(-1i*Q0);

        case "lower"
            U = 1/sqrt(1 + exp(2*lambda));
            V = -U*exp(lambda)*exp(-1i*Q0);

        otherwise
            error('Unknown band: %s', band);
    end
end

function plot_time_mesh_diffraction(result)
    cfg = result.cfg;
    n = result.n;
    m = result.m;
    displayMask = abs(n) <= cfg.plotRange;

    figure('Name','Time-domain mesh lattice: discrete diffraction', ...
        'Position',[120 80 1200 760]);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

    nexttile;
    imagesc(n(displayMask), m, result.intensity(:,displayMask));
    set(gca,'YDir','normal');
    xlabel('synthetic position n');
    ylabel('round trip m');
    title('|u|^2 + |v|^2');
    colormap hot;
    colorbar;

    nexttile;
    imagesc(n(displayMask), m, result.intensityU(:,displayMask));
    set(gca,'YDir','normal');
    xlabel('synthetic position n');
    ylabel('round trip m');
    title('short loop |u|^2');
    colormap hot;
    colorbar;

    nexttile;
    imagesc(n(displayMask), m, result.intensityV(:,displayMask));
    set(gca,'YDir','normal');
    xlabel('synthetic position n');
    ylabel('round trip m');
    title('long loop |v|^2');
    colormap hot;
    colorbar;

    nexttile;
    plot(m, result.width, 'LineWidth', 1.5);
    xlabel('round trip m');
    ylabel('rms width');
    title('discrete diffraction broadening');
    grid on;

    figure('Name','Power conservation check','Position',[160 120 740 360]);
    plot(m, result.power, 'LineWidth', 1.5);
    xlabel('round trip m');
    ylabel('total power');
    title('Power should remain near 1 before boundary leakage');
    grid on;
end
