clear; clc; close all;

%% Targeted test: does the right subspace need longer propagation at low chi?
% This script keeps the lattice, disorder, initial modes, and random-phase
% seed fixed while scanning chi and zmax.  The goal is to separate a true
% left/right asymmetry from a simple insufficient-mixing-time effect.

cfg.N = 14;
cfg.coupling = 1;
cfg.V_step = 4*pi;
cfg.disorder = 0.15;
cfg.disorder_seed = 4;
cfg.P0 = 1;
cfg.num_sel = 5;
cfg.R_offset = 4;
cfg.Nr = 20;
cfg.steps_per_unit = 12;
cfg.eq_fraction = 0.35;
cfg.phase_seed = 22;

chi_values = [0.5, 1, 2, 4, 6];
zmax_values = [20, 40, 60, 80, 120, 160, 220];

rows = [];
fprintf('Fixed parameters: V_step/pi=%.1f, disorder=%.2f, P0=%.2f, R_offset=%d, Nr=%d\n', ...
    cfg.V_step/pi, cfg.disorder, cfg.P0, cfg.R_offset, cfg.Nr);
fprintf('Testing whether right-subspace RJ error falls with zmax at low chi.\n\n');

for chi = chi_values
    for zmax = zmax_values
        cfg.chi = chi;
        cfg.zmax = zmax;
        out = run_case(cfg);
        rows = [rows; out]; %#ok<AGROW>
        fprintf(['chi=%4.1f zmax=%4.0f | errL=%6.3f errR=%6.3f ' ...
            'Srel=(%5.2f,%5.2f) phiNLmean=%6.3f phiNLworst=%6.3f T=(%7.3g,%7.3g)\n'], ...
            chi, zmax, out.errL, out.errR, out.SrelL, out.SrelR, ...
            out.phiNL_peak_mean, out.phiNL_peak_worst, out.TL, out.TR);
    end
end

T = struct2table(rows);
disp(' ');
disp('=== Low-chi mixing validation table ===');
disp(T(:, {'chi','zmax','errL','errR','errRatioRoverL','SrelL','SrelR', ...
    'phiNL_peak_mean','phiNL_peak_worst','UdriftL','UdriftR','leakL','leakR','TL','TR'}));

summ = groupsummary(T, 'chi', {'min','max'}, {'errL','errR','SrelL','SrelR'});
disp(' ');
disp('=== Per-chi summary: improvement over zmax scan ===');
disp(summ);

figure('Name','Low-chi right-subspace mixing test','Position',[120 80 1120 760]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
hold on;
for chi = chi_values
    idx = T.chi == chi;
    plot(T.zmax(idx), T.errL(idx), '-o', 'LineWidth', 1.3, 'DisplayName', sprintf('\\chi=%.1f L', chi));
    plot(T.zmax(idx), T.errR(idx), '--s', 'LineWidth', 1.3, 'DisplayName', sprintf('\\chi=%.1f R', chi));
end
yline(0.15, 'k:', 'RJ target');
xlabel('z_{max}'); ylabel('late-time RJ relative error');
title('RJ error versus propagation length');
legend('Location','eastoutside'); grid on;

nexttile;
hold on;
for chi = chi_values
    idx = T.chi == chi;
    plot(T.zmax(idx), T.errRatioRoverL(idx), '-o', 'LineWidth', 1.3, 'DisplayName', sprintf('\\chi=%.1f', chi));
end
yline(1, 'k:');
xlabel('z_{max}'); ylabel('err_R / err_L');
title('Right-side lag relative to left side');
legend('Location','best'); grid on;

nexttile;
hold on;
for chi = chi_values
    idx = T.chi == chi;
    plot(T.zmax(idx), T.SrelL(idx), '-o', 'LineWidth', 1.3, 'DisplayName', sprintf('\\chi=%.1f L', chi));
    plot(T.zmax(idx), T.SrelR(idx), '--s', 'LineWidth', 1.3, 'DisplayName', sprintf('\\chi=%.1f R', chi));
end
xlabel('z_{max}'); ylabel('S(z_{late}) / S_{equipartition}');
title('Modal entropy filling fraction');
legend('Location','eastoutside'); grid on;

nexttile;
hold on;
for chi = chi_values
    idx = T.chi == chi;
    plot(T.zmax(idx), T.phiNL_peak_worst(idx), '-o', 'LineWidth', 1.3, 'DisplayName', sprintf('\\chi=%.1f', chi));
end
xlabel('z_{max}'); ylabel('worst max_n(d\phi_{NL,n}/dz)');
title('Nonlinear phase-rate constraint');
legend('Location','best'); grid on;

save('validate_low_chi_mixing_result.mat', 'cfg', 'chi_values', 'zmax_values', 'T');

function out = run_case(cfg)
    rng(cfg.disorder_seed);
    N = cfg.N;
    Ns = 2*N + 1;
    left_sites = (1:floor(Ns/2)).';
    right_sites = (floor(Ns/2)+1:Ns).';

    phi = zeros(Ns,1);
    phi(right_sites) = cfg.V_step;
    if cfg.disorder > 0
        phi(left_sites) = phi(left_sites) + cfg.disorder*(2*rand(numel(left_sites),1)-1);
        phi(right_sites) = phi(right_sites) + cfg.disorder*(2*rand(numel(right_sites),1)-1);
    end

    H = diag(phi) + diag(cfg.coupling*ones(Ns-1,1),1) + diag(cfg.coupling*ones(Ns-1,1),-1);
    [Vec_raw,D] = eig(H);
    [epsilon, order] = sort(real(diag(D)), 'descend');
    Vec = Vec_raw(:,order);

    wL = sum(abs(Vec(left_sites,:)).^2,1).';
    wR = sum(abs(Vec(right_sites,:)).^2,1).';
    idxL = find(wL >= wR);
    idxR = find(wR > wL);

    idx_init_L = choose_modes_offset(idxL, epsilon, 'positiveT', cfg.num_sel, 0);
    idx_init_R = choose_modes_offset(idxR, epsilon, 'negativeT', cfg.num_sel, cfg.R_offset);

    Nz = round(cfg.zmax*cfg.steps_per_unit) + 1;
    z = linspace(0,cfg.zmax,Nz).';
    dz = z(2) - z(1);
    idx_eq = z >= (1-cfg.eq_fraction)*cfg.zmax;
    U_half = expm(1i*H*dz/2);

    ML = numel(idxL);
    MR = numel(idxR);
    occL_eq_all = zeros(ML, cfg.Nr);
    occR_eq_all = zeros(MR, cfg.Nr);
    leakL = zeros(cfg.Nr,1);
    leakR = zeros(cfg.Nr,1);
    UdriftL = zeros(cfg.Nr,1);
    UdriftR = zeros(cfg.Nr,1);
    phiNL_mean_each = zeros(cfg.Nr,1);
    phiNL_worst_each = zeros(cfg.Nr,1);

    rng(cfg.phase_seed);
    for ir = 1:cfg.Nr
        c0 = zeros(Ns,1);
        c0(idx_init_L) = sqrt(cfg.P0/numel(idx_init_L)).*exp(1i*2*pi*rand(numel(idx_init_L),1));
        c0(idx_init_R) = sqrt(cfg.P0/numel(idx_init_R)).*exp(1i*2*pi*rand(numel(idx_init_R),1));
        psi = Vec*c0;

        occL_z = zeros(nnz(idx_eq), ML);
        occR_z = zeros(nnz(idx_eq), MR);
        P_L = zeros(Nz,1);
        P_R = zeros(Nz,1);
        U_L = zeros(Nz,1);
        U_R = zeros(Nz,1);
        phiNL_rate = zeros(Nz,1);
        jj = 0;

        for iz = 1:Nz
            coeff = Vec'*psi;
            occ = abs(coeff).^2;
            P_L(iz) = sum(occ(idxL));
            P_R(iz) = sum(occ(idxR));
            U_L(iz) = -sum(epsilon(idxL).*occ(idxL));
            U_R(iz) = -sum(epsilon(idxR).*occ(idxR));
            phiNL_rate(iz) = cfg.chi*max(abs(psi).^2);
            if idx_eq(iz)
                jj = jj + 1;
                occL_z(jj,:) = occ(idxL).';
                occR_z(jj,:) = occ(idxR).';
            end
            if iz == Nz
                break
            end
            psi = U_half*psi;
            psi = exp(1i*cfg.chi*abs(psi).^2*dz).*psi;
            psi = U_half*psi;
        end

        occL_eq_all(:,ir) = mean(occL_z,1).';
        occR_eq_all(:,ir) = mean(occR_z,1).';
        leakL(ir) = max(abs(P_L-P_L(1)))/max(P_L(1),realmin);
        leakR(ir) = max(abs(P_R-P_R(1)))/max(P_R(1),realmin);
        UdriftL(ir) = max(abs(U_L-U_L(1)))/max(abs(U_L(1)),realmin);
        UdriftR(ir) = max(abs(U_R-U_R(1)))/max(abs(U_R(1)),realmin);
        phiNL_mean_each(ir) = max(movmean(phiNL_rate, max(1,round(0.02*Nz))));
        phiNL_worst_each(ir) = max(phiNL_rate);
    end

    occL_eq = mean(occL_eq_all,2);
    occR_eq = mean(occR_eq_all,2);
    [TL,muL,RJ_L_eq] = rj_from_occupancy(epsilon(idxL), occL_eq);
    [TR,muR,RJ_R_eq] = rj_from_occupancy(epsilon(idxR), occR_eq);

    out = struct();
    out.chi = cfg.chi;
    out.zmax = cfg.zmax;
    out.errL = norm(occL_eq - RJ_L_eq)/max(norm(occL_eq),realmin);
    out.errR = norm(occR_eq - RJ_R_eq)/max(norm(occR_eq),realmin);
    out.errRatioRoverL = out.errR/max(out.errL,realmin);
    out.SrelL = entropy_fraction(occL_eq);
    out.SrelR = entropy_fraction(occR_eq);
    out.phiNL_peak_mean = mean(phiNL_mean_each);
    out.phiNL_peak_worst = max(phiNL_worst_each);
    out.UdriftL = mean(UdriftL);
    out.UdriftR = mean(UdriftR);
    out.leakL = mean(leakL);
    out.leakR = mean(leakR);
    out.TL = TL;
    out.TR = TR;
    out.muL = muL;
    out.muR = muR;
end

function srel = entropy_fraction(occ)
    p = max(real(occ(:)), 0);
    p = p/max(sum(p), realmin);
    srel = -sum(p.*log(max(p, realmin)))/log(numel(p));
end

function idx = choose_modes_offset(idx_sub, epsilon, mode_type, num_sel, offset)
    idx_sub = idx_sub(:);
    [~,asc] = sort(epsilon(idx_sub),'ascend');
    idx_asc = idx_sub(asc);
    switch lower(mode_type)
        case 'positivet'
            pool = flipud(idx_asc);
        case 'negativet'
            pool = idx_asc;
        otherwise
            error('Unsupported mode type');
    end
    first = min(offset + 1, max(1, numel(pool)-num_sel+1));
    last = min(numel(pool), first + num_sel - 1);
    idx = pool(first:last);
end

function [T, mu, occ_RJ] = rj_from_occupancy(epsilon, occ)
    epsilon = real(epsilon(:));
    occ = max(real(occ(:)),0);
    P = sum(occ);
    U = -sum(epsilon.*occ);
    [T, mu, occ_RJ] = rj_from_UP(epsilon, U, P);
end

function [T, mu, occ_RJ] = rj_from_UP(epsilon, U, P)
    M = numel(epsilon);
    e_min = min(epsilon);
    e_max = max(epsilon);
    U_inf = -P*mean(epsilon);
    if abs(U-U_inf) < 1e-11*max(1,abs(U))
        T = Inf; mu = Inf; occ_RJ = P/M*ones(M,1); return
    end
    f_mu = @(mu_val) -((U - mu_val*P)/M)*sum(1./(epsilon + mu_val)) - P;
    scale = max([1, abs(e_min), abs(e_max), abs(U/P), e_max-e_min]);
    if U < U_inf
        g = @(x) f_mu(-e_max - x);
        x = find_root(g, scale);
        mu = -e_max - x;
    else
        g = @(x) f_mu(-e_min + x);
        x = find_root(g, scale);
        mu = -e_min + x;
    end
    T = (U - mu*P)/M;
    occ_RJ = -T./(epsilon + mu);
end

function x_root = find_root(g, scale)
    x_grid = scale*logspace(-13,13,900).';
    y = arrayfun(g, x_grid);
    valid = isfinite(y) & isreal(y);
    for j = 1:numel(x_grid)-1
        if valid(j) && valid(j+1) && y(j)*y(j+1) < 0
            x_root = fzero(g, [x_grid(j), x_grid(j+1)]);
            return
        end
    end
    error('No positive root found.');
end
