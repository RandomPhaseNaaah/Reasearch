clear; clc; close all;

%% Short-propagation scan for visible negative-temperature RJ windows
% Goal: find experimentally shorter windows with zmax <= 100.  The scan is
% centered on N=18, with N=14 kept as a compact-array control.  Both the
% left-subspace mode count and right-subspace spread strategy are varied
% because short propagation makes the initial mode packing more important.

cfg.coupling = 1;
cfg.V_step = 4*pi;
cfg.P0 = 1.0;
cfg.Nr = 6;
cfg.steps_per_unit = 8;
cfg.eq_fraction = 0.35;
cfg.disorder_seed = 4;
cfg.phase_seed = 22;

N_values = [14, 18];
chi_values = [2.0, 2.5];
zmax_values = [60, 80, 100];
disorder_values = [0.25, 0.35, 0.45];
num_sel_L_values = [5, 6, 7, 8];

phi_limit = pi;
target_absTR_max = 3.0;
target_absTR_min = 0.08;
rows = [];
num_cases = 0;
for N = N_values
    num_cases = num_cases + numel(chi_values)*numel(zmax_values)*numel(disorder_values) ...
        *numel(num_sel_L_values)*numel(make_r_strategies(N));
end
fprintf('Scanning %d short-z cases with visible negative-T filter: %.3g <= |T_R| <= %.3g.\n', ...
    num_cases, target_absTR_min, target_absTR_max);

case_id = 0;
for N = N_values
    cfg.N = N;
    R_strategies = make_r_strategies(N);
    for num_sel_L = num_sel_L_values
        if num_sel_L > N
            continue
        end
        cfg.num_sel_L = num_sel_L;
        for chi = chi_values
            for zmax = zmax_values
                for disorder = disorder_values
                    for is = 1:numel(R_strategies)
                        case_id = case_id + 1;
                        cfg.chi = chi;
                        cfg.zmax = zmax;
                        cfg.disorder = disorder;
                        cfg.R_strategy = R_strategies(is);
                        out = run_case(cfg);
                        rows = [rows; out]; %#ok<AGROW>
                        fprintf(['%3d/%3d N=%2d mL=%2d chi=%.1f z=%3.0f dis=%.2f %-15s | ' ...
                            'mR=%2d err=(%.3f,%.3f) T=(%.3g,%.3g) contrastR=%.2f phi=%.2f\n'], ...
                            case_id, num_cases, N, num_sel_L, chi, zmax, disorder, ...
                            out.R_strategy, out.num_sel_R, out.errL, out.errR, ...
                            out.TL, out.TR, out.RJcontrastR, out.phiNL_peak_worst);
                    end
                end
            end
        end
    end
end

T = struct2table(rows);
T.phaseOK = T.phiNL_peak_worst < phi_limit;
T.signOK = T.TL > 0 & T.TR < 0;
T.visibleTR = abs(T.TR) >= target_absTR_min & abs(T.TR) <= target_absTR_max;
T.visibleShape = T.RJcontrastR >= 1.25;
T.relaxedOK = T.phaseOK & T.signOK & T.visibleTR & T.visibleShape ...
    & T.errL <= 0.25 & T.errR <= 0.35;
T.shortUsable = T.phaseOK & T.signOK & T.visibleTR & T.visibleShape ...
    & T.errL <= 0.35 & T.errR <= 0.45;
T.score = T.errL + T.errR + 0.10*T.phiNL_peak_worst + 0.20*T.UdriftL ...
    + 3*max(0, abs(T.TR)-target_absTR_max) + 10*(~T.phaseOK) ...
    + 10*(~T.signOK) + 5*(~T.visibleShape);
T = sortrows(T, 'score');
T_visible = T(T.phaseOK & T.signOK & T.visibleTR & T.visibleShape, :);
T_relaxed = T(T.relaxedOK, :);
T_short = T(T.shortUsable, :);

disp(' ');
disp('=== Best visible negative-T candidates with zmax <= 100 ===');
disp(T_visible(1:min(30,height(T_visible)), display_columns()));

disp(' ');
disp('=== Relaxed usable candidates: visible shape and errL<=0.25, errR<=0.35 ===');
if isempty(T_relaxed)
    disp('No relaxed visible-shape candidates found in this grid.');
else
    disp(T_relaxed(1:min(30,height(T_relaxed)), display_columns()));
end

disp(' ');
disp('=== Short usable candidates: visible shape and errL<=0.35, errR<=0.45 ===');
if isempty(T_short)
    disp('No short usable candidates found in this grid.');
else
    disp(T_short(1:min(30,height(T_short)), display_columns()));
end

figure('Name','Visible negative-temperature window','Position',[120 80 1150 780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;
scatter(abs(T.TR), T.errR, 55, T.RJcontrastR, 'filled'); hold on;
xline(target_absTR_max,'k:'); yline(0.35,'k:');
cb = colorbar; cb.Label.String = 'RJ contrast max/min';
xlabel('|T_R|'); ylabel('err_R'); title('Right RJ visibility versus error'); grid on;

nexttile;
gscatter(T.N, T.errR, T.R_strategy);
yline(0.35,'k:'); xlabel('N, with Ns = 2N+1'); ylabel('err_R');
title('Right error versus array half-size'); grid on;

nexttile;
scatter(T.errL, T.errR, 55, abs(T.TR), 'filled'); hold on;
xline(0.25,'k:'); yline(0.35,'k:');
cb = colorbar; cb.Label.String = '|T_R|';
xlabel('err_L'); ylabel('err_R'); title('Relaxed visible-RJ error window'); grid on;

nexttile;
scatter(T.phiNL_peak_worst, T.RJcontrastR, 55, T.errL+T.errR, 'filled'); hold on;
xline(pi,'k:'); yline(1.25,'k:');
cb = colorbar; cb.Label.String = 'err_L + err_R';
xlabel('worst max_n(d\phi_{NL,n}/dz)'); ylabel('right RJ contrast');
title('Experimental phase cost versus visible slope'); grid on;

save('scan_short_z100_N18_window_result.mat', 'cfg', 'T', 'T_visible', 'T_relaxed', 'T_short', ...
    'target_absTR_min', 'target_absTR_max');

function strategies = make_r_strategies(N)
    strategies = struct('name', {}, 'kind', {}, 'num_sel', {}, 'offset', {}, 'spread_span', {});
    m0 = max(5, round(0.30*N));
    m1 = max(6, round(0.40*N));
    m2 = max(7, round(0.48*N));
    span0 = max(m0 + 3, round(0.55*N));
    span1 = max(m1 + 4, round(0.70*N));
    span2 = max(m2 + 4, round(0.78*N));
    strategies(end+1) = struct('name',sprintf('block_o1_m%d',m0), 'kind','block', 'num_sel',m0, 'offset',1, 'spread_span',0);
    strategies(end+1) = struct('name',sprintf('block_o2_m%d',m0), 'kind','block', 'num_sel',m0, 'offset',2, 'spread_span',0);
    strategies(end+1) = struct('name',sprintf('spread_o1_m%d',m0), 'kind','spread', 'num_sel',m0, 'offset',1, 'spread_span',span0);
    strategies(end+1) = struct('name',sprintf('spread_o2_m%d',m0), 'kind','spread', 'num_sel',m0, 'offset',2, 'spread_span',span0);
    strategies(end+1) = struct('name',sprintf('spread_o2_m%d',m1), 'kind','spread', 'num_sel',m1, 'offset',2, 'spread_span',span1);
    strategies(end+1) = struct('name',sprintf('spread_o3_m%d',m1), 'kind','spread', 'num_sel',m1, 'offset',3, 'spread_span',span1);
    strategies(end+1) = struct('name',sprintf('spread_o2_m%d',m2), 'kind','spread', 'num_sel',m2, 'offset',2, 'spread_span',span2);
    strategies(end+1) = struct('name',sprintf('spread_o3_m%d',m2), 'kind','spread', 'num_sel',m2, 'offset',3, 'spread_span',span2);
end

function cols = display_columns()
    cols = {'N','Ns','chi','zmax','disorder','num_sel_L','num_sel_R','R_strategy','errL','errR','TL','TR', ...
        'RJcontrastR','phiNL_peak_worst','UdriftL','UdriftR','leakL','score'};
end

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

    idx_init_L = choose_modes_block(idxL, epsilon, 'positiveT', cfg.num_sel_L, 0);
    idx_init_R = choose_modes_strategy(idxR, epsilon, 'negativeT', cfg.R_strategy);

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
    phiNL_worst = zeros(cfg.Nr,1);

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
        phiNL_worst(ir) = max(phiNL_rate);
    end

    occL_eq = mean(occL_eq_all,2);
    occR_eq = mean(occR_eq_all,2);
    [TL,muL,RJ_L_eq] = rj_from_occupancy(epsilon(idxL), occL_eq);
    [TR,muR,RJ_R_eq] = rj_from_occupancy(epsilon(idxR), occR_eq);

    out = struct();
    out.N = cfg.N;
    out.Ns = 2*cfg.N + 1;
    out.chi = cfg.chi;
    out.zmax = cfg.zmax;
    out.disorder = cfg.disorder;
    out.num_sel_L = cfg.num_sel_L;
    out.num_sel_R = cfg.R_strategy.num_sel;
    out.R_strategy = string(cfg.R_strategy.name);
    out.errL = norm(occL_eq - RJ_L_eq)/max(norm(occL_eq),realmin);
    out.errR = norm(occR_eq - RJ_R_eq)/max(norm(occR_eq),realmin);
    out.TL = TL;
    out.TR = TR;
    out.muL = muL;
    out.muR = muR;
    out.RJcontrastR = max(RJ_R_eq)/max(min(RJ_R_eq), realmin);
    out.phiNL_peak_worst = max(phiNL_worst);
    out.UdriftL = mean(UdriftL);
    out.UdriftR = mean(UdriftR);
    out.leakL = mean(leakL);
    out.leakR = mean(leakR);
end

function idx = choose_modes_strategy(idx_sub, epsilon, mode_type, strategy)
    switch lower(strategy.kind)
        case 'block'
            idx = choose_modes_block(idx_sub, epsilon, mode_type, strategy.num_sel, strategy.offset);
        case 'spread'
            idx = choose_modes_spread(idx_sub, epsilon, mode_type, strategy.num_sel, strategy.offset, strategy.spread_span);
        otherwise
            error('Unsupported mode strategy');
    end
end

function idx = choose_modes_block(idx_sub, epsilon, mode_type, num_sel, offset)
    pool = sorted_pool(idx_sub, epsilon, mode_type);
    first = min(offset + 1, max(1, numel(pool)-num_sel+1));
    last = min(numel(pool), first + num_sel - 1);
    idx = pool(first:last);
end

function idx = choose_modes_spread(idx_sub, epsilon, mode_type, num_sel, offset, spread_span)
    pool = sorted_pool(idx_sub, epsilon, mode_type);
    first = min(offset + 1, numel(pool));
    last = min(numel(pool), first + spread_span - 1);
    segment = pool(first:last);
    if numel(segment) <= num_sel
        idx = segment;
    else
        pick = unique(round(linspace(1, numel(segment), num_sel)));
        idx = segment(pick);
    end
end

function pool = sorted_pool(idx_sub, epsilon, mode_type)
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
