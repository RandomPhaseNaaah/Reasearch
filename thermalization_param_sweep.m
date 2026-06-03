clear; clc;

% Fast diagnostic sweep for optical RJ thermalization in two isolated
% subspaces of a 1-D DNLS waveguide array.
rng(11);

cfg.N = 14;
cfg.coupling = 1;
cfg.P_L0 = 4;
cfg.P_R0 = 4;
cfg.num_sel = 5;
cfg.R_offset = 0;
cfg.Nr = 10;
cfg.steps_per_unit = 12;
cfg.eq_fraction = 0.35;

P0_values = [1.5, 2.5, 4.0];
V_steps = [3*pi, 4*pi];
chis = [0.5, 1.0, 1.5];
zmaxs = [120, 200, 280];
disorders = [0.15, 0.35];
R_offsets = [0, 2, 4, 6];

rows = [];
fprintf('Running %d cases...\n', numel(P0_values)*numel(V_steps)*numel(chis)*numel(zmaxs)*numel(disorders)*numel(R_offsets));
for P0 = P0_values
    cfg.P_L0 = P0;
    cfg.P_R0 = P0;
    for V_step = V_steps
        for chi = chis
            for zmax = zmaxs
                for disorder = disorders
                    for R_offset = R_offsets
                        cfg.V_step = V_step;
                        cfg.chi = chi;
                        cfg.zmax = zmax;
                        cfg.disorder = disorder;
                        cfg.R_offset = R_offset;
                        result = run_case(cfg);
                        rows = [rows; result]; %#ok<AGROW>
                        fprintf(['P=%3.1f V/pi=%4.1f chi=%4.2f z=%4.0f dis=%4.2f Roff=%2d | ' ...
                            'errL=%6.3f errR=%6.3f Udrift=(%5.2f,%5.2f) T=(%7.3g,%7.3g)\n'], ...
                            P0, V_step/pi, chi, zmax, disorder, R_offset, result.errL, result.errR, ...
                            result.UdriftL, result.UdriftR, result.TL, result.TR);
                    end
                end
            end
        end
    end
end

T = struct2table(rows);
T.signPenalty = 10*(T.TL <= 0) + 10*(T.TR >= 0);
T.score = T.errL + T.errR + 20*(T.leakL + T.leakR) ...
    + 0.5*(T.UdriftL + T.UdriftR) + 10*T.dH + T.signPenalty;
T = sortrows(T, 'score');
disp(' ');
disp('Best cases by score = errL+errR+20*leak+0.5*Udrift+10*dH+signPenalty:');
disp(T(1:min(12,height(T)), {'VstepOverPi','chi','zmax','disorder','R_offset', ...
    'P0','TL_initial','muL_initial','TR_initial','muR_initial', ...
    'TL','muL','TR','muR','errL_initial','errR_initial','errL','errR', ...
    'leakL','leakR','UdriftL','UdriftR','dH','signPenalty','score'}));

function out = run_case(cfg)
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

    idx_init_L = choose_modes(idxL, epsilon, 'positiveT', cfg.num_sel);
    idx_init_R = choose_modes_offset(idxR, epsilon, 'negativeT', cfg.num_sel, cfg.R_offset);

    occ0 = zeros(Ns,1);
    occ0(idx_init_L) = cfg.P_L0/numel(idx_init_L);
    occ0(idx_init_R) = cfg.P_R0/numel(idx_init_R);
    [TL0,muL0,RJ_L0] = rj_from_occupancy(epsilon(idxL), occ0(idxL));
    [TR0,muR0,RJ_R0] = rj_from_occupancy(epsilon(idxR), occ0(idxR));

    Nz = round(cfg.zmax*cfg.steps_per_unit) + 1;
    z = linspace(0,cfg.zmax,Nz).';
    dz = z(2) - z(1);
    idx_eq = z >= (1-cfg.eq_fraction)*cfg.zmax;
    U_half = expm(1i*H*dz/2);

    occL_eq_all = zeros(numel(idxL), cfg.Nr);
    occR_eq_all = zeros(numel(idxR), cfg.Nr);
    leakL = zeros(cfg.Nr,1);
    leakR = zeros(cfg.Nr,1);
    UdriftL_each = zeros(cfg.Nr,1);
    UdriftR_each = zeros(cfg.Nr,1);
    dH = zeros(cfg.Nr,1);

    for ir = 1:cfg.Nr
        c0 = zeros(Ns,1);
        c0(idx_init_L) = sqrt(cfg.P_L0/numel(idx_init_L)).*exp(1i*2*pi*rand(numel(idx_init_L),1));
        c0(idx_init_R) = sqrt(cfg.P_R0/numel(idx_init_R)).*exp(1i*2*pi*rand(numel(idx_init_R),1));
        psi = Vec*c0;

        occL_z = zeros(nnz(idx_eq), numel(idxL));
        occR_z = zeros(nnz(idx_eq), numel(idxR));
        P_L = zeros(Nz,1);
        P_R = zeros(Nz,1);
        U_L = zeros(Nz,1);
        U_R = zeros(Nz,1);
        Htot = zeros(Nz,1);
        jj = 0;

        for iz = 1:Nz
            coeff = Vec'*psi;
            occ = abs(coeff).^2;
            P_L(iz) = sum(occ(idxL));
            P_R(iz) = sum(occ(idxR));
            U_L(iz) = -sum(epsilon(idxL).*occ(idxL));
            U_R(iz) = -sum(epsilon(idxR).*occ(idxR));
            Htot(iz) = real(psi'*H*psi) + 0.5*cfg.chi*sum(abs(psi).^4);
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
        UdriftL_each(ir) = max(abs(U_L-U_L(1)))/max(abs(U_L(1)),realmin);
        UdriftR_each(ir) = max(abs(U_R-U_R(1)))/max(abs(U_R(1)),realmin);
        dH(ir) = max(abs(Htot-Htot(1)))/max(abs(Htot(1)),realmin);
    end

    occL_eq = mean(occL_eq_all,2);
    occR_eq = mean(occR_eq_all,2);
    [TL,muL,RJ_L_eq] = rj_from_occupancy(epsilon(idxL), occL_eq);
    [TR,muR,RJ_R_eq] = rj_from_occupancy(epsilon(idxR), occR_eq);

    out = struct();
    out.VstepOverPi = cfg.V_step/pi;
    out.chi = cfg.chi;
    out.P0 = cfg.P_L0;
    out.zmax = cfg.zmax;
    out.disorder = cfg.disorder;
    out.R_offset = cfg.R_offset;
    out.errL = norm(occL_eq - RJ_L_eq)/max(norm(occL_eq),realmin);
    out.errR = norm(occR_eq - RJ_R_eq)/max(norm(occR_eq),realmin);
    out.errL_initial = norm(occL_eq - RJ_L0)/max(norm(occL_eq),realmin);
    out.errR_initial = norm(occR_eq - RJ_R0)/max(norm(occR_eq),realmin);
    out.leakL = mean(leakL);
    out.leakR = mean(leakR);
    out.UdriftL = mean(UdriftL_each);
    out.UdriftR = mean(UdriftR_each);
    out.dH = mean(dH);
    out.TL_initial = TL0;
    out.TR_initial = TR0;
    out.muL_initial = muL0;
    out.muR_initial = muR0;
    out.TL = TL;
    out.TR = TR;
    out.muL = muL;
    out.muR = muR;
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

function idx = choose_modes(idx_sub, epsilon, mode_type, num_sel)
    idx_sub = idx_sub(:);
    [~,asc] = sort(epsilon(idx_sub),'ascend');
    idx_asc = idx_sub(asc);
    switch lower(mode_type)
        case 'positivet'
            idx = flipud(idx_asc);
        case 'negativet'
            idx = idx_asc;
        otherwise
            error('Unsupported mode type');
    end
    idx = idx(1:min(num_sel,numel(idx)));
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
