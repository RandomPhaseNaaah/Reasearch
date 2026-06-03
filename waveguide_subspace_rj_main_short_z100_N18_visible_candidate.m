% clear; clc; close all;

%% Waveguide subspace RJ thermalization
% Two weakly coupled modal subspaces are formed by a step-like onsite
% potential.  The left subspace is initialized on a positive-temperature
% branch, and the right subspace on a negative-temperature branch.
%
% Quantity convention used in this spatial waveguide-array script:
%   epsilon_k : eigenvalue of the linear Hamiltonian H.
%   n_k       : modal occupation |c_k|^2 in the eigenbasis of H.
%   P         : optical power, P = sum_k n_k.
%   U         : internal energy in the 2019 spatial-waveguide convention,
%               U = -sum_k epsilon_k n_k.
%   S         : optical entropy diagnostic, S = sum_k log(n_k).
%   T, mu     : RJ temperature and chemical potential obtained from U, P
%               and the subspace spectrum.
%   RJ error  : relative norm distance between simulated modal occupation
%               and the RJ distribution with the same selected invariants.

cfg = struct();

% Lattice size.  The physical array has Ns = 2*N+1 sites, indexed by n=-N:N.
% Larger N gives more modes and smoother RJ curves but requires more runtime.
cfg.N = 18;

% Nearest-neighbor linear coupling.  This sets the normalized energy scale
% for H and the normalized propagation coordinate z.
cfg.coupling = 1;

% Onsite step potential.  The right half is shifted by V_step, so the linear
% spectrum separates into two mostly localized subspaces.
cfg.V_left = 0;
cfg.V_step = 4*pi;

% Weak static disorder inside each half.  It helps thermalization by breaking
% near-integrable 1D dynamics, but too much disorder reduces experimental
% interpretability.  Disorder is not the thermal reservoir; it should improve
% modal mixing without creating a new dominant energy scale.
cfg.disorder = 0.35;
cfg.disorder_seed = 4;

% Initial normalized optical powers in the left/right modal subspaces.  Power
% controls nonlinear phase shift together with chi.  Lower power usually keeps
% U_alpha closer to conserved, but can slow down RJ relaxation.
cfg.P_L0 = 1;
cfg.P_R0 = 1;

% Number of equally occupied modes in each subspace at z=0.  These modes are
% populated with equal amplitudes and random phases in every realization.
cfg.num_sel_L = 5;
cfg.num_sel_R = 7;

% Right-subspace initial-mode strategy for the short, low-nonlinearity
% experimental window.  A spread strategy excites num_sel_R modes sampled
% across a wider low-epsilon segment, instead of a consecutive mode block.
% The current default is chosen to keep the negative-temperature RJ curve
% visibly sloped rather than nearly uniform.
cfg.R_init_strategy = 'spread';
cfg.R_offset = 2;
cfg.R_spread_span = 13;

% Kerr nonlinearity.  Larger chi accelerates mixing but also increases the
% exchange between the linear modal energy U_alpha and nonlinear interaction
% energy.  The 2019 thermodynamic argument is most reliable when U_alpha and
% P_alpha stay approximately constant in each isolated subspace.
cfg.chi = 2.5;

% Propagation scale.  zmax is the simulated interaction length; keep it as
% small as possible while maintaining RJ error and small U drift.  steps_per_unit
% controls numerical step size, not experimental length.
cfg.zmax = 100;
cfg.steps_per_unit = 12;

% Nonlinear-phase diagnostic.  phiNL_max(z) = max_n chi*|psi_n(z)|^2 is the
% largest nonlinear phase rate per unit propagation distance anywhere in the
% array.  It helps judge whether the chosen power and chi are experimentally
% reasonable.

% Number of random phase realizations and late-time averaging window.
cfg.Nr = 30;
cfg.eq_fraction = 0.35;
cfg.phase_seed = 22;

% Validity thresholds used only for warnings and interpretation.  RJerr tests
% the fitted occupation curve; Pleak and Udrift test whether the assumptions
% behind applying independent-subspace RJ thermodynamics remain credible.
cfg.max_allowed_RJerr_L = 0.20;
cfg.max_allowed_RJerr_R = 0.25;
cfg.max_allowed_Pleak = 1e-2;
cfg.max_allowed_Udrift = 0.10;

% Interpretation rule:
%   1) If err*_late is small and Udrift is also small, the result is close to
%      the thermodynamic picture used in the paper: each isolated subspace
%      relaxes toward RJ while keeping its own U and P.
%   2) If err*_late is small but Udrift is large, the occupations can still
%      be well fitted by an RJ curve, but that RJ curve belongs to a shifted
%      late-time U/P target.  This weakens the paper-style equilibrium
%      interpretation and should not be used as a strong thermodynamic claim.
%   3) If the temperature sign flips, the initial modal branch or subspace
%      isolation is not suitable for the intended positive/negative-T test.

print_quantity_legend(cfg);
result = run_waveguide_subspace_case(cfg, true);

fprintf('\n=== Acceptance summary ===\n');
fprintf('Left  late RJ error = %.6g, T_late = %.12g, mu_late = %.12g\n', ...
    result.errL_late, result.T_L_late, result.mu_L_late);
fprintf('Right late RJ error = %.6g, T_late = %.12g, mu_late = %.12g\n', ...
    result.errR_late, result.T_R_late, result.mu_R_late);
fprintf('Late RJ contrast max/min: L %.6g, R %.6g.  Larger R contrast means the negative-T curve is visibly non-uniform.\n', ...
    result.RJcontrastL, result.RJcontrastR);
fprintf('Left/right temperature signs expected: T_L > 0, T_R < 0.\n');
fprintf('Max relative leakage: L %.6e, R %.6e.  Max relative U drift: L %.6e, R %.6e.  Max relative dH %.6e.\n', ...
    result.leakL, result.leakR, result.UdriftL, result.UdriftR, result.dH);
fprintf(['Nonlinear phase-rate diagnostics: mean-trajectory peak %.6e rad/unit-z, ' ...
    'worst-case peak %.6e rad/unit-z.\n'], result.phiNL_peak_mean, result.phiNL_peak_upper);
fprintf('Theory-validity flags: RJ=(%d,%d), leakage=(%d,%d), Udrift=(%d,%d), Tsign=(%d,%d).\n', ...
    result.errL_late < cfg.max_allowed_RJerr_L, result.errR_late < cfg.max_allowed_RJerr_R, ...
    result.leakL < cfg.max_allowed_Pleak, result.leakR < cfg.max_allowed_Pleak, ...
    result.UdriftL < cfg.max_allowed_Udrift, result.UdriftR < cfg.max_allowed_Udrift, ...
    result.T_L_late > 0, result.T_R_late < 0);
if result.UdriftL > cfg.max_allowed_Udrift || result.UdriftR > cfg.max_allowed_Udrift
    fprintf(['Validity warning: at least one subspace has appreciable U drift. ' ...
        'The late-time RJ fit is still meaningful, but the fixed-U microcanonical ' ...
        'interpretation from the thermodynamic theory is weakened.\n']);
end

save('waveguide_subspace_rj_main_nlphase_result.mat', 'cfg', 'result');

%% Local functions

function print_quantity_legend(cfg)
    fprintf('=== Quantity legend and run scale ===\n');
    fprintf('epsilon_k : eigenvalue of the linear Hamiltonian H.\n');
    fprintf('n_k       : modal occupation |c_k|^2 after projection on eigenmodes.\n');
    fprintf('P_alpha   : subspace optical power, sum(n_k) in alpha=L/R.\n');
    fprintf('U_alpha   : spatial-waveguide internal energy, -sum(epsilon_k*n_k).\n');
    fprintf('S_alpha   : entropy diagnostic, sum(log(n_k)); monotonic only after averaging.\n');
    fprintf('T_alpha   : RJ temperature from current subspace U_alpha and P_alpha.\n');
    fprintf('mu_alpha  : RJ chemical potential from current subspace U_alpha and P_alpha.\n');
    fprintf('RJ error  : norm(occupation - RJ)/norm(occupation).\n');
    fprintf('Udrift    : max_z |U_alpha(z)-U_alpha(0)|/max(|U_alpha(0)|,eps).\n');
    fprintf('phiNL_max : max_n(dphi_NL,n/dz) = max_n chi*|psi_n|^2, in rad per unit z.\n');
    fprintf('zmax      : %.3g normalized propagation units; Nz = %d samples.\n', ...
        cfg.zmax, round(cfg.zmax*cfg.steps_per_unit)+1);
    fprintf('Target signs: T_L > 0 and T_R < 0.\n\n');
end

function result = run_waveguide_subspace_case(cfg, make_plots)
    rng(cfg.disorder_seed);
    Ns = 2*cfg.N + 1;
    n_axis = (-cfg.N:cfg.N).';
    left_sites = (1:floor(Ns/2)).';
    right_sites = (floor(Ns/2)+1:Ns).';

    phi = cfg.V_left*ones(Ns,1);
    phi(right_sites) = cfg.V_left + cfg.V_step;
    if cfg.disorder > 0
        phi(left_sites) = phi(left_sites) + cfg.disorder*(2*rand(numel(left_sites),1)-1);
        phi(right_sites) = phi(right_sites) + cfg.disorder*(2*rand(numel(right_sites),1)-1);
    end

    H = diag(phi) ...
        + diag(cfg.coupling*ones(Ns-1,1), 1) ...
        + diag(cfg.coupling*ones(Ns-1,1), -1);

    % epsilon and Vec define the modal basis used for all thermodynamic
    % quantities.  Sorting is descending to match the previous scripts.
    [Vec_raw, D] = eig(H);
    [epsilon, order] = sort(real(diag(D)), 'descend');
    Vec = Vec_raw(:, order);
    weight_L = sum(abs(Vec(left_sites,:)).^2, 1).';
    weight_R = sum(abs(Vec(right_sites,:)).^2, 1).';
    idxL = find(weight_L >= weight_R);
    idxR = find(weight_R > weight_L);
    assigned_localization = zeros(Ns,1);
    assigned_localization(idxL) = weight_L(idxL);
    assigned_localization(idxR) = weight_R(idxR);

    % Positive-T branch: excite the high-epsilon side in the left subspace.
    % Negative-T branch: excite the low-epsilon side in the right subspace.
    % For the short experimental window, the right subspace uses a spread
    % strategy to seed more accessible modes before nonlinear mixing starts.
    idx_init_L = choose_modes_offset(idxL, epsilon, 'positiveT', cfg.num_sel_L, 0);
    idx_init_R = choose_modes_strategy(idxR, epsilon, 'negativeT', cfg);

    occ0 = zeros(Ns,1);
    occ0(idx_init_L) = cfg.P_L0/numel(idx_init_L);
    occ0(idx_init_R) = cfg.P_R0/numel(idx_init_R);

    [T_L_initial, mu_L_initial, RJ_L_initial, info_L_initial] = ...
        rj2019_from_occupancy(epsilon(idxL), occ0(idxL));
    [T_R_initial, mu_R_initial, RJ_R_initial, info_R_initial] = ...
        rj2019_from_occupancy(epsilon(idxR), occ0(idxR));

    % z_list is the normalized propagation coordinate.  Reducing zmax makes
    % the simulation closer to an experimentally feasible interaction time.
    z_list = linspace(0, cfg.zmax, round(cfg.zmax*cfg.steps_per_unit)+1).';
    Nz = numel(z_list);
    dz = z_list(2) - z_list(1);
    idx_eq = z_list >= (1-cfg.eq_fraction)*cfg.zmax;
    U_half = expm(1i*H*dz/2);

    ML = numel(idxL);
    MR = numel(idxR);
    % occ*_z_sum stores ensemble-averaged modal occupations at every z.
    % occ*_eq_all stores late-time averages for each random-phase realization.
    occL_z_sum = zeros(Nz, ML);
    occR_z_sum = zeros(Nz, MR);
    occL_eq_all = zeros(ML, cfg.Nr);
    occR_eq_all = zeros(MR, cfg.Nr);
    Htot_sum = zeros(Nz,1);
    first_intensity = zeros(Nz,Ns);
    phiNL_max_sum = zeros(Nz,1);
    phiNL_max_upper = zeros(Nz,1);

    leakL_each = zeros(cfg.Nr,1);
    leakR_each = zeros(cfg.Nr,1);
    dH_each = zeros(cfg.Nr,1);

    rng(cfg.phase_seed);
    for ir = 1:cfg.Nr
        c0 = zeros(Ns,1);
        c0(idx_init_L) = sqrt(cfg.P_L0/numel(idx_init_L)) .* exp(1i*2*pi*rand(numel(idx_init_L),1));
        c0(idx_init_R) = sqrt(cfg.P_R0/numel(idx_init_R)) .* exp(1i*2*pi*rand(numel(idx_init_R),1));
        psi = Vec*c0;

        occL_z = zeros(Nz,ML);
        occR_z = zeros(Nz,MR);
        P_L = zeros(Nz,1);
        P_R = zeros(Nz,1);
        Htot = zeros(Nz,1);
        phiNL_max = zeros(Nz,1);

        for iz = 1:Nz
            coeff = Vec'*psi;
            occ = abs(coeff).^2;
            occL = occ(idxL);
            occR = occ(idxR);
            occL_z(iz,:) = occL.';
            occR_z(iz,:) = occR.';
            P_L(iz) = sum(occL);
            P_R(iz) = sum(occR);
            Htot(iz) = real(psi'*H*psi) + 0.5*cfg.chi*sum(abs(psi).^4);
            phiNL_max(iz) = cfg.chi*max(abs(psi).^2);

            if ir == 1
                first_intensity(iz,:) = abs(psi).'.^2;
            end
            if iz == Nz
                break
            end
            psi = U_half*psi;
            psi = exp(1i*cfg.chi*abs(psi).^2*dz).*psi;
            psi = U_half*psi;
        end

        occL_z_sum = occL_z_sum + occL_z;
        occR_z_sum = occR_z_sum + occR_z;
        occL_eq_all(:,ir) = mean(occL_z(idx_eq,:),1).';
        occR_eq_all(:,ir) = mean(occR_z(idx_eq,:),1).';
        Htot_sum = Htot_sum + Htot;
        phiNL_max_sum = phiNL_max_sum + phiNL_max;
        phiNL_max_upper = max(phiNL_max_upper, phiNL_max);
        leakL_each(ir) = max(abs(P_L-P_L(1)))/max(P_L(1),realmin);
        leakR_each(ir) = max(abs(P_R-P_R(1)))/max(P_R(1),realmin);
        dH_each(ir) = max(abs(Htot-Htot(1)))/max(abs(Htot(1)),realmin);

        fprintf('realization %3d/%3d | leak L %.3e R %.3e | dH %.3e\n', ...
            ir, cfg.Nr, leakL_each(ir), leakR_each(ir), dH_each(ir));
    end

    occL_z_ens = occL_z_sum/cfg.Nr;
    occR_z_ens = occR_z_sum/cfg.Nr;
    Htot_ens = Htot_sum/cfg.Nr;
    phiNL_max_ens = phiNL_max_sum/cfg.Nr;
    occL_eq = mean(occL_eq_all,2);
    occR_eq = mean(occR_eq_all,2);
    occL_std = std(occL_eq_all,0,2);
    occR_std = std(occR_eq_all,0,2);

    [T_L_late, mu_L_late, RJ_L_late, info_L_late] = rj2019_from_occupancy(epsilon(idxL), occL_eq);
    [T_R_late, mu_R_late, RJ_R_late, info_R_late] = rj2019_from_occupancy(epsilon(idxR), occR_eq);

    % thermo contains the full thermodynamic trajectory reconstructed from
    % the ensemble-averaged modal occupations at each z.
    thermo = compute_thermo_trajectory(epsilon, idxL, idxR, occL_z_ens, occR_z_ens, RJ_L_initial, RJ_R_initial);

    errL_initial = norm(occL_eq - RJ_L_initial)/max(norm(occL_eq),realmin);
    errR_initial = norm(occR_eq - RJ_R_initial)/max(norm(occR_eq),realmin);
    errL_late = norm(occL_eq - RJ_L_late)/max(norm(occL_eq),realmin);
    errR_late = norm(occR_eq - RJ_R_late)/max(norm(occR_eq),realmin);
    RJcontrastL = max(RJ_L_late)/max(min(RJ_L_late),realmin);
    RJcontrastR = max(RJ_R_late)/max(min(RJ_R_late),realmin);

    % Initial values use the designed input occupation.  Late values use the
    % measured late-time average, so differences indicate U/P drift inside a
    % subspace or a changed effective thermalization target.
    UdriftL = max(abs(thermo.U_L-thermo.U_L(1)))/max(abs(thermo.U_L(1)),realmin);
    UdriftR = max(abs(thermo.U_R-thermo.U_R(1)))/max(abs(thermo.U_R(1)),realmin);

    % Initial T/mu are calculated from the designed input U/P.  Late T/mu
    % are calculated from the measured late-time U/P.  A large difference
    % means the subsystem did not remain microcanonical with respect to its
    % initial invariants.
    diagnostics = table(T_L_initial, mu_L_initial, T_R_initial, mu_R_initial, ...
        T_L_late, mu_L_late, T_R_late, mu_R_late, ...
        errL_initial, errR_initial, errL_late, errR_late, ...
        RJcontrastL, RJcontrastR, ...
        mean(leakL_each), mean(leakR_each), UdriftL, UdriftR, mean(dH_each), ...
        'VariableNames', {'T_L_initial','mu_L_initial','T_R_initial','mu_R_initial', ...
        'T_L_late','mu_L_late','T_R_late','mu_R_late', ...
        'errL_initial','errR_initial','errL_late','errR_late', ...
        'RJcontrastL','RJcontrastR', ...
        'leakL','leakR','UdriftL','UdriftR','dH'});
    disp(' ');
    disp('=== Subspace thermodynamic diagnostics ===');
    disp(diagnostics);

    fprintf('Initial selected global mode indices L: '); fprintf('%d ', idx_init_L); fprintf('\n');
    fprintf('Initial selected global mode indices R: '); fprintf('%d ', idx_init_R); fprintf('\n');
    fprintf('Initial branches: L %s | R %s\n', info_L_initial.branch, info_R_initial.branch);
    fprintf('Late branches:    L %s | R %s\n', info_L_late.branch, info_R_late.branch);

    result = struct();
    result.cfg = cfg;
    result.n_axis = n_axis;
    result.z_list = z_list;
    result.H = H;
    result.epsilon = epsilon;
    result.Vec = Vec;
    result.idxL = idxL;
    result.idxR = idxR;
    result.R_init_strategy = cfg.R_init_strategy;
    result.weight_L = weight_L;
    result.weight_R = weight_R;
    result.assigned_localization = assigned_localization;
    result.idx_init_L = idx_init_L;
    result.idx_init_R = idx_init_R;
    result.occL_eq = occL_eq;
    result.occR_eq = occR_eq;
    result.occL_std = occL_std;
    result.occR_std = occR_std;
    result.RJ_L_initial = RJ_L_initial;
    result.RJ_R_initial = RJ_R_initial;
    result.RJ_L_late = RJ_L_late;
    result.RJ_R_late = RJ_R_late;
    result.RJcontrastL = RJcontrastL;
    result.RJcontrastR = RJcontrastR;
    result.thermo = thermo;
    result.Htot_ens = Htot_ens;
    result.phiNL_max_ens = phiNL_max_ens;
    result.phiNL_max_upper = phiNL_max_upper;
    result.first_intensity = first_intensity;
    result.diagnostics = diagnostics;
    result.errL_late = errL_late;
    result.errR_late = errR_late;
    result.T_L_late = T_L_late;
    result.mu_L_late = mu_L_late;
    result.T_R_late = T_R_late;
    result.mu_R_late = mu_R_late;
    result.P_L_late = sum(occL_eq);
    result.P_R_late = sum(occR_eq);
    result.U_L_late = -sum(epsilon(idxL).*occL_eq);
    result.U_R_late = -sum(epsilon(idxR).*occR_eq);
    result.phiNL_peak_mean = max(phiNL_max_ens);
    result.phiNL_peak_upper = max(phiNL_max_upper);
    result.leakL = mean(leakL_each);
    result.leakR = mean(leakR_each);
    result.UdriftL = UdriftL;
    result.UdriftR = UdriftR;
    result.dH = mean(dH_each);

    if make_plots
        plot_waveguide_subspace_result(result);
    end
end

function thermo = compute_thermo_trajectory(epsilon, idxL, idxR, occL_z, occR_z, RJ_L_initial, RJ_R_initial)
    Nz = size(occL_z,1);
    P_L = zeros(Nz,1); P_R = zeros(Nz,1);
    U_L = zeros(Nz,1); U_R = zeros(Nz,1);
    S_L = zeros(Nz,1); S_R = zeros(Nz,1);
    T_L = zeros(Nz,1); T_R = zeros(Nz,1);
    mu_L = zeros(Nz,1); mu_R = zeros(Nz,1);
    errL_initial_z = zeros(Nz,1); errR_initial_z = zeros(Nz,1);
    errL_lateUP_z = zeros(Nz,1); errR_lateUP_z = zeros(Nz,1);

    epsL = epsilon(idxL);
    epsR = epsilon(idxR);
    for iz = 1:Nz
        occL = occL_z(iz,:).';
        occR = occR_z(iz,:).';
        P_L(iz) = sum(occL);                 % subspace optical power
        P_R(iz) = sum(occR);
        U_L(iz) = -sum(epsL.*occL);          % spatial-waveguide internal energy
        U_R(iz) = -sum(epsR.*occR);
        S_L(iz) = sum(log(max(occL,1e-14))); % entropy-like diagnostic
        S_R(iz) = sum(log(max(occR,1e-14)));

        % T and mu are recomputed at every z from the instantaneous P and U.
        [T_L(iz), mu_L(iz), RJ_L_now] = rj2019_from_occupancy(epsL, occL);
        [T_R(iz), mu_R(iz), RJ_R_now] = rj2019_from_occupancy(epsR, occR);
        errL_initial_z(iz) = norm(occL - RJ_L_initial)/max(norm(occL),realmin);
        errR_initial_z(iz) = norm(occR - RJ_R_initial)/max(norm(occR),realmin);
        errL_lateUP_z(iz) = norm(occL - RJ_L_now)/max(norm(occL),realmin);
        errR_lateUP_z(iz) = norm(occR - RJ_R_now)/max(norm(occR),realmin);
    end

    thermo = struct('P_L',P_L,'P_R',P_R,'U_L',U_L,'U_R',U_R, ...
        'S_L',S_L,'S_R',S_R,'T_L',T_L,'T_R',T_R,'mu_L',mu_L,'mu_R',mu_R, ...
        'errL_initial_z',errL_initial_z,'errR_initial_z',errR_initial_z, ...
        'errL_lateUP_z',errL_lateUP_z,'errR_lateUP_z',errR_lateUP_z);
end

function plot_waveguide_subspace_result(result)
    cfg = result.cfg;
    z = result.z_list;
    eps = result.epsilon;
    idxL = result.idxL;
    idxR = result.idxR;
    th = result.thermo;

    figure('Name','Spectrum and subspace localization','Position',[80 80 1050 420]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    scatter(1:numel(eps), eps/pi, 45, result.assigned_localization, 'filled'); hold on;
    scatter(idxL, eps(idxL)/pi, 55, 'o');
    scatter(idxR, eps(idxR)/pi, 55, 's');
    xlabel('global mode index'); ylabel('\epsilon_k/\pi');
    title('Spectrum classified by real-space localization');
    colorbar; grid on;
    nexttile;
    plot(1:numel(eps), result.weight_L, 'LineWidth', 1.4); hold on;
    plot(1:numel(eps), result.weight_R, 'LineWidth', 1.4);
    yline(0.5,'k--');
    xlabel('global mode index'); ylabel('real-space weight');
    title('Left/right localization weights');
    legend('w_L','w_R','threshold','Location','best'); grid on;

    figure('Name','First realization intensity','Position',[100 100 980 440]);
    imagesc(result.n_axis, z, result.first_intensity);
    set(gca,'YDir','normal');
    xlabel('site index n'); ylabel('z');
    title('First realization real-space intensity');
    colormap hot; colorbar;

    figure('Name','Thermodynamic trajectories','Position',[120 60 1150 900]);
    tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
    nexttile; plot(z, th.P_L, 'LineWidth', 1.5); hold on; plot(z, th.P_R, 'LineWidth', 1.5);
    ylabel('P'); title('Subspace powers'); legend('L','R','Location','best'); grid on;
    nexttile; plot(z, th.U_L, 'LineWidth', 1.5); hold on; plot(z, th.U_R, 'LineWidth', 1.5);
    yline(th.U_L(1), 'b--', 'U_L(0)');
    yline(th.U_R(1), 'r--', 'U_R(0)');
    ylabel('U'); title('Subspace internal energies'); legend('L','R','Location','best'); grid on;
    nexttile; plot(z, abs(th.U_L-th.U_L(1))/max(abs(th.U_L(1)),realmin), 'LineWidth', 1.5); hold on;
    plot(z, abs(th.U_R-th.U_R(1))/max(abs(th.U_R(1)),realmin), 'LineWidth', 1.5);
    yline(cfg.max_allowed_Udrift, 'k--', 'validity threshold');
    ylabel('relative |\Delta U|'); title('Subspace U drift'); legend('L','R','Location','best'); grid on;
    nexttile; plot(z, th.S_L, 'LineWidth', 1.5); hold on; plot(z, th.S_R, 'LineWidth', 1.5);
    xlabel('z'); ylabel('S'); title('Entropy diagnostics'); legend('L','R','Location','best'); grid on;
    nexttile; plot(z, result.Htot_ens, 'LineWidth', 1.5);
    ylabel('H_{tot}'); title('Total Hamiltonian'); grid on;
    nexttile; plot(z, th.T_L, 'LineWidth', 1.5); hold on; plot(z, th.T_R, 'LineWidth', 1.5);
    xlabel('z'); ylabel('T'); title('RJ temperature trajectory'); legend('T_L','T_R','Location','best'); grid on;
    nexttile; plot(z, th.mu_L, 'LineWidth', 1.5); hold on; plot(z, th.mu_R, 'LineWidth', 1.5);
    xlabel('z'); ylabel('\mu'); title('RJ chemical potential trajectory'); legend('\mu_L','\mu_R','Location','best'); grid on;

    figure('Name','Nonlinear phase rate','Position',[180 140 960 420]);
    plot(z, result.phiNL_max_ens, 'LineWidth', 1.6); hold on;
    plot(z, result.phiNL_max_upper, '--', 'LineWidth', 1.3);
    xlabel('z'); ylabel('max_n(d\phi_{NL,n}/dz) = max_n(\chi|\psi_n|^2)');
    title('Nonlinear phase accumulation rate per unit propagation length');
    legend('mean over realizations','worst realization envelope','Location','best'); grid on;
    text(0.03, 0.95, sprintf(['mean-trajectory peak = %.3g rad/unit-z\\n' ...
        'worst-case peak = %.3g rad/unit-z'], ...
        result.phiNL_peak_mean, result.phiNL_peak_upper), ...
        'Units','normalized', 'VerticalAlignment','top', 'FontSize',10, ...
        'BackgroundColor','w', 'EdgeColor',[0.75 0.75 0.75], 'Margin',4);

    figure('Name','Late-time RJ fits','Position',[140 100 1120 500]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    errorbar(eps(idxL)/pi, result.occL_eq, result.occL_std, 'b.', 'MarkerSize', 12, 'LineWidth', 1.0); hold on;
    plot(eps(idxL)/pi, result.RJ_L_initial, 'r-', 'LineWidth', 1.8);
    plot(eps(idxL)/pi, result.RJ_L_late, 'k--', 'LineWidth', 1.5);
    xlabel('\epsilon_k/\pi'); ylabel('<|c_k|^2>');
    title(sprintf('Left: T=%.3g, \\mu=%.3g', result.T_L_late, result.mu_L_late));
    text(0.04, 0.92, sprintf('P_L=%.4g\\nU_L=%.4g\\nC_L=%.3g', ...
        result.P_L_late, result.U_L_late, result.RJcontrastL), ...
        'Units','normalized', 'VerticalAlignment','top', 'FontSize',10, ...
        'BackgroundColor','w', 'EdgeColor',[0.75 0.75 0.75], 'Margin',4);
    legend('simulation late average','RJ initial U,P','RJ late U,P','Location','best'); grid on;
    nexttile;
    errorbar(eps(idxR)/pi, result.occR_eq, result.occR_std, 'b.', 'MarkerSize', 12, 'LineWidth', 1.0); hold on;
    plot(eps(idxR)/pi, result.RJ_R_initial, 'r-', 'LineWidth', 1.8);
    plot(eps(idxR)/pi, result.RJ_R_late, 'k--', 'LineWidth', 1.5);
    xlabel('\epsilon_k/\pi'); ylabel('<|c_k|^2>');
    title(sprintf('Right: T=%.3g, \\mu=%.3g', result.T_R_late, result.mu_R_late));
    text(0.04, 0.92, sprintf('P_R=%.4g\\nU_R=%.4g\\nC_R=%.3g', ...
        result.P_R_late, result.U_R_late, result.RJcontrastR), ...
        'Units','normalized', 'VerticalAlignment','top', 'FontSize',10, ...
        'BackgroundColor','w', 'EdgeColor',[0.75 0.75 0.75], 'Margin',4);
    legend('simulation late average','RJ initial U,P','RJ late U,P','Location','best'); grid on;

    figure('Name','RJ error evolution','Position',[160 120 960 420]);
    plot(z, th.errL_initial_z, 'LineWidth', 1.5); hold on;
    plot(z, th.errR_initial_z, 'LineWidth', 1.5);
    plot(z, th.errL_lateUP_z, '--', 'LineWidth', 1.3);
    plot(z, th.errR_lateUP_z, '--', 'LineWidth', 1.3);
    xline((1-cfg.eq_fraction)*cfg.zmax, 'k--', 'late window');
    yline(0.15, 'r:', 'strict 0.15');
    yline(cfg.max_allowed_RJerr_L, 'b:', 'relaxed L');
    yline(cfg.max_allowed_RJerr_R, 'm:', 'relaxed R');
    xlabel('z'); ylabel('relative RJ error');
    title('RJ error trajectories');
    legend('L vs initial U,P','R vs initial U,P','L vs instant U,P','R vs instant U,P','Location','best');
    grid on;
end

function idx = choose_modes_strategy(idx_sub, epsilon, mode_type, cfg)
    switch lower(cfg.R_init_strategy)
        case 'block'
            idx = choose_modes_offset(idx_sub, epsilon, mode_type, cfg.num_sel_R, cfg.R_offset);
        case 'spread'
            idx = choose_modes_spread(idx_sub, epsilon, mode_type, ...
                cfg.num_sel_R, cfg.R_offset, cfg.R_spread_span);
        otherwise
            error('Unsupported R_init_strategy: %s', cfg.R_init_strategy);
    end
end

function idx = choose_modes_spread(idx_sub, epsilon, mode_type, num_sel, offset, spread_span)
    pool = sorted_mode_pool(idx_sub, epsilon, mode_type);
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

function idx = choose_modes_offset(idx_sub, epsilon, mode_type, num_sel, offset)
    pool = sorted_mode_pool(idx_sub, epsilon, mode_type);
    first = min(offset + 1, max(1, numel(pool)-num_sel+1));
    last = min(numel(pool), first + num_sel - 1);
    idx = pool(first:last);
end

function pool = sorted_mode_pool(idx_sub, epsilon, mode_type)
    idx_sub = idx_sub(:);
    [~, asc] = sort(epsilon(idx_sub), 'ascend');
    idx_asc = idx_sub(asc);
    switch lower(mode_type)
        case 'positivet'
            pool = flipud(idx_asc);
        case 'negativet'
            pool = idx_asc;
        otherwise
            error('Unsupported mode_type: %s', mode_type);
    end
end

function [T, mu, occ_RJ, info] = rj2019_from_occupancy(epsilon, occ)
    epsilon = real(epsilon(:));
    occ = max(real(occ(:)), 0);
    P = sum(occ);
    U = -sum(epsilon.*occ);
    [T, mu, occ_RJ, info] = rj2019_from_UP(epsilon, U, P);
end

function [T, mu, occ_RJ, info] = rj2019_from_UP(epsilon, U, P)
    epsilon = real(epsilon(:));
    M = numel(epsilon);
    info = struct('U',U,'P',P,'M',M,'branch','undefined','valid',false);
    T = NaN; mu = NaN; occ_RJ = NaN(M,1);
    if P <= 0 || M < 1 || any(~isfinite(epsilon)) || ~isfinite(U)
        info.branch = 'invalid input';
        return
    end
    e_min = min(epsilon);
    e_max = max(epsilon);
    U_inf = -P*mean(epsilon);
    scale = max([1, abs(e_min), abs(e_max), abs(U/P), e_max-e_min]);
    if abs(U-U_inf) < 1e-10*scale*P
        T = Inf; mu = Inf;
        occ_RJ = (P/M)*ones(M,1);
        info.branch = 'T = infinity, equipartition';
        info.valid = true;
        return
    end
    f_mu = @(mu_val) -((U - mu_val*P)/M)*sum(1./(epsilon + mu_val)) - P;
    if U < U_inf
        info.branch = 'positive T branch: mu < -max(epsilon)';
        x_root = find_positive_root_logscan(@(x) f_mu(-e_max - x), scale);
        mu = -e_max - x_root;
    else
        info.branch = 'negative T branch: mu > -min(epsilon)';
        x_root = find_positive_root_logscan(@(x) f_mu(-e_min + x), scale);
        mu = -e_min + x_root;
    end
    T = (U - mu*P)/M;
    occ_RJ = -T./(epsilon + mu);
    tol = 1e-9*max(1,P/M);
    occ_RJ(occ_RJ < 0 & abs(occ_RJ) < tol) = 0;
    info.valid = all(occ_RJ >= -tol) && isfinite(T) && isfinite(mu);
end

function x_root = find_positive_root_logscan(g, scale)
    x_grid = scale*logspace(-13,13,900).';
    y_grid = arrayfun(g, x_grid);
    valid = isfinite(y_grid) & isreal(y_grid);
    for jj = 1:numel(x_grid)-1
        if valid(jj) && valid(jj+1)
            if y_grid(jj) == 0
                x_root = x_grid(jj);
                return
            elseif y_grid(jj)*y_grid(jj+1) < 0
                x_root = fzero(g, [x_grid(jj), x_grid(jj+1)]);
                return
            end
        end
    end
    error('No positive root found for RJ equation.');
end
