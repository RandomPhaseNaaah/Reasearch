%% Time-synthetic mesh lattice grand-canonical contact experiment
% Main reference: Marques Muniz et al., Science 379, 1019 (2023),
% Supplementary Eqs. (3)-(4) and (13)-(17).
%
% This script keeps the Science-2023-style lattice as the default model and
% uses the NP2025-style builder only as a Hamiltonian/convention cross-check.

clear; clc;
rng(11);

cfg = struct();
cfg.builder = 'science2023';
cfg.N = 20;                 % Even N gives N+1 synthetic positions.
cfg.C = 0.30;               % Coupler splitting ratio C=t^2.
cfg.phi0 = 0.25*pi;         % Science 2023 band-gap phase parameter.
cfg.chi = 0.10;             % Effective Kerr phase coefficient.
cfg.PA0 = 100;
cfg.PB0 = 100;
cfg.negEnergyFraction = 0.72;
cfg.posEnergyFraction = 0.28;
cfg.preSteps = 80;          % Each step is one two-roundtrip Floquet period.
cfg.contactSteps = 160;
cfg.eta = 0.035;            % Weak A/B interface coupler.
cfg.obsStride = 1;
cfg.makePlots = true;

latA = build_mesh_from_science2023_sm(cfg);
latB = build_mesh_from_science2023_sm(cfg);

modesA = calc_modes(latA);
modesB = calc_modes(latB);

psiA0 = init_RJ_mesh_state(modesA, cfg.PA0, 'negative', cfg.negEnergyFraction, 101);
psiB0 = init_RJ_mesh_state(modesB, cfg.PB0, 'positive', cfg.posEnergyFraction, 202);

result = run_mesh_contact_case(latA, modesA, psiA0, latB, modesB, psiB0, cfg);

fprintf('\n=== Mesh grand-canonical contact summary ===\n');
fprintf('Builder: %s\n', cfg.builder);
fprintf('Initial T_A = %.6g, mu_A = %.6g, U_A/P_A = %.6g\n', ...
    result.initial.A.T, result.initial.A.mu, result.initial.A.U/result.initial.A.P);
fprintf('Initial T_B = %.6g, mu_B = %.6g, U_B/P_B = %.6g\n', ...
    result.initial.B.T, result.initial.B.mu, result.initial.B.U/result.initial.B.P);
fprintf('Final   T_A = %.6g, mu_A = %.6g, U_A/P_A = %.6g\n', ...
    result.final.A.T, result.final.A.mu, result.final.A.U/result.final.A.P);
fprintf('Final   T_B = %.6g, mu_B = %.6g, U_B/P_B = %.6g\n', ...
    result.final.B.T, result.final.B.mu, result.final.B.U/result.final.B.P);
fprintf('Net dU_A = %.6g, dP_A = %.6g, total entropy production estimate = %.6g\n', ...
    result.contact.dU_A(end), result.contact.dP_A(end), result.contact.dS_total(end));
fprintf('Total power relative drift = %.3e\n', result.conservation.relPtotal);

save('mesh_grandcanonical_contact_result.mat', 'cfg', 'latA', 'latB', 'modesA', 'modesB', 'result');

if cfg.makePlots
    plot_mesh_contact_diagnostics(result);
end
