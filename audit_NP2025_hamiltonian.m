%% Hamiltonian and Floquet-convention audit for NP2025-style versus Science 2023 SM
% This script does not modify NP2025.m.  It compares the two available
% two-step builders as conventions, not as interchangeable Hamiltonians.

clear; clc;

cfg = struct();
cfg.N = 20;
cfg.C = 0.30;
cfg.phi0 = 0.25*pi;
cfg.beta = acos(sqrt(cfg.C));
cfg.delta_phi_L = +0.0062*pi;
cfg.delta_phi_R = -0.0062*pi;
cfg.n_peak = 0;

latScience = build_mesh_from_science2023_sm(cfg);
latNP = build_mesh_from_NP2025_style(cfg);
mScience = calc_modes(latScience);
mNP = calc_modes(latNP);

fprintf('\n=== Hamiltonian/Floquet convention audit ===\n');
print_lattice_summary(latScience, mScience);
print_lattice_summary(latNP, mNP);

fprintf('\nKey comparison points:\n');
fprintf('1) Both builders return a two-step Floquet map, but they use different lattice construction conventions.\n');
fprintf('2) Science 2023 SM uses reflective finite boundaries: %s.\n', latScience.boundary);
fprintf('3) NP2025-style builder uses: %s.\n', latNP.boundary);
fprintf('4) Science phase protocol: %s.\n', latScience.phaseProtocol);
fprintf('5) NP2025 phase protocol: %s.\n', latNP.phaseProtocol);
fprintf('6) Thermodynamics must use one fixed branch/zero: %s.\n', mScience.branch);

figure('Name','Floquet eigenphase audit','Position',[150 100 960 420]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(mScience.epsilon/pi, 'o-', 'LineWidth', 1.2); hold on;
plot(mNP.epsilon/pi, 's-', 'LineWidth', 1.2);
xlabel('mode index'); ylabel('\epsilon/\pi'); title('Eigenphase branch');
legend('Science2023 SM','NP2025 style','Location','best'); grid on;

nexttile;
histogram(mScience.E/pi, 'Normalization','probability'); hold on;
histogram(mNP.E/pi, 'Normalization','probability');
xlabel('centered E/\pi'); ylabel('probability'); title('Centered thermal-energy spectra');
legend('Science2023 SM','NP2025 style','Location','best'); grid on;

function print_lattice_summary(lat, modes)
    fprintf('\n[%s]\n', lat.name);
    fprintf('dim=%d, nSites=%d\n', lat.dim, lat.nSites);
    fprintf('unitarity error = %.3e, mode Gram error = %.3e\n', modes.unitaryErr, modes.gramErr);
    fprintf('epsilon/pi range = [%.6g, %.6g]\n', min(modes.epsilon)/pi, max(modes.epsilon)/pi);
    fprintf('centered E/pi range = [%.6g, %.6g]\n', min(modes.E)/pi, max(modes.E)/pi);
end
