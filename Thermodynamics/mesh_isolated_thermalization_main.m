%% Isolated positive/negative-temperature thermalization in a time-synthetic mesh
% Field propagation is performed by pointwise one-roundtrip equations.
% Floquet modes are used only for stroboscopic thermodynamic diagnostics.

clear; clc;
rng(31);

cfg = struct();
cfg.N = 20;
cfg.C = 0.30;
cfg.phi0 = 0.25*pi;
cfg.chi = 0.10;
cfg.PA0 = 100;
cfg.PB0 = 100;
cfg.nExcitedA = 10;         % High-energy modes for the negative-T target.
cfg.nExcitedB = 10;         % Low-energy modes for the positive-T target.
cfg.nPeriods = 240;        % One period is two roundtrips.
cfg.storeFieldEvery = 10;
cfg.makePlots = true;

lat = build_mesh_from_science2023_sm(cfg);
modes = calc_modes(lat);

psiA0 = init_energy_window_mesh_state(modes, cfg.PA0, 'negative', cfg.nExcitedA, 101);
psiB0 = init_energy_window_mesh_state(modes, cfg.PB0, 'positive', cfg.nExcitedB, 202);

result = run_mesh_isolated_thermalization(lat, modes, psiA0, psiB0, cfg);

fprintf('\n=== Isolated mesh thermalization summary ===\n');
fprintf('A target branch: negative T. Initial T=%.6g, final T=%.6g, final RJ err=%.6g\n', ...
    result.A.T(1), result.A.T(end), result.A.RJ_error(end));
fprintf('B target branch: positive T. Initial T=%.6g, final T=%.6g, final RJ err=%.6g\n', ...
    result.B.T(1), result.B.T(end), result.B.RJ_error(end));
fprintf('A rel drift: P %.3e, Htot proxy %.3e\n', result.A.relPdrift, result.A.relHtotDrift);
fprintf('B rel drift: P %.3e, Htot proxy %.3e\n', result.B.relPdrift, result.B.relHtotDrift);

save('mesh_isolated_thermalization_result.mat', 'cfg', 'lat', 'modes', 'result');

if cfg.makePlots
    plot_mesh_isolated_thermalization(result);
end
