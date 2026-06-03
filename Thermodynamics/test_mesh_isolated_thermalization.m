%% Minimal verification for isolated pointwise mesh thermalization

clear; clc;

cfg = struct();
cfg.N = 8;
cfg.C = 0.30;
cfg.phi0 = 0.25*pi;
cfg.chi = 0.02;
cfg.PA0 = 20;
cfg.PB0 = 20;
cfg.nExcitedA = 4;
cfg.nExcitedB = 4;
cfg.nPeriods = 8;
cfg.storeFieldEvery = 2;

lat = build_mesh_from_science2023_sm(cfg);
modes = calc_modes(lat);
psiA0 = init_energy_window_mesh_state(modes, cfg.PA0, 'negative', cfg.nExcitedA, 1);
psiB0 = init_energy_window_mesh_state(modes, cfg.PB0, 'positive', cfg.nExcitedB, 2);
result = run_mesh_isolated_thermalization(lat, modes, psiA0, psiB0, cfg);

assert(result.A.T(1) < 0, 'A initial state is not negative temperature.');
assert(result.B.T(1) > 0, 'B initial state is not positive temperature.');
assert(result.A.relPdrift < 1e-10, 'A pointwise evolution does not conserve power.');
assert(result.B.relPdrift < 1e-10, 'B pointwise evolution does not conserve power.');
assert(all(isfinite(result.A.RJ_error)), 'A RJ diagnostics contain nonfinite values.');
assert(all(isfinite(result.B.RJ_error)), 'B RJ diagnostics contain nonfinite values.');

fprintf('All isolated pointwise mesh thermalization tests passed.\n');
