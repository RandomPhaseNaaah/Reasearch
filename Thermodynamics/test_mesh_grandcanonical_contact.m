%% Minimal verification for the mesh grand-canonical contact modules
% Run this file before using the longer contact scan.

clear; clc;

cfg = struct();
cfg.N = 8;
cfg.C = 0.30;
cfg.phi0 = 0.25*pi;
cfg.beta = acos(sqrt(cfg.C));
cfg.chi = 0.02;
cfg.PA0 = 20;
cfg.PB0 = 20;
cfg.negEnergyFraction = 0.65;
cfg.posEnergyFraction = 0.35;
cfg.preSteps = 4;
cfg.contactSteps = 8;
cfg.eta = 0.02;
cfg.obsStride = 1;
cfg.makePlots = false;

latS = build_mesh_from_science2023_sm(cfg);
mS = calc_modes(latS);
assert(mS.unitaryErr < 1e-10, 'Science2023 builder is not unitary enough.');
assert(mS.gramErr < 1e-10, 'Science2023 modes are not orthonormal enough.');

latN = build_mesh_from_NP2025_style(cfg);
mN = calc_modes(latN);
assert(isfinite(mN.unitaryErr), 'NP2025-style unitarity diagnostic is invalid.');

psiA0 = init_RJ_mesh_state(mS, cfg.PA0, 'negative', cfg.negEnergyFraction, 1);
psiB0 = init_RJ_mesh_state(mS, cfg.PB0, 'positive', cfg.posEnergyFraction, 2);
obsA = calc_grandcanonical_observables(psiA0, latS, mS, cfg.chi);
obsB = calc_grandcanonical_observables(psiB0, latS, mS, cfg.chi);
assert(obsA.T < 0, 'A initial state is not negative temperature.');
assert(obsB.T > 0, 'B initial state is not positive temperature.');

result = run_mesh_contact_case(latS, mS, psiA0, latS, mS, psiB0, cfg);
assert(result.conservation.relPtotal < 1e-10, 'Total power is not conserved by contact run.');
assert(all(isfinite(result.contact.dS_total)), 'Entropy-production diagnostic contains nonfinite values.');

fprintf('All mesh grand-canonical contact tests passed.\n');
