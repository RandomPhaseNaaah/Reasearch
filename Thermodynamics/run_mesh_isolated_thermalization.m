function result = run_mesh_isolated_thermalization(lat, modes, psiA0, psiB0, cfg)
%RUN_MESH_ISOLATED_THERMALIZATION Evolve A/B independently by point updates.

    chi = getfield_with_default(cfg, 'chi', 0.1);
    nPeriods = getfield_with_default(cfg, 'nPeriods', 200);
    storeFieldEvery = getfield_with_default(cfg, 'storeFieldEvery', 0);

    psiA = psiA0(:);
    psiB = psiB0(:);
    A = init_obs_arrays(nPeriods + 1);
    B = init_obs_arrays(nPeriods + 1);
    roundtrip = (0:nPeriods).'*2;
    field = init_field_store(lat, nPeriods, storeFieldEvery);

    A = store_obs(A, 1, 0, psiA, lat, modes, chi);
    B = store_obs(B, 1, 0, psiB, lat, modes, chi);
    field = maybe_store_field(field, 1, 0, psiA, psiB, lat);

    for p = 1:nPeriods
        psiA = science2023_one_roundtrip_step(psiA, lat.t, lat.r, +lat.phi0/2, -lat.phi0/2, chi);
        psiB = science2023_one_roundtrip_step(psiB, lat.t, lat.r, +lat.phi0/2, -lat.phi0/2, chi);
        field = maybe_store_field(field, 2*p, 2*p-1, psiA, psiB, lat);

        psiA = science2023_one_roundtrip_step(psiA, lat.t, lat.r, -lat.phi0/2, +lat.phi0/2, chi);
        psiB = science2023_one_roundtrip_step(psiB, lat.t, lat.r, -lat.phi0/2, +lat.phi0/2, chi);
        field = maybe_store_field(field, 2*p+1, 2*p, psiA, psiB, lat);

        A = store_obs(A, p+1, 2*p, psiA, lat, modes, chi);
        B = store_obs(B, p+1, 2*p, psiB, lat, modes, chi);
    end

    A.roundtrip = roundtrip;
    B.roundtrip = roundtrip;
    A.relPdrift = relative_drift(A.P);
    B.relPdrift = relative_drift(B.P);
    A.relHtotDrift = relative_drift(A.H_tot);
    B.relHtotDrift = relative_drift(B.H_tot);

    result = struct();
    result.A = A;
    result.B = B;
    result.field = field;
    result.latName = lat.name;
    result.notes = ['A and B are isolated. Field propagation uses pointwise ' ...
        'one-roundtrip equations; thermodynamic projection is stroboscopic every two roundtrips.'];
end

function obs = init_obs_arrays(n)
    names = {'m','P','U','H_L','H_NL','H_tot','T','mu','S','u','RJ_error'};
    for k = 1:numel(names)
        obs.(names{k}) = NaN(n,1);
    end
    obs.branch = strings(n,1);
end

function obs = store_obs(obs, idx, m, psi, lat, modes, chi)
    now = calc_grandcanonical_observables(psi, lat, modes, chi);
    obs.m(idx) = m;
    obs.P(idx) = now.P;
    obs.U(idx) = now.U;
    obs.H_L(idx) = now.H_L;
    obs.H_NL(idx) = now.H_NL;
    obs.H_tot(idx) = now.H_tot;
    obs.T(idx) = now.T;
    obs.mu(idx) = now.mu;
    obs.S(idx) = now.S;
    obs.u(idx) = now.u;
    obs.RJ_error(idx) = now.RJ_error;
    obs.branch(idx) = string(now.branch);
    obs.occ(:,idx) = now.occ;
    obs.occRJ(:,idx) = now.occRJ;
end

function field = init_field_store(lat, nPeriods, storeEvery)
    if storeEvery <= 0
        field = struct('enabled', false);
        return
    end
    maxRoundtrip = 2*nPeriods;
    keep = 0:storeEvery:maxRoundtrip;
    field = struct();
    field.enabled = true;
    field.keepRoundtrip = keep(:);
    field.next = 1;
    field.roundtrip = NaN(numel(keep),1);
    field.intensityA = NaN(lat.nSites, numel(keep));
    field.intensityB = NaN(lat.nSites, numel(keep));
end

function field = maybe_store_field(field, ~, m, psiA, psiB, lat)
    if ~field.enabled || field.next > numel(field.keepRoundtrip)
        return
    end
    if m ~= field.keepRoundtrip(field.next)
        return
    end
    field.roundtrip(field.next) = m;
    field.intensityA(:,field.next) = site_intensity(psiA, lat);
    field.intensityB(:,field.next) = site_intensity(psiB, lat);
    field.next = field.next + 1;
end

function I = site_intensity(psi, lat)
    v = psi(1:lat.nSites);
    u = psi((lat.nSites+1):end);
    I = abs(v).^2 + abs(u).^2;
end

function d = relative_drift(x)
    d = max(abs(x - x(1)))/max(abs(x(1)), realmin);
end

function value = getfield_with_default(s, name, defaultValue)
    if isfield(s, name)
        value = s.(name);
    else
        value = defaultValue;
    end
end
