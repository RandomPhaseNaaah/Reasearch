function result = run_mesh_contact_case(latA, modesA, psiA0, latB, modesB, psiB0, cfg)
%RUN_MESH_CONTACT_CASE Prethermalize A/B, then run weak grand-canonical contact.

    chi = getfield_with_default(cfg, 'chi', 0.1);
    preSteps = getfield_with_default(cfg, 'preSteps', 80);
    contactSteps = getfield_with_default(cfg, 'contactSteps', 160);
    eta = getfield_with_default(cfg, 'eta', 0.03);
    obsStride = getfield_with_default(cfg, 'obsStride', 1);

    psiA = psiA0(:);
    psiB = psiB0(:);

    initialA = calc_grandcanonical_observables(psiA, latA, modesA, chi);
    initialB = calc_grandcanonical_observables(psiB, latB, modesB, chi);

    for m = 1:preSteps
        psiA = step_lattice_period(psiA, latA, chi);
        psiB = step_lattice_period(psiB, latB, chi);
    end

    preA = calc_grandcanonical_observables(psiA, latA, modesA, chi);
    preB = calc_grandcanonical_observables(psiB, latB, modesB, chi);

    nObs = floor(contactSteps/obsStride) + 1;
    contact = init_contact_arrays(nObs);
    refS0 = preA.S + preB.S;
    [contact, idx] = store_contact_obs(contact, 1, 0, psiA, latA, modesA, psiB, latB, modesB, chi, preA, refS0);

    for m = 1:contactSteps
        psiA = step_lattice_period(psiA, latA, chi);
        psiB = step_lattice_period(psiB, latB, chi);
        [psiA, psiB] = apply_grandcanonical_interface_coupler(psiA, latA, psiB, latB, eta);
        if mod(m, obsStride) == 0
            [contact, idx] = store_contact_obs(contact, idx+1, m, psiA, latA, modesA, psiB, latB, modesB, chi, preA, refS0);
        end
    end

    finalA = calc_grandcanonical_observables(psiA, latA, modesA, chi);
    finalB = calc_grandcanonical_observables(psiB, latB, modesB, chi);

    Ptotal = contact.P_A + contact.P_B;
    result = struct();
    result.cfg = cfg;
    result.initial = struct('A', initialA, 'B', initialB);
    result.afterPrethermalization = struct('A', preA, 'B', preB);
    result.final = struct('A', finalA, 'B', finalB);
    result.contact = contact;
    result.conservation = struct();
    result.conservation.relPtotal = max(abs(Ptotal - Ptotal(1)))/max(abs(Ptotal(1)), realmin);
    result.notes = ['Grand-canonical contact: P and U may both move between subsystems; ' ...
        'interpret dS_total, J_U, J_P, T, and mu together.'];
end

function psi = step_lattice_period(psi, lat, chi)
    switch lat.stepper
        case 'science2023_two_roundtrip_step'
            psi = science2023_two_roundtrip_step(psi, lat.t, lat.r, lat.phi0, chi);
        otherwise
            psi = lat.U * psi;
            if chi ~= 0
                psi = psi .* exp(1i*chi*abs(psi).^2);
            end
    end
end

function [psiA, psiB] = apply_grandcanonical_interface_coupler(psiA, latA, psiB, latB, eta)
    c = cos(eta);
    s = sin(eta);
    nA = latA.nSites;
    nB = latB.nSites;
    pairs = [nA, 1; 2*nA, nB+1]; % right v/u of A with left v/u of B
    for p = 1:size(pairs,1)
        aIdx = pairs(p,1);
        bIdx = pairs(p,2);
        a = psiA(aIdx);
        b = psiB(bIdx);
        psiA(aIdx) = c*a + 1i*s*b;
        psiB(bIdx) = 1i*s*a + c*b;
    end
end

function contact = init_contact_arrays(nObs)
    names = {'m','P_A','P_B','U_A','U_B','T_A','T_B','mu_A','mu_B', ...
        'S_A','S_B','RJ_A','RJ_B','Htot_A','Htot_B','dU_A','dP_A', ...
        'J_U','J_P','dS_total','dS_observed'};
    for k = 1:numel(names)
        contact.(names{k}) = NaN(nObs,1);
    end
end

function [contact, idx] = store_contact_obs(contact, idx, m, psiA, latA, modesA, psiB, latB, modesB, chi, refA, refS0)
    obsA = calc_grandcanonical_observables(psiA, latA, modesA, chi);
    obsB = calc_grandcanonical_observables(psiB, latB, modesB, chi);
    contact.m(idx) = m;
    contact.P_A(idx) = obsA.P;
    contact.P_B(idx) = obsB.P;
    contact.U_A(idx) = obsA.U;
    contact.U_B(idx) = obsB.U;
    contact.T_A(idx) = obsA.T;
    contact.T_B(idx) = obsB.T;
    contact.mu_A(idx) = obsA.mu;
    contact.mu_B(idx) = obsB.mu;
    contact.S_A(idx) = obsA.S;
    contact.S_B(idx) = obsB.S;
    contact.RJ_A(idx) = obsA.RJ_error;
    contact.RJ_B(idx) = obsB.RJ_error;
    contact.Htot_A(idx) = obsA.H_tot;
    contact.Htot_B(idx) = obsB.H_tot;
    contact.dU_A(idx) = obsA.U - refA.U;
    contact.dP_A(idx) = obsA.P - refA.P;
    if idx > 1
        dm = contact.m(idx) - contact.m(idx-1);
        contact.J_U(idx) = -(contact.U_A(idx) - contact.U_A(idx-1))/dm;
        contact.J_P(idx) = -(contact.P_A(idx) - contact.P_A(idx-1))/dm;
    end
    dU = obsA.U - refA.U;
    dP = obsA.P - refA.P;
    contact.dS_total(idx) = (1/obsA.T - 1/obsB.T)*dU + (obsB.mu/obsB.T - obsA.mu/obsA.T)*dP;
    contact.dS_observed(idx) = (obsA.S + obsB.S) - refS0;
end

function value = getfield_with_default(s, name, defaultValue)
    if isfield(s, name)
        value = s.(name);
    else
        value = defaultValue;
    end
end
