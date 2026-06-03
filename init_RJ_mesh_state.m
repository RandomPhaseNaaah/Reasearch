function psi = init_RJ_mesh_state(modes, P, branch, energyFraction, seed)
%INIT_RJ_MESH_STATE Generate a random-phase RJ state in real mesh basis.

    if nargin >= 5 && ~isempty(seed)
        rng(seed);
    end
    E = modes.E(:);
    Emin = min(E);
    Emax = max(E);
    Ebar = mean(E);

    switch lower(branch)
        case 'negative'
            targetU = P*(Ebar + energyFraction*(Emax - Ebar));
        case 'positive'
            targetU = P*(Emin + energyFraction*(Ebar - Emin));
        otherwise
            error('branch must be ''negative'' or ''positive''.');
    end

    [~, ~, occRJ, info] = solve_RJ_mesh(E, P, targetU);
    if ~info.valid
        error('Could not create a valid RJ state for branch %s.', branch);
    end

    phases = exp(1i*2*pi*rand(modes.M,1));
    c = sqrt(max(occRJ,0)).*phases;
    psi = modes.V*c;
    psi = psi*sqrt(P/sum(abs(psi).^2));
end
