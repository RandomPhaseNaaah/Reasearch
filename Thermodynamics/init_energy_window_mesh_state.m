function psi = init_energy_window_mesh_state(modes, P, branch, nExcited, seed)
%INIT_ENERGY_WINDOW_MESH_STATE Non-equilibrium mode-window initial state.
% Positive-T target: populate low-energy modes. Negative-T target: populate
% high-energy modes. Random phases seed the nonlinear modal mixing.

    if nargin >= 5 && ~isempty(seed)
        rng(seed);
    end
    E = modes.E(:);
    M = numel(E);
    nExcited = max(1, min(M, nExcited));

    switch lower(branch)
        case 'negative'
            [~, order] = sort(E, 'descend');
        case 'positive'
            [~, order] = sort(E, 'ascend');
        otherwise
            error('branch must be ''negative'' or ''positive''.');
    end

    idx = order(1:nExcited);
    c = zeros(M,1);
    c(idx) = sqrt(P/nExcited) .* exp(1i*2*pi*rand(nExcited,1));
    psi = modes.V*c;
    psi = psi*sqrt(P/sum(abs(psi).^2));
end
